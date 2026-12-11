#!/usr/bin/env python3
"""C6.17: physical finite-fiber electrode-montage sensitivity; no neural re-simulation.

Frozen spikes are read from genuine C6.10/C6.11/C6.13 NPZ files; waveform
synthesis uses unmodified C5.19/C5.29 finite-fiber/contact kernels.
No simulated observation is equated with a real muscle or calibrated voltage.
The separate classifier must read ONLY this stage's EMG-only NPZs.
"""
from __future__ import annotations
import argparse, csv, hashlib, io, json, re, zipfile
from pathlib import Path
from dataclasses import replace
import numpy as np
from scipy.signal import butter, filtfilt, fftconvolve, resample_poly
from v4_c5_19_finite_fiber_source import FiniteFiberConfig,one_mu_kernel
from v4_c5_29_finite_contacts import mu_source_contact_kernel,relative_error

FS_IN=5000; FS_OUT=1000; PRE=5000; N_MUS=72
STATES=('control','tonic','activated'); POOLS=('A','B')
SEEDS=(65,68,69,70,71,72,73,74,75,76)
MONTAGES={'8mm_point':(.008,0.),'20mm_point':(.020,0.),'20mm_disk5':(.020,.005)}
GEOMETRY={'A':16065,'B':26065}  # independent engineering geometries; fixed before comparisons
ROOT_NAMES=(
 'C6_10_30s_two_pool_LIF_pilot_results.zip',
 'C6_11_V4_ARTIGO_QUATRO_PARES_30S_SEEDS_FIX_resultados.zip',
 'C6_13_six_new_pairs_LIF_30s_results.zip')
FNAME=re.compile(r'^C6_(10|11|13)_(?:cst(\d+)_)?pool([AB])_(CST_only|RST_tonic|RST_activated)(?:_30s)?\.npz$',re.I)


def require(ok,msg):
    if not ok:raise RuntimeError(msg)


def sha(data):return hashlib.sha256(data).hexdigest()


def logical_key(filename):
    n=filename.replace('\\','/').split('/')[-1];m=FNAME.fullmatch(n)
    if not m:return None
    stage,seed,pool,state=m.groups();seed=int(seed) if seed else 65
    state={'CST_only':'control','RST_tonic':'tonic','RST_activated':'activated'}[state]
    expected='10' if seed==65 else '11' if seed in (68,69,70) else '13'
    require(stage==expected and seed in SEEDS,'Unrecognized C6 source-stage/seed mapping: '+n)
    return (seed,state,pool)


def members(path):
    path=Path(path)
    if path.is_file() and path.suffix.lower()=='.zip':
        with zipfile.ZipFile(path) as z:
            require(z.testzip() is None,'ZIP CRC failed: '+str(path))
            for name in z.namelist():yield name
    elif path.is_dir():
        for file in path.rglob('*'):
            if file.is_file():yield str(file.relative_to(path)).replace('\\','/')
    else:raise FileNotFoundError(path)


def read_member(path,name):
    path=Path(path)
    if path.suffix.lower()=='.zip':
        with zipfile.ZipFile(path) as z:return z.read(name)
    return (path/name).read_bytes()


def find_named(path,basename):
    matches=[n for n in members(path) if n.replace('\\','/').split('/')[-1]==basename]
    require(len(matches)==1,f'Expected exactly one {basename} in {path}; found {len(matches)}')
    return read_member(path,matches[0])


def expected_registry(c613):
    hist=list(csv.DictReader(io.StringIO(find_named(c613,'C6_13_historical_24_file_SHA256.csv').decode('utf-8-sig'))))
    require(len(hist)==24,'Missing original 24-file SHA registry')
    expected={}
    for r in hist:
        key=(int(r['seed']),r['state'],r['pool'])
        require(key not in expected,'Repeated historic recording')
        expected[key]=r['sha256_archive_file'].lower()
    report=json.loads(find_named(c613,'C6_13_run_report.json'))
    require(report.get('status')=='PASS_TEN_NEURAL_PAIRS_30S_LIF_DESCRIPTIVE_NOT_BIOLOGICAL_VALIDATION',
            'Genuine Windows C6.13 status missing')
    for r in report['new_output_SHA256']:
        key=logical_key(r['name'])
        require(key is not None and key not in expected,'Repeated or unrecognized new recording')
        expected[key]=r['sha256'].lower()
    require(len(expected)==60,'Expected 60 physical input recordings')
    return expected


def input_records(paths,selected_seeds):
    require(len(paths)==3,'Need original C6.10,C6.11,C6.13 inputs in that order')
    expected=expected_registry(paths[2]);records={}
    for path in paths:
        for name in members(path):
            key=logical_key(name)
            if key is None:continue
            require(key in expected and key not in records,'Unexpected/repeated LIF recording: '+name)
            records[key]=(Path(path),name,expected[key])
    require(set(records)==set(expected),'Missing authentic 60-case grid')
    for s in selected_seeds:
        require(all((s,state,p) in records for state in STATES for p in POOLS),f'Missing seed {s} entries')
    return records


def get_spikes(record):
    path,name,expected=record;raw=read_member(path,name)
    require(sha(raw)==expected,'Original LIF input checksum changed: '+name)
    with np.load(io.BytesIO(raw),allow_pickle=False) as z:
        require('spikes_full' in z.files and 'native_emg' in z.files,'Invalid source file schema')
        s=np.array(z['spikes_full'],copy=True)
        orig=np.array(z['native_emg'],copy=True)
    require(s.shape==(N_MUS,155000) and s.dtype.kind in 'biu' and np.isin(s,[0,1]).all(),
            'Unexpected 30s full-history spike array')
    require(orig.shape==(30000,) and np.isfinite(orig).all(),'Unexpected original legacy EMG')
    return s,orig


def validate_spikes(s,seconds):
    s=np.asarray(s)
    length=FS_IN*(seconds+1)
    require(s.shape==(N_MUS,length) and s.dtype.kind in 'biu' and np.isin(s,[0,1]).all(),
            'Invalid 72-MU complete-history binary spike tensor')
    return s


def kernel_config(pool):
    require(pool in POOLS,'Pool must be A or B')
    return replace(FiniteFiberConfig(),geometry_seed=GEOMETRY[pool],spatial_step_m=.00025,fs_hz=FS_IN)


def build_kernel_bank(pool,n_mus=72,quad_ids=(0,6,12,18)):
    require(isinstance(n_mus,int) and 1<=n_mus<=N_MUS,'Invalid MU count')
    cfg=kernel_config(pool);bank={};quadrature=[];dig=hashlib.sha256()
    for m in MONTAGES:
        spacing,radius=MONTAGES[m]
        kernels=[]
        for i in range(n_mus):
            ker=mu_source_contact_kernel(i,spacing,radius,cfg,12,8,32) if radius>0 else mu_source_contact_kernel(i,spacing,radius,cfg,12,4,16)
            if m=='8mm_point' and pool=='A':
                original=one_mu_kernel(i,cfg,spacing,12)
                require(relative_error(ker,original)<1e-11,f'C5.19 geometry parity failed at MU {i}')
            if radius>0 and i in quad_ids:
                refined=mu_source_contact_kernel(i,spacing,radius,cfg,12,8,64)
                err=relative_error(ker[0]-ker[1],refined[0]-refined[1])
                require(err<.01,f'Finite-contact quadrature failed {pool=} {i=} {err=}')
                quadrature.append({'pool':pool,'mu_id':i,'montage':m,'relative_l2':err,
                                   'coarse_nodes':256,'refined_nodes':512})
            diff=np.ascontiguousarray(ker[0]-ker[1],dtype=np.float64)
            kernels.append(diff);dig.update(np.asarray([i],np.int32).tobytes());dig.update(m.encode());dig.update(diff.tobytes())
        bank[m]=kernels
    return bank,quadrature,dig.hexdigest()


def synthesize(s,bank,n_mus,seconds=30):
    validate_spikes(s,seconds)
    require(all(len(bank[m])>=n_mus for m in MONTAGES),'Incomplete kernel bank')
    b,a=butter(4,180,fs=FS_IN,btype='lowpass')
    output={}
    for montage,kernels in bank.items():
        high=np.zeros(s.shape[1],np.float64)
        for i in range(n_mus):
            if np.any(s[i]):high+=fftconvolve(s[i].astype(float),kernels[i],mode='full')[:len(high)]
        # Exactly the acquisition contract of C5.20: full prehistory LP180, crop, decimate.
        wave=resample_poly(filtfilt(b,a,high)[PRE:],1,5)
        require(wave.shape==(seconds*FS_OUT,) and np.isfinite(wave).all(),'Invalid synthesized EMG')
        output[montage]=wave
    return output


def archived_c520_mu2_check(c516,c520):
    """True frozen source parity: original C5.16 MU2 spikes -> C5.20 MU2 waveform."""
    src=find_named(c516,'C5_16_real_seed65_spikes.npz')
    with np.load(io.BytesIO(src),allow_pickle=False) as z:
        s=z['spikes_full'].copy();require(int(z['prehistory_samples'])==PRE,'C5.16 wrong history')
    require(s.shape==(72,55000),'C5.16 frozen spike shape incorrect')
    ker=build_single_mu_kernel('A',2,'8mm_point')
    contacts=fftconvolve(s[2].astype(float),ker,mode='full')[:s.shape[1]]
    b,a=butter(4,180,fs=FS_IN,btype='lowpass')
    got=resample_poly(filtfilt(b,a,contacts)[PRE:],1,5)
    ref=find_named(c520,'C5_20_per_mu_waveforms_1khz.npz')
    with np.load(io.BytesIO(ref),allow_pickle=False) as z: gold=np.array(z['per_mu_waveforms_1khz'][2],copy=True)
    err=relative_error(got,gold)
    require(err<1e-10,f'Archived C5.20 MU2 waveform parity FAIL {err=}')
    return {'C5_20_MU2_8mm_LP180_rel_l2':err,'c516_real_npz_sha256':sha(src)}


def build_single_mu_kernel(pool,mu,montage):
    s,r=MONTAGES[montage];k=mu_source_contact_kernel(mu,s,r,kernel_config(pool),12,8,32) if r>0 else mu_source_contact_kernel(mu,s,r,kernel_config(pool),12,4,16)
    return k[0]-k[1]



def archived_c520_all72_check(c516,c520,bank_a):
    """Full 72-MU historical finite-fiber reference gate before new 30s results."""
    src=find_named(c516,'C5_16_real_seed65_spikes.npz')
    with np.load(io.BytesIO(src),allow_pickle=False) as z:
        spikes=z['spikes_full'].copy()
    validate_spikes(spikes,10)
    waves=synthesize(spikes,bank_a,72,seconds=10)
    with np.load(io.BytesIO(find_named(c520,'C5_20_waveforms_1khz.npz')),allow_pickle=False) as z:
        historic=np.array(z['c520_finite_fiber_all72'],copy=True)
    err=relative_error(waves['8mm_point'],historic)
    require(err<1e-10,f'C5.20 whole-72 MU point-contact reproduction FAIL: {err=}')
    return {'C5_20_frozen_all72_8mm_relative_l2':err,
            'n_MUs':72,'seconds':10,'parity_status':'PASS_AUTHENTIC_HISTORICAL_WAVEFORM'}


def make_output(root,seeds,n_mus,source_paths,c516,c520,mode):
    root=Path(root)
    require(not root.exists(),f'Do not overwrite existing {root}')
    require(n_mus in (2,4,24,72),'Only controlled MU prefixes 2/4/24/72 permitted')
    shards=tuple(tuple(SEEDS[j:j+2]) for j in range(0,len(SEEDS),2))
    require(tuple(seeds) in ((65,), (65,71), SEEDS, *shards),'Only predeclared seed scopes permitted')
    parity=archived_c520_mu2_check(c516,c520)
    records=input_records(source_paths,seeds)
    root.mkdir(parents=True)
    # Build each pool's kernel bank only once; all neural seeds use the identical frozen geometry per pool.
    banks={};quads=[];digests={}
    for pool in POOLS:
        banks[pool],q,d=build_kernel_bank(pool,n_mus,quad_ids=tuple(range(n_mus)))
        quads.extend(q);digests[pool]=d
        print(f'C6.17 physical kernels pool {pool}: {n_mus} MUs x {len(MONTAGES)} montages',flush=True)
    full_parity=archived_c520_all72_check(c516,c520,banks['A']) if n_mus==72 else None
    provenance=[]
    for seed in seeds:
        for state in STATES:
            for pool in POOLS:
                record=records[(seed,state,pool)];spikes,_=get_spikes(record)
                outputs=synthesize(spikes,banks[pool],n_mus=n_mus)
                for montage,wave in outputs.items():
                    filename=f'C6_17_cst{seed}_pool{pool}_{state}_{montage}.npz'
                    np.savez_compressed(root/filename,emg_physical=wave)
                    provenance.append({'seed':seed,'state':state,'pool':pool,'montage':montage,
                                       'filename':filename,'sha256_output':sha((root/filename).read_bytes()),
                                       'sha256_input':record[2], 'geometry_seed':GEOMETRY[pool],
                                       'n_mus_included':n_mus,'analyzed_spikes_included':int(spikes[:n_mus,PRE:].sum())})
        print(f'C6.17 completed authentic CST seed {seed}',flush=True)
    with (root/'C6_17_waveform_provenance.csv').open('w',newline='',encoding='utf-8') as f:
        wr=csv.DictWriter(f,fieldnames=list(provenance[0]));wr.writeheader();wr.writerows(provenance)
    with (root/'C6_17_contact_convergence.csv').open('w',newline='',encoding='utf-8') as f:
        wr=csv.DictWriter(f,fieldnames=list(quads[0]));wr.writeheader();wr.writerows(quads)
    report={'stage':'C6.17_PHYSICAL_MONTAGE_OBSERVATION','status':'PASS_PHYSICAL_MONTAGE_ENGINEERING_NOT_BIOLOGICAL_VALIDATION',
            'mode':mode,'n_mus_per_pool':n_mus,'selected_cst_seeds':list(seeds),'n_neural_realizations':len(seeds),
            'n_waveforms':len(provenance),'n_montages':len(MONTAGES),'sampling_hz':FS_OUT,'source_sampling_hz':FS_IN,
            'n_motor_unit_pools':2,'geometry_seeds':GEOMETRY,'montage_geometry_m':MONTAGES,
            'C5_20_archived_mu2_parity':parity,'C5_20_archived_all72_parity':full_parity,'kernel_sha256':digests,
            'max_contact_quadrature_rel_l2':max(q['relative_l2'] for q in quads),
            'no_CNS_or_LIF_reexecution':True,'no_change_to_57_frozen_files':True,
            'observations':'Each montage changes contact geometry with fixed spikes. Pool A/B are engineering virtual pools; no muscle-specific anatomy. 5kHz source reproduces C5.20 LP180 convention, not C5.29 20kHz event waveform detail.',
            'limitations':['No real anatomical pennation, layered anisotropic volume conduction or calibrated electrode impedance.',
            '12 engineering representative fibers per MU, not anatomical fiber population.',
            'Montages share virtual source geometries within each pool; pools use distinct deterministic geometry seeds.',
            'High source model amplitude is not calibrated against legacy native EMG.',
            'These simulated electrode conditions do not correspond to an empirical electrode-position experiment.',
            'Small-MU pilot excludes 68+ units and is not a validated full-surface-EMG surrogate.',
            'No evidence of physiological CST/RST source identification from EMG alone.']}
    (root/'C6_17_report.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print('C6.17 PASS_PHYSICAL_MONTAGE_ENGINEERING_NOT_BIOLOGICAL_VALIDATION',flush=True)
    return report


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=('gate','pilot','shard','full'),required=True)
    p.add_argument('--shard-index',type=int,default=None,help='1..5, two fixed CST seeds per run; --mode shard only')
    p.add_argument('--c516',default='C5_16_real_spike_basis_seed65')
    p.add_argument('--c520',default='C5_20_finite_fiber_full_pool_seed65')
    p.add_argument('--c610',default=ROOT_NAMES[0].replace('_results.zip',''))
    p.add_argument('--c611',default='C6_11_V4_ARTIGO_QUATRO_PARES_30S_SEEDS_FIX')
    p.add_argument('--c613',default='C6_13_six_new_pairs_LIF_30s')
    p.add_argument('--out-dir',default='C6_17_physical_montage_pilot')
    a=p.parse_args(argv)
    if a.mode=='gate':
        parity=archived_c520_mu2_check(a.c516,a.c520)
        print('PASS_C617_C520_ARCHIVED_MU2_SOURCE_PARITY',json.dumps(parity))
        return parity
    if a.mode=='pilot':return make_output(a.out_dir,(65,71),4,(a.c610,a.c611,a.c613),a.c516,a.c520,'PILOT_4MUS_2SEEDS_ONLY')
    if a.mode=='shard':
        require(a.shard_index in (1,2,3,4,5),'Select a predeclared shard 1..5')
        seeds=SEEDS[2*(a.shard_index-1):2*a.shard_index]
        return make_output(a.out_dir,seeds,72,(a.c610,a.c611,a.c613),a.c516,a.c520,f'FULL72_2SEED_SHARD_{a.shard_index}_OF_5')
    if a.mode=='full':return make_output(a.out_dir,SEEDS,72,(a.c610,a.c611,a.c613),a.c516,a.c520,'FULL_72MUS_10_SEEDS')

if __name__=='__main__':main()
