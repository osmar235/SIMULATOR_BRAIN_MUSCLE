#!/usr/bin/env python3
"""C7.2 Gate E: hypothetical two-compartment pyramidal-source observer.

Read-only historical M1 E/I; NEW observer state only. This is an engineering
hypothesis, NOT a calibrated EEG generator or reconstruction of membrane currents.
No frozen simulation module is imported, run, or altered.
"""
from __future__ import annotations
import argparse, csv, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
from scipy.signal import welch

SEEDS=(65,68,69,70,71,72,73,74,75,76)
FS=1000.0; NSAMP=30000
# SI units; each value is an exposed engineering hypothesis, not empirical calibration.
PARAMS={
    'C_s_F':200e-12, 'C_d_F':250e-12,
    'g_Ls_S':10e-9, 'g_Ld_S':10e-9, 'g_c_S':15e-9,
    'g_E_base_S':1e-9, 'g_I_base_S':1e-9,
    'E_L_V':-0.070, 'E_exc_V':0.000, 'E_inh_V':-0.080,
    'separation_m':300e-6,
}
SCENARIOS={
    'balanced':(20e-9,20e-9),
    'weaker_inhibition':(20e-9,5e-9),
    'stronger_inhibition':(20e-9,40e-9),
}

def sha(x: bytes)->str:return hashlib.sha256(x).hexdigest()

def records(root,expected_hashes):
    root=Path(root)
    if root.is_dir():
        entries=[(p.name,p.read_bytes()) for p in root.rglob('C7_1_frozen_m1_cst*_30s.npz')]
    elif root.suffix.lower()=='.zip':
        with zipfile.ZipFile(root) as z:
            if z.testzip() is not None:raise ValueError('Source ZIP CRC failure')
            entries=[(n.replace('\\','/').split('/')[-1],z.read(n)) for n in z.namelist() if n.endswith('_30s.npz') and 'C7_1_frozen_m1_cst' in n]
    else:raise FileNotFoundError(root)
    result={}
    for name, b in entries:
        try:seed=int(name.split('cst')[-1].split('_')[0])
        except ValueError:continue
        if seed not in SEEDS or seed in result:raise ValueError('Seed mismatch/duplicate in source records')
        if sha(b)!=expected_hashes[str(seed)]:raise ValueError(f'M1 historical SHA mismatch seed {seed}')
        with np.load(io.BytesIO(b),allow_pickle=False) as z:
            E=np.asarray(z['m1_e'],float).copy();I=np.asarray(z['m1_i'],float).copy()
            CST=np.asarray(z['cst_projected_drive'],float).copy()
        if any(a.shape!=(NSAMP,) or not np.all(np.isfinite(a)) for a in (E,I,CST)):
            raise ValueError('Missing or invalid source array')
        if np.min(E)<-1e-9 or np.min(I)<-1e-9 or np.max(E)>1+1e-9 or np.max(I)>1+1e-9:
            raise ValueError('Wilson-Cowan E/I out of [0,1] range')
        result[seed]=(E,I,CST,sha(b))
    if set(result)!=set(SEEDS):raise ValueError('Expected exactly 10 genuine M1 realizations')
    return result

def load_forward(path,expected_sha):
    b=Path(path).read_bytes()
    if sha(b)!=expected_sha:raise ValueError('Forward SHA mismatch')
    with np.load(io.BytesIO(b),allow_pickle=False) as z:
        L=np.asarray(z['leadfield'],float)
        names=np.asarray(z['channel_names']).astype(str)
        units=str(z['leadfield_units'].item())
    if L.shape!=(19,1) or names.shape!=(19,) or len(set(names.tolist()))!=19 or units!='V_per_A_m' or not np.isfinite(L).all():
        raise ValueError('Forward contract invalid')
    return L,names

def two_compartment(E,I,gE_gain_S,gI_gain_S, params=None,fs=FS):
    """Passive soma/dendrite model; implicit Euler ensures numerical stability.

    C_s dVs/dt = gLs(EL-Vs) + gc(Vd-Vs) + gI(Einh-Vs)
    C_d dVd/dt = gLd(EL-Vd) + gc(Vs-Vd) + gE(Eexc-Vd)
    I_ax = gc * (Vd-Vs) [A]; q_ax = I_ax * distance [A m].

    Unknown E/I firing-rate -> conductance mapping is EXPLICITLY hypothetical.
    """
    p=PARAMS if params is None else params
    E=np.asarray(E,float);I=np.asarray(I,float)
    if E.ndim!=1 or E.shape!=I.shape or E.size<2 or not np.all(np.isfinite(E)) or not np.all(np.isfinite(I)):
        raise ValueError('Invalid E/I time series')
    if np.min(E)<0 or np.min(I)<0 or gE_gain_S<0 or gI_gain_S<0 or fs<=0:
        raise ValueError('Nonnegative population activities/conductance gains required')
    for key in ('C_s_F','C_d_F','g_Ls_S','g_Ld_S','g_c_S','separation_m'):
        if p[key]<=0 or not np.isfinite(p[key]):raise ValueError('Invalid positive SI parameter '+key)
    gE=p['g_E_base_S']+float(gE_gain_S)*E
    gI=p['g_I_base_S']+float(gI_gain_S)*I
    if np.min(gE)<0 or np.min(gI)<0:raise ValueError('Negative conductance')
    gs=p['g_Ls_S'];gd=p['g_Ld_S'];gc=p['g_c_S'];cs=p['C_s_F'];cd=p['C_d_F']
    el=p['E_L_V'];ee=p['E_exc_V'];ei=p['E_inh_V'];d=p['separation_m'];dt=1/fs
    # Exact steady-state voltages for constant initial conductances to avoid start transient.
    as0=gs+gc+gI[0];ad0=gd+gc+gE[0]
    bs0=gs*el+gI[0]*ei;bd0=gd*el+gE[0]*ee
    den=as0*ad0-gc*gc
    Vs=(bs0*ad0+gc*bd0)/den;Vd=(bd0*as0+gc*bs0)/den
    q=np.empty(E.size,float);vs=np.empty(E.size,float);vd=np.empty(E.size,float)
    for k in range(E.size):
        as_ = cs/dt+gs+gc+gI[k];ad_=cd/dt+gd+gc+gE[k]
        bs=cs/dt*Vs+gs*el+gI[k]*ei
        bd=cd/dt*Vd+gd*el+gE[k]*ee
        det=as_*ad_-gc*gc
        Vs_new=(bs*ad_+gc*bd)/det
        Vd_new=(bd*as_+gc*bs)/det
        Vs,Vd=Vs_new,Vd_new
        vs[k]=Vs;vd[k]=Vd;q[k]=gc*(Vd-Vs)*d
    return {'q_A_m_per_effective_cell':q,'V_s_V':vs,'V_d_V':vd,'gE_S':gE,'gI_S':gI}

def fraction_beta(x):
    f,p=welch(np.asarray(x,float),fs=FS,nperseg=4096)
    denom=(f>=1)&(f<=100);beta=(f>=20)&(f<30)
    # p is sampled consistently for numerator and denominator.
    a=float(np.trapezoid(p[beta],f[beta]));b=float(np.trapezoid(p[denom],f[denom]))
    return float(a/b) if b>0 else None

def corr(x,y):
    if np.std(x)<1e-30 or np.std(y)<1e-30:return None
    return float(np.corrcoef(x,y)[0,1])

def execute(m1,forward,gate_d_report,out_dir,save_seed=65):
    out=Path(out_dir)
    if out.exists():raise FileExistsError('Refusing to overwrite '+str(out))
    source_report=json.loads(Path(gate_d_report).read_text(encoding='utf8'))
    if source_report['status']!='PASS_UNIQUE_ARCHIVED_RK4_PARAMETER_PROVENANCE' or source_report['accepted_parameter_candidates']!=['M1_engineering_baseline_v1']:
        raise ValueError('Gate D source provenance did not pass')
    source=records(m1,source_report['source_archive_sha256'])
    forward_hash=source_report['forward_sha256'] if 'forward_sha256' in source_report else 'a6ce619aa56330d89704273fdac2305c78d88c6ed012f00ab8c5ea6bc12ecc4e'
    L,names=load_forward(forward,forward_hash)
    out.mkdir(parents=True)
    rows=[];saved=[]
    # Define populations as a single effective-cell dipole. No multiplication by an unvalidated number of synchronized cells.
    for seed in SEEDS:
        E,I,CST,input_hash=source[seed]
        for scenario,(ge,gi) in SCENARIOS.items():
            model=two_compartment(E,I,ge,gi)
            q=model['q_A_m_per_effective_cell']
            # Demonstrate linear physical projection only; amplitudes are NOT cortical EEG calibration.
            scalp=L@q[None,:]
            scalp-=scalp.mean(axis=0,keepdims=True)
            rows.append(dict(seed=seed,scenario=scenario,source_sha256=input_hash,forward_sha256=forward_hash,
                             mean_gE_nS=float(np.mean(model['gE_S'])*1e9),mean_gI_nS=float(np.mean(model['gI_S'])*1e9),
                             q_mean_nAm=float(q.mean()*1e9),q_sd_nAm=float(q.std()*1e9),
                             q_corr_cst=corr(q,CST),q_beta_fraction_1_100=fraction_beta(q),
                             C3_rms_V_per_effective_cell=float(np.sqrt(np.mean(scalp[np.where(names=='C3')[0][0]]**2))),
                             n_sensors=19,n_source_dipoles=1,science_status='HYPOTHETICAL_CONDUCTANCE_TO_CURRENT_NOT_VALIDATED_EEG'))
            if seed==save_seed and scenario in ('balanced','stronger_inhibition'):
                filename=f'C7_2_E_hypothetical_effective_cell_seed{seed}_{scenario}.npz'
                np.savez_compressed(out/filename,source_dipole_A_m=q,source_E=E,source_I=I,
                                    scalp_V_per_effective_cell=scalp,channel_names=names,orientation_status='FORWARD_FIXED_C3_HYPOTHESIS',
                                    interpretation='ENGINEERING_HYPOTHESIS_NOT_EMPIRICAL_EEG')
                saved.append(dict(filename=filename,sha256=sha((out/filename).read_bytes())))
    with (out/'C7_2_E_candidate_model_summary.csv').open('w',encoding='utf8',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0].keys()));wr.writeheader();wr.writerows(rows)
    report=dict(stage='C7.2_GATE_E_PASSIVE_TWO_COMPARTMENT_EEG_SOURCE_HYPOTHESIS',
                status='PASS_ENGINEERING_DIAGNOSTICS_NOT_PHYSIOLOGICAL_EEG_VALIDATION',
                n_realizations=len(SEEDS),n_scenarios=len(rows),n_saved_waveforms=len(saved),saved_waveforms=saved,
                m1_hashes_validated=True,forward_hash=forward_hash,source_model_parameters=PARAMS,
                source_conductance_mapping_S_per_unit_activity=SCENARIOS,source_dipole_unit='A*m per effective cell',
                neural_resimulation=False,emg_resimulation=False,frozen_code_modified=False,
                limitations=['Population E/I are dimensionless rates, not measured conductances; mapping E/I to gE/gI is hypothetical.',
                             'Two compartments are an engineering circuit, not a reconstructed pyramidal morphology.',
                             'No number of aligned synchronized cortical pyramidal cells has been calibrated.',
                             'Per-effective-cell voltages are not scalp EEG microvolt predictions.',
                             'A single dipole and leadfield cannot provide spatially independent cortical information.',
                             'CST/RST discrimination and empirical EEG/EMG coherence have NOT been tested.'])
    (out/'C7_2_E_report.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    print(json.dumps({k:report[k] for k in ('stage','status','n_realizations','n_scenarios','n_saved_waveforms','neural_resimulation','frozen_code_modified')},indent=2))
    return report

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--m1',default='C7_1_gate_b_m1_bridge')
    a.add_argument('--forward',default='C7_2_gate_b_forward/C7_2_B_MNE_3shell_forward.npz')
    a.add_argument('--gate-d-report',default='C7_2_gate_d_m1_parameter_provenance/C7_2_D_report.json')
    a.add_argument('--out-dir',default='C7_2_gate_e_source_observer')
    a.add_argument('--save-seed',type=int,choices=SEEDS,default=65)
    o=a.parse_args()
    execute(o.m1,o.forward,o.gate_d_report,o.out_dir,o.save_seed)
if __name__=='__main__':main()
