"""Ordinary coherence on observed EEG and two muscle outputs, own CAL-only nulls."""
from pathlib import Path
import sys,time,numpy as np
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P));import experiment as E
from concurrent.futures import ProcessPoolExecutor,as_completed

def feature(x,T,grid=None):
    a=2000;b=a+int(T*500);v=x[a:b];C=E.E.cw(v)
    return C,v

def area(R,cut,grid):
    sel=(grid.freqs>=grid.bins[0])&(grid.freqs<grid.bins[-1]+1)
    return float(((R>cut[:,None])&sel[:,None]).sum(0).mean())

def maincell(task):
    arm,band,T=task;E.verify();file=P/'scores'/f'{arm}_{band}_{T}.npz';meta=file.with_suffix('.json')
    if file.exists():assert E.sha(file)==E.load(meta)['sha256'];return E.load(meta)
    start=time.perf_counter();lo,hi=next((l,h) for b,l,h in E.BANDS if b==band);grid=None
    thresholds=[];sd=[];calareas=[];matched=np.empty((4,2,3,30));null=np.empty((2,3,30))
    for ci in range(4):
        tr=[];sig=[]
        for ri in range(2):
            def feat(seed,side,c=ci):
                nonlocal grid
                x=E.left(seed,band,c,ri,arm) if side=='L' else E.y(seed,band,c,ri)
                C,v=feature(x,T)
                if grid is None:grid=E.E.AnalysisGrid(C,(lo,hi-1))
                return grid.feature(C,v)
            if ci==3:cut=thresholds[0][ri];scale=sd[0][ri]
            else:
                L={s:feat(s,'L') for s in E.CAL};Y={s:feat(s,'R') for s in E.CAL};maps=[];values=[]
                for target in E.CAL:
                    for source in E.CAL:
                        if source!=target:
                            v,R=E.E.ordinary(grid,L[source],Y[target],full=True);maps.append(R);values.append(v)
                cut=np.quantile(np.concatenate(maps,axis=1),.95,axis=1)
                vals=np.array([np.r_[v[:2],area(R,cut,grid)] for v,R in zip(values,maps)])
                scale=vals.std(0,ddof=1);calareas.append({'condition':ci,'readout':ri,'values':vals.tolist()})
                del maps,L,Y
            tr.append(cut);sig.append(scale)
            for j,seed in enumerate(E.SEEDS):
                L=feat(seed,'L');Y=feat(seed,'R');matched[ci,ri,:,j]=E.E.ordinary(grid,L,Y,cut)
                if ci==0:
                    donor=E.DONORS[j];Ld=feat(donor,'L',0);null[ri,:,j]=E.E.ordinary(grid,Ld,Y,cut)
        thresholds.append(tr);sd.append(sig)
    nf=int(((grid.freqs>=lo)&(grid.freqs<hi)).sum())
    np.savez_compressed(file,matched=matched,null=null,thresholds=np.array(thresholds),calibration_sd=np.array(sd),frequencies=grid.freqs,scale_count=nf)
    row={'arm':arm,'band':band,'buffered_s':T,'effective_s':T-2,'sha256':E.sha(file),'calibration_values':calareas,'elapsed_s':time.perf_counter()-start}
    E.save(meta,row);print('MODAL_SCORE_COMPLETE',arm,band,T,round(row['elapsed_s'],1),flush=True);return row

def score(workers=3):
    records=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for f in as_completed([pool.submit(maincell,(arm,b,T)) for T in reversed(E.TIMES) for arm in E.ARMS for b,_,_ in E.BANDS]):records.append(f.result())
    assert len(records)==30;E.save(P/'SCORE_INDEX.json',records)

def rng(arm,b,ci,ri,s,role=0):
    index=int(np.random.SeedSequence([20261205,65001,E.ARMS.index(arm),[x[0] for x in E.BANDS].index(b),ci,ri,s,role]).generate_state(1)[0]);return np.random.RandomState(index),index

def sensitivity(task):
    arm,b=task;E.verify();file=P/'sensitivity'/f'{arm}_{b}_11.npz';meta=file.with_suffix('.json')
    if file.exists():assert E.sha(file)==E.load(meta)['sha256'];return E.load(meta)
    lo,hi=next((lo,hi) for bb,lo,hi in E.BANDS if bb==b);eng=E.H.Engine(11000,(lo,hi));a=4000;stop=15000
    def get(seed,c,r,side):
        z=E.left(seed,b,c,r,arm,1000) if side=='L' else E.y(seed,b,c,r,'A',1000)
        return E.H.zscore(z[a:stop])
    def rate(R,cut):return float((R[:,1000:-1000]>cut[:,None]).sum(0).mean())
    cuts=np.empty((2,2,len(eng.f)));scale=np.empty((2,2));cal=np.empty((2,2,6));params=[]
    for ci,c in enumerate([0,2]):
        for r in range(2):
            maps=[];pairs=[]
            for target in E.CAL:
                y=get(target,c,r,'R');wy=eng.cwt(y)
                for source in E.CAL:
                    if source!=target:
                        x=get(source,c,r,'L');R=eng.maps(eng.cwt(x),wy);maps.append(R);pairs.append((source,target,x,y))
            cut=np.quantile(np.concatenate([R[:,1000:-1000] for R in maps],1),.95,axis=1);cuts[ci,r]=cut
            if c==0:
                for j,(R,(source,target,x,y)) in enumerate(zip(maps,pairs)):
                    rr,rs=rng(arm,b,0,r,source,100+target);arcut,checks,med,ax,ay=eng.monte_carlo(x,y,rr,30,10)
                    cal[r,0,j]=rate(R,cut);cal[r,1,j]=rate(R,arcut);params.append({'source':source,'target':target,'r':r,'rng':rs,'rho_x':ax,'rho_y':ay})
                scale[r]=cal[r].std(1,ddof=1)
    areas=np.empty((4,2,2,30));medians=np.empty((4,2,30,30,len(eng.f)));thresholds=np.empty((4,2,30,len(eng.f)));rhos=np.empty((4,2,30,2));coverage=np.empty((4,2,30,2));bridge=np.empty((4,2,30))
    with np.load(P/'scores'/f'{arm}_{b}_11.npz') as d:gf=d['frequencies'];gcut=d['thresholds']
    ix=np.array([np.argmin(abs(gf-f)) for f in eng.f]);assert abs(gf[ix]-eng.f).max()<1e-11
    for ci,c in enumerate([0,2,3,0]):
        for r in range(2):
            cut=cuts[int(c==2),r]
            for j,s in enumerate(E.SEEDS):
                donor=E.DONORS[j] if ci==3 else s;x=get(donor,c,r,'L');y=get(s,c,r,'R');wx=eng.cwt(x);wy=eng.cwt(y);R=eng.maps(wx,wy)
                rr,rs=rng(arm,b,ci,r,s);arcut,checks,med,ax,ay=eng.monte_carlo(x,y,rr,30,10)
                areas[ci,r,:,j]=[rate(R,cut),rate(R,arcut)];medians[ci,r,j]=med;thresholds[ci,r,j]=arcut;rhos[ci,r,j]=[ax,ay]
                coverage[ci,r,j]=[float(np.mean([np.mean(q>cut[:,None]) for q in checks])),float(np.mean([np.mean(q>arcut[:,None]) for q in checks]))]
                bridge[ci,r,j]=rate(eng.maps(wx,wy,True),gcut[c,r,ix])
    np.savez_compressed(file,areas=areas,MC_temporal_medians=medians,AR1_thresholds=thresholds,rhos=rhos,AR1_check_coverage=coverage,uniform_pixel_thresholds=cuts,calibration_sd=scale,calibration_values=cal,gaussian1k_bridge=bridge,frequencies=eng.f)
    row={'arm':arm,'band':b,'sha256':E.sha(file),'n_train':30,'n_check':10,'calibration_MC_parameters':params,'conditions':['base','loss5','sham','independent_donor']}
    E.save(meta,row);print('AR1_SENSITIVITY_COMPLETE',arm,b,flush=True);return row

def sensitivities(workers=3):
    with ProcessPoolExecutor(max_workers=workers) as pool:records=[f.result() for f in as_completed([pool.submit(sensitivity,(arm,b)) for arm in E.ARMS[:2] for b,_,_ in E.BANDS])]
    E.save(P/'SENSITIVITY_INDEX.json',records)