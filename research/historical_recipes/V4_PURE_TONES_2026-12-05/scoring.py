"""Tone-specific calibration on physically disconnected targets; phase-pairing diagnostic only."""
from pathlib import Path
import sys,time,numpy as np
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P));import experiment as E
from concurrent.futures import ProcessPoolExecutor,as_completed

def feat(x,T,grid=None,bins=None):
    v=x[2000:2000+int(T*500)];C=E.E.cw(v)
    if grid is None:grid=E.E.AnalysisGrid(C,bins)
    return grid.feature(C,v),grid

def corecell(task):
    arm,scope,f,T=task;E.verify();file=P/'scores'/f'{arm}_{scope}_{f}_{T}.npz';meta=file.with_suffix('.json')
    if file.exists():assert E.sha(file)==E.load(meta)['sha256'];return E.load(meta)
    start=time.perf_counter();bins,band=E.bands(f,scope);grid=None;thr=[];sd=[];calrows=[];matched=np.empty((4,2,3,30));disc=np.empty((2,3,30));cyclic=np.empty_like(disc);off=np.full_like(disc,np.nan)
    def feature(seed,c,r,side):
        nonlocal grid
        x=E.left(seed,f,c,r,arm) if side=='L' else E.muscle(seed,f,c,r)
        F,grid=feat(x,T,grid,bins);return F
    def rate(R,cut):
        mask=(grid.freqs>=band[0])&(grid.freqs<band[1]);return float(((R>cut[:,None])&mask[:,None]).sum(0).mean())
    def score(L,Y,cut=None):
        v,R=E.E.ordinary(grid,L,Y,full=True)
        if cut is not None:v[2]=rate(R,cut)
        return v,R
    for c in range(4):
        tr=[];scale=[]
        for r in range(2):
            if c==3:cut=thr[0][r];sigma=sd[0][r]
            else:
                left={s:feature(s,c,r,'L') for s in E.CAL};right={s:feature(s,4,r,'R') for s in E.CAL};maps=[];values=[]
                for target in E.CAL:
                    for source in E.CAL:
                        if source!=target:v,R=score(left[source],right[target]);maps.append(R);values.append(v)
                cut=np.quantile(np.concatenate(maps,axis=1),.95,axis=1);values=np.array([np.r_[v[:2],rate(R,cut)] for v,R in zip(values,maps)]);sigma=values.std(0,ddof=1)
                calrows.append({'condition':c,'readout':r,'values':values.tolist(),'right_control':'no_tone'});del maps,left,right
            tr.append(cut);scale.append(sigma)
            for j,s in enumerate(E.SEEDS):
                L=feature(s,c,r,'L');Y=feature(s,c,r,'R');matched[c,r,:,j]=score(L,Y,cut)[0]
                if c==0:
                    YO=feature(s,4,r,'R');disc[r,:,j]=score(L,YO,cut)[0]
                    alt=E.SEEDS[(j+1)%30];LA=feature(alt,0,r,'L');cyclic[r,:,j]=score(LA,Y,cut)[0]
                    if arm!='EEGclean_EMG':off[r,:,j]=score(feature(s,4,r,'L'),YO,cut)[0]
        thr.append(tr);sd.append(scale)
    selected=(grid.freqs>=band[0])&(grid.freqs<band[1]);allfreq=1/(E.H.wavelet.Morlet(6).flambda()*(.002*2**(np.arange(80)/8)))
    expect=allfreq[(allfreq>=band[0])&(allfreq<band[1])];assert len(expect)==selected.sum()
    np.savez_compressed(file,matched=matched,disconnected=disc,phase_unlinked=cyclic,complete_off=off,thresholds=np.array(thr),calibration_sd=np.array(sd),frequencies=grid.freqs,area_mask=selected,scale_count=int(selected.sum()))
    row={'arm':arm,'scope':scope,'frequency_Hz':f,'buffered_s':T,'effective_s':T-2,'sha256':E.sha(file),'calibration_values':calrows,'elapsed_s':time.perf_counter()-start}
    E.save(meta,row);print('TONE_SCORE_COMPLETE',arm,scope,f,T,round(row['elapsed_s'],1),flush=True);return row

def score(workers=3):
    with ProcessPoolExecutor(max_workers=workers) as pool:records=[f.result() for f in as_completed([pool.submit(corecell,(a,scope,f,T)) for T in reversed(E.TIMES) for f in E.FREQUENCIES for a in E.ARMS for scope in E.scopes(a)])]
    assert len(records)==75;E.save(P/'SCORE_INDEX.json',records)

def rng(arm,f,ci,r,s,role=0):
    rs=int(np.random.SeedSequence([20261205,73001,E.ARMS.index(arm),f,ci,r,s,role]).generate_state(1)[0]);return np.random.RandomState(rs),rs

def sensitivity(task):
    arm,f=task;E.verify();file=P/'sensitivity'/f'{arm}_{f}_11.npz';meta=file.with_suffix('.json')
    if file.exists():assert E.sha(file)==E.load(meta)['sha256'];return E.load(meta)
    band=E.bands(f,'focused')[1];eng=E.H.Engine(11000,band)
    def get(seed,c,r,side):
        z=E.left(seed,f,c,r,arm,1000) if side=='L' else E.muscle(seed,f,c,r,'A',1000)
        return E.H.zscore(z[4000:15000])
    def rate(R,cut):return float((R[:,1000:-1000]>cut[:,None]).sum(0).mean())
    cuts=np.empty((2,2,len(eng.f)));sd=np.empty((2,2));cal=np.empty((2,2,6));params=[]
    for ki,c in enumerate([0,2]):
        for r in range(2):
            maps=[];pairs=[]
            for target in E.CAL:
                y=get(target,4,r,'R');wy=eng.cwt(y)
                for source in E.CAL:
                    if source!=target:
                        x=get(source,c,r,'L');R=eng.maps(eng.cwt(x),wy);maps.append(R);pairs.append((source,target,x,y))
            cut=np.quantile(np.concatenate([R[:,1000:-1000] for R in maps],1),.95,axis=1);cuts[ki,r]=cut
            if c==0:
                for j,(R,(source,target,x,y)) in enumerate(zip(maps,pairs)):
                    rr,rs=rng(arm,f,0,r,source,100+target);arcut,_,_,ax,ay=eng.monte_carlo(x,y,rr,30,10);cal[r,:,j]=[rate(R,cut),rate(R,arcut)];params.append({'source':source,'target':target,'readout':r,'rng':rs,'rho_x':ax,'rho_y':ay})
                sd[r]=cal[r].std(1,ddof=1)
    areas=np.empty((4,2,2,30));med=np.empty((4,2,30,30,len(eng.f)));thresholds=np.empty((4,2,30,len(eng.f)));rhos=np.empty((4,2,30,2));coverage=np.empty((4,2,30,2));bridge=np.empty((4,2,30))
    with np.load(P/'scores'/f'{arm}_focused_{f}_11.npz') as d:gf=d['frequencies'];gcut=d['thresholds']
    ix=np.array([np.argmin(abs(gf-v)) for v in eng.f]);assert abs(gf[ix]-eng.f).max()<1e-11
    for ci,c in enumerate([0,2,3,0]):
        for r in range(2):
            cut=cuts[int(c==2),r]
            for j,s in enumerate(E.SEEDS):
                x=get(s,c,r,'L');y=get(s,4 if ci==3 else c,r,'R');wx=eng.cwt(x);wy=eng.cwt(y);R=eng.maps(wx,wy);rr,rs=rng(arm,f,ci,r,s);arcut,checks,median,ax,ay=eng.monte_carlo(x,y,rr,30,10)
                areas[ci,r,:,j]=[rate(R,cut),rate(R,arcut)];med[ci,r,j]=median;thresholds[ci,r,j]=arcut;rhos[ci,r,j]=[ax,ay];coverage[ci,r,j]=[np.mean([np.mean(q>cut[:,None]) for q in checks]),np.mean([np.mean(q>arcut[:,None]) for q in checks])];bridge[ci,r,j]=rate(eng.maps(wx,wy,True),gcut[c,r,ix])
    np.savez_compressed(file,areas=areas,MC_temporal_medians=med,AR1_thresholds=thresholds,rhos=rhos,AR1_check_coverage=coverage,uniform_pixel_thresholds=cuts,calibration_sd=sd,calibration_values=cal,gaussian1k_bridge=bridge,frequencies=eng.f)
    row={'arm':arm,'frequency_Hz':f,'scope':'focused','sha256':E.sha(file),'n_train':30,'n_check':10,'calibration_MC_parameters':params,'conditions':['base','loss5','sham','disconnected']};E.save(meta,row);print('TONE_AR1_COMPLETE',arm,f,flush=True);return row

def sensitivities(workers=3):
    with ProcessPoolExecutor(max_workers=workers) as pool:records=[f.result() for f in as_completed([pool.submit(sensitivity,(a,f)) for a in E.ARMS[:2] for f in E.FREQUENCIES])]
    E.save(P/'SENSITIVITY_INDEX.json',records)