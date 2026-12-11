from bench import *
import pandas as pd
def analyze(write=True):
 verify();rows=[];featuresrows=[];nullcal=[];familycal=[];streams=[];unitrows=[];naturalrows=[]
 levels=load(OUT/'OPERATING_POINT.json')['levels'];assert sha(OUT/'OPERATING_POINT.json')==load(OUT/'SELECTION_LOCK.json')['sha256']
 with np.load(DIAG/'GENERATIVE_NULLS.npz') as z:pmrf_null=z['fft']
 for seed in SEEDS:
  qs=commands(seed)
  with np.load(LONG/f'INPUT_{seed}_T120.npz') as z:refs={s:z[s.lower()+'_ref'] for s in ['M1','PMRF']}
  with np.load(TRANSFER/'nulls'/f'M1_PHASE_{seed}.npz') as z:nulls={'M1':z['fft'],'PMRF':pmrf_null}
  spectra={};drives={}
  for model in MODELS:
   with np.load(natural(model,seed)) as z:f=features(z['spikes'])
   naturalrows.append({'model':model,'seed':seed,'context':'frozen_original_point',**{k:v for k,v in f.items() if k not in ['rates','CV']}})
   for cond in CONDS:
    p=path(model,seed,cond);ys=readouts(p);spectra[model,cond]={r:epochs(y,110)[...,UNION] for r,y in ys.items()}
    with np.load(p) as z:
     f=features(z['spikes']);drives[model,cond]=z['drive_hz' if model=='MyoGen72' else 'mu0_drive'].copy()
    featuresrows.append({'model':model,'seed':seed,'condition':cond,'external_level':levels[model],**{k:v for k,v in f.items() if k not in ['rates','CV']}})
    for mu,(rate,cv) in enumerate(zip(f['rates'],f['CV'])):unitrows.append({'model':model,'seed':seed,'condition':cond,'MU':mu,'rate_hz':rate,'ISI_CV':cv})
   for cond in CONDS:
    if model=='MyoGen72':expected=levels[model]*EPS*np.repeat(qs[cond],2)
    else:expected=levels[model]*EPS*qs[cond][5000::5]
    err=float(np.max(abs(drives[model,cond]-drives[model,'off']-expected)));assert err<1e-10,(model,seed,cond,err)
    streams.append({'model':model,'seed':seed,'condition':cond,'delivered_command_max_abs_error':err})
  for N in NS:
   sr={s:epochs(x,N)[...,MASKS[s]] for s,x in refs.items()};val={c:[] for c in CONDS}
   for cond in CONDS:
    batch=[]
    for model in MODELS:
     for source in ['M1','PMRF']:
      other='PMRF' if source=='M1' else 'M1';X=sr[source];Z=epochs(refs[other],N)[...,MASKS[source]];xx=nulls[source][:,:N]
      present=cond in (['m1','both'] if source=='M1' else ['pmrf','both'])
      for readout in READOUTS:
       Y=spectra[model,cond][readout][:N,BANDPOS[source]];msc=float(partial(X,Z,Y));ns=partial(xx,Z,Y);train=ns[:512];valid=ns[512:];p=float((1+(train>=msc).sum())/513)
       vp=(1+512-np.searchsorted(np.sort(train),valid,side='left'))/513;val[cond].append(vp)
       record={'seed':seed,'model':model,'condition':cond,'source':source,'present':present,'N':N,'readout':readout,'MSC':msc,'null_mean':float(train.mean()),'excess':msc-float(train.mean()),'p_nominal':p,'p_Holm18':None};rows.append(record);batch.append(record)
       if not present:
        k=int((vp<=.05).sum());lo,hi=exact_ci(k,512);nullcal.append({'seed':seed,'model':model,'condition':cond,'source':source,'N':N,'readout':readout,'rejections':k,'draws':512,'FPR':k/512,'ci025':lo,'ci975':hi})
    assert len(batch)==18
    for r,p in zip(batch,holm([r['p_nominal'] for r in batch])):r['p_Holm18']=float(p)
   vals=np.asarray(val['off']);assert vals.shape==(18,512);adj=np.column_stack([holm(vals[:,j]) for j in range(512)]);k=int((adj<=.05).any(0).sum());lo,hi=exact_ci(k,512)
   familycal.append({'seed':seed,'N':N,'rejections':k,'draws':512,'FWER':k/512,'ci025':lo,'ci975':hi})
  print('BENCHMARK_INFERRED',seed,flush=True)
 df=pd.DataFrame(rows);summary=[];effects={};comparisons=[]
 for N in NS:
  for model in MODELS:
   for source in ['M1','PMRF']:
    absent='pmrf' if source=='M1' else 'm1';alone='m1' if source=='M1' else 'pmrf'
    for readout in READOUTS:
     sub=df[(df.N==N)&(df.model==model)&(df.source==source)&(df.readout==readout)];c={c:sub[sub.condition==c].set_index('seed').loc[SEEDS] for c in CONDS}
     for context,pres,ab in [('other_on','both',absent),('other_off',alone,'off')]:
      a,b=c[pres],c[ab];delta=a.excess.to_numpy()-b.excess.to_numpy();ci=bootstrap(delta);effects[model,source,readout,N,context]=delta
      summary.append({'model':model,'source':source,'readout':readout,'N':N,'context':context,'present_hits_Holm18':int((a.p_Holm18<=.05).sum()),'absent_hits_Holm18':int((b.p_Holm18<=.05).sum()),'present_hits_nominal':int((a.p_nominal<=.05).sum()),'absent_hits_nominal':int((b.p_nominal<=.05).sum()),'mean_delta_excess':float(delta.mean()),'ci025':ci[0],'ci975':ci[1]})
  for a,b in [('c216','V4'),('V4','MyoGen72'),('c216','MyoGen72')]:
   for source in ['M1','PMRF']:
    for readout in READOUTS:
     change=effects[a,source,readout,N,'other_on']-effects[b,source,readout,N,'other_on'];ci=bootstrap(change);comparisons.append({'model_A':a,'model_B':b,'source':source,'readout':readout,'N':N,'mean_difference':float(change.mean()),'ci025':ci[0],'ci975':ci[1]})
 fr=pd.DataFrame(featuresrows);op=[]
 for cond in CONDS:
  means=fr[fr.condition==cond].groupby('model')[['mean_rate_hz','active_ge1Hz','median_ISI_CV','rate_q10','rate_q90']].mean();maxdiff=float(means.mean_rate_hz.max()/means.mean_rate_hz.min()-1);ok=bool(maxdiff<=.05 and means.active_ge1Hz.min()>=71)
  op.append({'condition':cond,'model_means':means.to_dict('index'),'max_relative_mean_rate_difference':maxdiff,'accepted_evaluation':ok})
 result={'primary':'matched externalDC,both,110epochs,Holm18','summary':summary,'paired_model_effect_comparisons':comparisons,'operating_range_checks':op,'no_human_data_or_refit':True,'frozen_candidate_file_unchanged_external_input_different':True,'common_EMG_observer_not_native_MyoGen_EMG':True,'M1_phase_and_PMRF_generative_null_models_differ':True,'not_whole_model_physiological_superiority':True}
 outputs={'TRANSFER.csv':rows,'FEATURES.csv':featuresrows,'NATURAL_REFERENCE_FEATURES.csv':naturalrows,'UNIT_FEATURES.csv':unitrows,'NULL_CALIBRATION.csv':nullcal,'NULL_FAMILY_CALIBRATION.csv':familycal};jsons={'SUMMARY.json':result,'COMMAND_CHECKS.json':streams}
 if write:
  for n,r in outputs.items():writecsv(n,r)
  for n,r in jsons.items():save(OUT/n,r)
 else:
  for n,r in outputs.items():assert csvbytes(r)==(OUT/n).read_bytes(),n
  for n,r in jsons.items():assert r==load(OUT/n),n
 print('BENCHMARK_ANALYSIS_COMPLETE',len(rows),flush=True);return result
if __name__=='__main__':analyze('--replay' not in sys.argv)
