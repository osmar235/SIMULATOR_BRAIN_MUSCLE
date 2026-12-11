from pathlib import Path
import os,sys,json,csv,hashlib,importlib.util,io
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1';os.environ['NUMBA_NUM_THREADS']='1'
import numpy as np
from scipy import signal,stats
OUT=Path(__file__).resolve().parent;ROOT=OUT.parent
TRANSFER=ROOT/'V4_C216_TRANSFER_2026-12-03';OPDIR=ROOT/'V4_OPERATING_RANGE_2026-12-02';LONG=ROOT/'V4_PMRF_DURATION_2026-12-02';DIAG=ROOT/'V4_PMRF_DIAGNOSTICS_2026-12-02';CROSS=ROOT/'V4_FDI_CROSS_STUDY_2026-12-04'
SEEDS=[65,68,69,70,71,72,73,74,75,76,77,78];CAL=[801,802,803];MODELS=['V4','c216','MyoGen72'];CONDS=['off','m1','pmrf','both'];READOUTS=['CST','raw5','rect5'];NS=[20,50,110]
LOCK='0cb94f5d5daa762731f9a8bca834a274ae352201b4acabd4780d7ae69f3af189'
def module(p,n,common=None):
 prev=sys.modules.get('common')
 if common is not None:sys.modules['common']=common
 try:
  s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);sys.modules[n]=m;s.loader.exec_module(m);return m
 finally:
  if common is not None:
   if prev is None:sys.modules.pop('common',None)
   else:sys.modules['common']=prev
T=module(TRANSFER/'common.py','three_model_transfer_common');S=module(TRANSFER/'simulate.py','three_model_transfer_sim',T)
O=module(OPDIR/'common.py','three_model_operating_common');OS=module(OPDIR/'run_trial.py','three_model_operating_sim',O)
EPS=T.EPS;epochs=T.epochs;partial=T.partial;holm=T.holm;bp=T.bp;bootstrap=T.bootstrap;MASKS=T.MASKS;BANDPOS=T.BANDPOS;UNION=T.UNION;exact_ci=T.exact_ci
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def load(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def save(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def csvbytes(rows):
 b=io.StringIO(newline='');w=csv.DictWriter(b,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows);return b.getvalue().encode()
def writecsv(name,rows):(OUT/name).write_bytes(csvbytes(rows))
def verify():
 r=load(OUT/'REGISTRATION.json')
 for p,h in r['frozen'].items():assert sha(ROOT/p)==h,('Frozen changed',p)
 for p,h in r['design'].items():assert sha(OUT/p)==h,('Design changed',p)
 assert sha(T.PREV/'FROZEN_SELECTION.json')==LOCK
 return r
def config(model):return T.config('baseline' if model=='V4' else 'c216')
def old_matched(model,seed,cond):
 level=load(OPDIR/'FROZEN_SELECTION.json')['levels'][model]
 return OPDIR/f'{model}_{seed}_{cond}_L{O.token(level)}_T120.npz'
def path(model,seed,cond):
 if model!='c216' and cond in ['m1','both']:return old_matched(model,seed,cond)
 return OUT/'trials'/f'{model}_{seed}_{cond}.npz'
def natural(model,seed):
 if model=='c216':return T.path('c216',seed,'both')
 return LONG/f'{model}_{seed}_both_T120.npz'
def commands(seed):
 p=OUT/'inputs'/f'COMMAND_{seed}.npz';meta=load(p.with_suffix('.json'));assert sha(p)==meta['sha256']
 with np.load(p) as z:return {c:z[c] for c in CONDS}
def readouts(p):
 with np.load(p) as d:sp=d['spikes'];raw=bp(d['emg_physical'])
 return {'CST':sp[:,5000:].sum(0).reshape(120000,5).sum(1)/72,'raw5':raw,'rect5':abs(raw)}
def features(sp,Tsec=120):
 end=29 if Tsec==30 else 114;s=sp[:,25000:(end+1)*5000];seconds=end-4;fr=s.sum(1)/seconds;cv=[]
 for row in s:
  isi=np.diff(np.flatnonzero(row))/5000;cv.append(float(isi.std(ddof=1)/isi.mean()) if len(isi)>=5 else None)
 valid=[a for a in cv if a is not None]
 return {'mean_rate_hz':float(fr.mean()),'active_ge1Hz':int((fr>=1).sum()),'median_rate_hz':float(np.median(fr)),'rate_q10':float(np.quantile(fr,.1)),'rate_q90':float(np.quantile(fr,.9)),'median_ISI_CV':float(np.median(valid)),'rates':fr.tolist(),'CV':cv,'window_s':seconds}
def v4(model,seed,q,level,Tsec):
 c,base=config(model);x=S.private(seed,c,Tsec);im=np.empty_like(x);first=None
 for i in range(72):
  mu=level+EPS*level*q+x[i];im[i]=1.5e-9*mu
  if i==0:first=mu[5000::5].copy()
 sp,V,Vth,since=T.K.lif(np.ascontiguousarray(im.T),np.arange(72),base,-.08,-.075,1e7,.0002/.01,90,float(np.exp(-.0002/.25)),.003)
 return {'spikes':sp,'mu0_drive':first,'final_V':V,'final_Vth':Vth,'since':since},{'external_DC':level,'frozen_profile_tonic':c['tonic'],'private_sigma':c['sigma'],'private_tau_s':c['tau'],'shared_coefficient':EPS*level,'private_stream_sha256':hashlib.sha256(x.tobytes()).hexdigest()}
def register():
 if (OUT/'REGISTRATION.json').exists():verify();return
 frozen=dict(load(CROSS/'REGISTRATION.json')['frozen']);frozen.update(load(CROSS/'OUTPUT_MANIFEST.json'))
 for d in [CROSS,TRANSFER,OPDIR]:
  frozen.update(load(d/'REGISTRATION.json')['frozen']);frozen.update(load(d/'OUTPUT_MANIFEST.json'))
  for n in ['REGISTRATION.json','OUTPUT_MANIFEST.json']:frozen[str((d/n).relative_to(ROOT))]=sha(d/n)
 for seed in SEEDS:
  p=TRANSFER/'nulls'/f'M1_PHASE_{seed}.npz';frozen[str(p.relative_to(ROOT))]=sha(p)
 design=['PROTOCOL.md','bench.py','simulate.py','infer.py']
 save(OUT/'REGISTRATION.json',{'date_local':'2026-12-04','frozen':frozen,'design':{n:sha(OUT/n) for n in design},'candidate_lock':LOCK,'human_inputs_analyzed':False,'frozen_profiles_not_rewritten':True,'external_DC_control_not_physiological_candidate_promotion':True})
 verify();print('THREE_MODEL_REGISTERED',len(frozen),flush=True)
if __name__=='__main__':register()
