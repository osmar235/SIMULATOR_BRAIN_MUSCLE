from pathlib import Path
import sys,os,json,hashlib,csv,importlib.util
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1';os.environ['NUMBA_NUM_THREADS']='1'
import numpy as np
from scipy import stats
import h5py
OUT=Path(__file__).resolve().parent;ROOT=OUT.parent
PREV=ROOT/'V4_FDI_HUMAN_MU_2026-12-03';LONG=ROOT/'V4_PMRF_DURATION_2026-12-02'
POWERS=[.5,1.,2.];HETS=[0.,.35,.7];TAUS=[.005,.02,.08];SIGMAS=[.08,.14,.2];TONICS=[2.,2.2,2.4,2.6]
SEEDS=[65,68,69,70,71,72,73,74,75,76,77,78];CAL=[(65,901),(68,902),(69,903)]
EPS=.05/2.0222794960174553;T0=2.0222794960174553
sys.path.insert(0,str(ROOT))
def module(path,name):
 spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);sys.modules[name]=m;spec.loader.exec_module(m);return m
prior=module(PREV/'common.py','noise_review_previous_metrics')
sha=prior.sha;save=prior.save;load=prior.load;features=prior.features;centered=prior.centered
D=module(ROOT/'V4_PMRF_DIAGNOSTICS_2026-12-02/common.py','noise_review_original_loader')
def writecsv(name,rows):
 with (OUT/name).open('w',newline='',encoding='utf-8') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def verify():
 r=load(OUT/'REGISTRATION.json')
 for p,h in r['frozen'].items():assert sha(ROOT/p)==h,('Frozen changed',p)
 for p,h in r['design'].items():assert sha(OUT/p)==h,('Design changed',p)
 return r
def grid():
 return [{'id':f'c{j:03}','tonic':t,'sigma':s,'tau':tau,'h':h,'p':p} for j,(t,s,tau,h,p) in enumerate((t,s,tau,h,p) for t in TONICS for s in SIGMAS for tau in TAUS for h in HETS for p in POWERS)]
def factors(h,poolseed=9101):
 z=stats.norm.ppf((np.arange(72)+.5)/72);z=np.random.default_rng(np.random.SeedSequence([20261203,poolseed])).permutation(z)
 f=np.exp(h*z);return f/np.sqrt(np.mean(f*f))
def thresholds(p):
 if p==1:return np.linspace(-.055,-.04,72)
 return -.055+(-.04+.055)*np.linspace(0,1,72)**p
def summarize_units(sp,start=4,seconds=20):
 a=sp[:,int((1+start)*5000):int((1+start+seconds)*5000)];rows=[]
 for i,row in enumerate(a):rows.append({'MU':i,**features(np.flatnonzero(row)/5000,seconds)})
 good=[r for r in rows if r['eligible']];fr=np.array([r['FR'] for r in good]);cv=np.array([r['CV'] for r in good])
 assert len(good)>0
 summary={'eligible_units':len(good),'rate_q':np.quantile(fr,[.25,.5,.75]).tolist(),'cv_q':np.quantile(cv,[.25,.5,.75]).tolist(),'bins':[]}
 for lo,hi in [(4,8),(8,12),(12,16)]:
  vals=cv[(fr>=lo)&(fr<hi)];summary['bins'].append(float(np.median(vals)) if len(vals) else None)
 return summary,rows
def loss(sim,target):
 rate=float(np.mean(abs(np.asarray(sim['rate_q'])-target['rate_q']))/2)
 cvq=float(np.mean(abs(np.asarray(sim['cv_q'])-target['cv_q']))/.1)
 errs=[abs(a-b)/.1 if a is not None else 2. for a,b in zip(sim['bins'],target['bins']) if b is not None]
 cvbin=float(np.mean(errs)) if errs else cvq;var=.5*(cvq+cvbin)
 return {'rate':rate,'variability':var,'joint':.5*(rate+var)+(2 if sim['eligible_units']<36 else 0)}
def target_data():return load(OUT/'TARGETS.json')['records']
