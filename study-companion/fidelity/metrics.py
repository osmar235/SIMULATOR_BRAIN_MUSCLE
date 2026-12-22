import numpy as np, pandas as pd, itertools
from pathlib import Path
P=Path(__file__).resolve().parent

z=np.load(P/'msc.npz')
D=np.array([-10.,-5,0,5,10])
nz=D!=0
seeds=z['seeds']
B=np.random.default_rng(19122026).integers(0,30,(20000,30))
W=np.stack([np.bincount(row,minlength=30) for row in B])/30.
names=['interference','rectified']
def ci(v):
    return [v.mean(),*np.percentile(W@v,[2.5,97.5])]
def data(p):
    items=list(itertools.product(range(4),repeat=2)) if p=='EEG' else list(itertools.combinations(range(4),2))
    return np.array([(i,j) for i,u in enumerate(items) for j,v in enumerate(items) if (all(a!=b for a,b in zip(u,v)) if p=='EEG' else not set(u)&set(v))]).T
curves=[]; summary=[]; rows=[]; decisions=[];preds=[]
for key in z.files:
    if key=='seeds':continue
    band,pair,mode=key.split('_')
    c=z[key].transpose(0,2,1,3) # seed,rep,dose,replicate
    lev=c.mean(-1)
    means=lev.mean(0)
    relation=lev-lev[:,:,2:3]
    slopes=(relation*D).sum(-1)/25
    assert slopes.shape==(30,2)
    for k,n in enumerate(names):
        base=means[k,2]
        for j,d in enumerate(D):
            rel=100*((W@lev[:,k,j])/(W@lev[:,k,2])-1)
            curves.append([key,n,d,means[k,j],*ci(relation[:,k,j]),100*(means[k,j]/base-1),*np.percentile(rel,[2.5,97.5])])
    def metric(cond,name,arr):
        assert arr.shape==(30,2)
        summary.append([key,cond,name,*ci(arr[:,0]),*ci(arr[:,1]),*ci(arr[:,0]-arr[:,1])])
        for idx,s in enumerate(seeds):rows.append([key,cond,name,s,*arr[idx]])
    metric('fixed','slope10',slopes)
    metric('fixed','monotonic_pct',100*np.all(np.diff(c,axis=2)>0,axis=2).mean(-1))
    metric('fixed','monotonic_avg_pct',100*np.all(np.diff(lev,axis=2)>0,axis=2))
    for cond in ['fixed','new']:
        if cond=='fixed':dc=c-c[:,:,2:3,:]
        else:
            i,j=data(pair)
            dc=np.take(c,i,axis=-1)-np.take(c[:,:,2:3],j,axis=-1)
        y=D[None,None,:,None]
        Dir=(dc*y>0)
        metric(cond,'direction_pct',100*Dir[:,:,nz,:].mean((2,3)))
        num=(dc*y).mean((2,3));den=(dc**2).mean((2,3))
        coeff=(num.sum(0)-num)/(den.sum(0)-den)
        yh=dc*coeff[:,:,None,None]
        mse=((yh-y)**2).mean((2,3))
        metric(cond,'MSE_pp2',mse)
        metric(cond,'MAE_pp',abs(yh-y).mean((2,3)))
        metric(cond,'R2_out',1-mse/50)
        for k,n in enumerate(names):
            preds.append([key,cond,n,np.sqrt(mse[:,k].mean()),1-mse[:,k].mean()/50,coeff[:,k].mean(),*yh[:,k].mean((0,2))])
        if cond=='new':
            thr=np.stack([np.quantile(np.abs(np.delete(dc[:,:,2,:],i,axis=0)),.95,axis=(0,2)) for i in range(30)])
            sig=abs(dc)>thr[:,:,None,None]
            metric(cond,'false_pos_pct',100*sig[:,:,2].mean(-1))
            metric(cond,'correct_over_threshold_pct',100*(sig&Dir)[:,:,nz,:].mean((2,3)))
            for j,d in enumerate(D):
                for k,n in enumerate(names):
                    decisions.append([key,n,d,100*sig[:,k,j].mean(),100*(sig&Dir)[:,k,j].mean(),100*Dir[:,k,j].mean()])
def save(n,cols,rows):
    table=pd.DataFrame(rows,columns=cols.split())
    table.to_csv(P/(n+'.csv'),index=False)
    return table
a=save('curves','key emg dose level delta low high relative_pct rel_lo rel_hi',curves)
b=save('metrics','key noise metric I I_lo I_hi R R_lo R_hi I_minus_R diff_lo diff_hi',summary)
save('by_seed','key noise metric seed I R',rows)
save('decisions','key emg dose any_pct correct_pct direction_pct',decisions)
save('prediction','key noise emg RMSE R2 slope p_m10 p_m5 p0 p5 p10',preds)
print(b[b.key.isin(['beta_EEG_command','beta_EMG_command'])].round(5).to_string(index=False))
