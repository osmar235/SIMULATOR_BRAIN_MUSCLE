from metrics import *
import itertools
sp=np.load(P/'spatial.npz')
assert np.array_equal(sp['seeds'],seeds)
table=[];raw=[]
for pair in ['EEG','EMG']:
    v=sp[pair].transpose(0,3,2,1,4) # N R pos D replicas
    assert np.all(np.isfinite(v)) and np.all((v>=0)&(v<=1))
    u,t=data(pair)
    for site,ix in [('center',[1]),('outer',[0,2])]:
        c=v[:,:,ix]
        def entry(cond,m,value):
            for j,a in enumerate(value):
                raw.append([pair,site,cond,m,seeds[j],*a])
            table.append([pair,site,cond,m,*ci(value[:,0]),*ci(value[:,1]),*ci(value[:,0]-value[:,1])])
        entry('baseline','coherence',c[:,:,:,2].mean((2,3)))
        entry('baseline','larger_pct',100*(c[:,:,:,2]>c[:,::-1,:,2]).mean((2,3)))
        entry('fixed','slope10',((c*D[None,None,None,:,None]).sum(3)/25).mean((2,3)))
        for cond in ['fixed','new']:
            y=D[None,None,None,:,None]
            if cond=='fixed':dc=c-c[:,:,:,2:3]
            else:dc=np.take(c,u,axis=-1)-np.take(c[:,:,:,2:3],t,axis=-1)
            def avg(x):return x.mean((2,3,4))
            entry(cond,'direction_pct',100*avg((dc*y>0)[:,:,:,nz]))
            num=avg(dc*y);den=avg(dc**2)
            b=(num.sum(0)-num)/(den.sum(0)-den)
            pred=dc*b[:,:,None,None,None]
            losses=(pred-y)**2
            entry(cond,'MSE',avg(losses))
            entry(cond,'R2',1-avg(losses)/50)
            if cond=='fixed':
                # Choose representation by a baseline on disjoint streams. Test on separate noise, paired across doses.
                choose=np.take(c[:,:,:,2],t,axis=-1)
                risk=np.take(losses.mean(3),u,axis=-1)
                mask=choose[:,0]>choose[:,1]
                best=risk[:,0]<risk[:,1]
                rate=(mask==best).mean((1,2))*100
                assert np.all(choose[:,0]!=choose[:,1]) and np.all(risk[:,0]!=risk[:,1])
                always_i=best.mean((1,2))*100
                entry('selection','agreement_vs_always_I',np.stack([rate,always_i],axis=1))
                selected=np.where(mask,risk[:,0],risk[:,1]).mean((1,2))
                entry('selection','MSE_selected_vs_always_I',np.stack([selected,risk[:,0].mean((1,2))],axis=1))
            else:
                th=np.stack([np.quantile(np.abs(np.delete(dc[:,:,:,2],k,axis=0)),.95,axis=(0,2,3)) for k in range(30)])
                hit=abs(dc)>th[:,:,None,None,None]
                entry(cond,'false_alarm_pct',100*hit[:,:,:,2].mean((2,3)))
                entry(cond,'correct_over_threshold_pct',100*avg(((dc*y>0)&hit)[:,:,:,nz]))
o=save('spatial_metrics','pair site noise metric I I_lo I_hi R R_lo R_hi I_minus_R diff_lo diff_hi',table)
save('spatial_seed','pair site noise metric seed I R',raw)
print(o[['pair','site','noise','metric','I','R','diff_lo','diff_hi']].round(4).to_string(index=False))
