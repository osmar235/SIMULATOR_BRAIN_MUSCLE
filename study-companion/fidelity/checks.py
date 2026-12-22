from metrics import *
a=np.load(P/'spatial.npz')
sub=[];near=[]
for pair in ['EEG','EMG']:
    ix,jx=data(pair)
    c=a[pair][:,:,1].transpose(0,2,1,3)
    d=c-c[:,:,2:3]
    err=np.zeros_like(d)
    for i in range(30):
        for r in range(2):
            x=np.delete(d[:,r],i,axis=0)
            y=np.broadcast_to(D[None,:,None],x.shape)
            coef=np.linalg.lstsq(x.reshape(-1,1),y.flatten(),rcond=None)[0][0]
            err[i,r]=(coef*d[i,r]-D[:,None])**2
    stats=pd.read_csv(P/'spatial_metrics.csv')
    test=stats.query("pair==@pair and site=='center' and noise=='fixed' and metric=='MSE'")
    np.testing.assert_allclose(test[['I','R']].values[0],err.mean((0,2,3)))
    for r in (0,1):
        select=c[:,r,2][:,jx]>c[:,1-r,2][:,jx]
        n=select.sum(1)
        def cond(arr):
            num=(arr[:,ix]*select).sum(1)
            den=W@n;v=(W@num)[den>0]/den[den>0]
            return [num.sum()/n.sum(),*np.percentile(v,[2.5,97.5])]
        for m,v in [('direction',100*(d[:,:,nz]*D[None,None,nz,None]>0).mean(2)),('MSE',err.mean(2)),('R2',1-err.mean(2)/50)]:
            sub.append([pair,names[r],int((n>0).sum()),select.mean(),m,*cond(v[:,0]),*cond(v[:,1]),*cond(v[:,0]-v[:,1])])
    for key in [f'beta_{pair}_command',f'alpha_{pair}_command']:
        val=z[key].mean((0,3))
        for j in range(2):
            u=val[:,j]-val[2,j]
            fit=np.dot(u,D)/250*D
            near.append([key,names[j],max(abs(u-fit)),max(abs(u-fit))/np.ptp(u),np.mean(z[key][:,2,j]>z[key][:,2,1-j])])
save('conditional','pair larger n_seeds share metric I I_lo I_hi R R_lo R_hi diff lo hi',sub)
save('linearity','key emg max_abs_residual fraction_of_span basal_larger',near)
for k in ['beta_EEG_command','beta_EMG_command']:
    v=z[k];q=k.split('_')[1]
    ix,jx=data(q)
    for noise in ['fixed','new']:
        for r in [0,1]:
            v0=v[:,:,r]
            e=v0-v0[:,2:3] if noise=='fixed' else v0[:,:,ix]-v0[:,2:3,jx]
            out=[]
            for i in range(30):
                x=np.delete(e,i,axis=0)
                y=np.broadcast_to(D[None,:,None],x.shape)
                b=np.linalg.lstsq(x.reshape(-1,1),y.flatten(),rcond=None)[0][0]
                out.append(np.mean((b*e[i]-D[:,None])**2))
            t=pd.read_csv(P/'prediction.csv')
            np.testing.assert_allclose(np.sqrt(np.mean(out)),t.loc[(t.key==k)&(t.noise==noise)&(t.emg==names[r]),'RMSE'].item())
print('VERIFIED')
