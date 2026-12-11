from pathlib import Path
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import sys,numpy as np
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P));import adapter as E
from exact_sign import pvalues,holm
METHODS=['Fourier_Hann','Morlet_matched'];SCOPES=['focused','broad'];CONDS=['base','loss2p5','loss5','sham']
def assemble():
    V=[];L=[]
    def add(v,f,T,k,m,kind,c,two=False):
        V.append(v);L.append({'frequency_Hz':f,'effective_s':T-2,'scope':SCOPES[k],'method':m,'kind':kind,'condition':c,'alternative':'two-sided' if two else 'positive'})
    for f in E.FREQ:
        for T in E.TIMES:
            file=P/'scores'/f'{f}_{T}.npz';assert E.sha(file)==E.load(file.with_suffix('.json'))['sha256']
            with np.load(file) as z:A=z['matched'];N=z['disconnected']
            for k in range(2):
                delta=[A[0,:,k]-N[:,k]]+[A[0,:,k]-A[c,:,k] for c in [1,2,3]]
                for m in range(2):
                    add(delta[0][m],f,T,k,METHODS[m],'association','on_minus_disconnected')
                    for c in [1,2,3]:add(delta[c][m],f,T,k,METHODS[m],'zero_sham' if c==3 else 'attenuation',CONDS[c],c==3)
                for j,c in enumerate(['association','loss2p5','loss5','sham']):add(delta[j][0]-delta[j][1],f,T,k,'Fourier_Hann_minus_Morlet_matched','direct_method',c,True)
    assert len(V)==240;return np.array(V),L
def main():
    E.verify();V,L=assemble();two=np.array([r['alternative']=='two-sided' for r in L]);pv=np.concatenate([pvalues(V[i:i+64],two[i:i+64]) for i in range(0,len(V),64)]);q=holm(pv)
    ix=np.random.default_rng(202612062040).integers(0,30,(5000,30));bounds=np.empty((2,len(V)))
    for i in range(0,len(V),24):bounds[:,i:i+24]=np.quantile(V[i:i+24,ix].mean(2),[.025,.975],axis=1)
    rows=[{**r,'n_seeds':30,'mean':float(V[i].mean()),'ci025':float(bounds[0,i]),'ci975':float(bounds[1,i]),'positive_seeds':int((V[i]>0).sum()),'p_exact':float(pv[i]),'p_Holm240':float(q[i]),'reject':bool(q[i]<=.05),'family':'new_Holm240'} for i,r in enumerate(L)]
    E.csvsave(P/'ALL_240_TESTS.csv',rows);np.savez_compressed(P/'INFERENCE_VECTORS.npz',vectors=V,two_sided=two)
    zero=[r for r in rows if r['kind']=='zero_sham'];E.save(P/'SUMMARY.json',{'status':'COMPLETE','evaluation_seeds':30,'CAL':E.CAL,'tones_Hz':E.FREQ,'methods':METHODS,'tests':240,'zero_tests':len(zero),'zero_corrected':sum(r['reject'] for r in zero),'zero_nominal':sum(r['p_exact']<=.05 for r in zero),'new_neural_simulations':0,'physiological_parameter_fits':0,'human_records_opened':False,'area_recomputed':False,'new_family':'Holm240; historic corrections preserved'})
    print('MATCHED_INFERENCE240_COMPLETE',flush=True)
if __name__=='__main__':main()
