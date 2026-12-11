"""One Holm1152 family for observed-signal comparisons and registered sensitivities."""
from pathlib import Path
import sys,itertools,numpy as np
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P));import experiment as E
from exact_sign import pvalues,holm

def assemble():
    vectors=[];labels=[];descriptive=[];nulls=[]
    def add(v,arm,b,T,r,kind,method,condition,two=False,valid=True):
        vectors.append(v if valid else np.zeros(30));labels.append({'arm':arm,'band':b,'effective_s':T-2,'readout':['interference','rectified'][r],'kind':kind,'method_or_comparison':method,'condition':condition,'alternative':'two-sided' if two else 'positive','estimable':bool(valid),'scope':'secondary_clean_observer' if arm=='EEGclean_EMG' else 'primary_observed_pair'})
    for arm in E.ARMS:
        for b,lo,hi in E.BANDS:
            for T in E.TIMES:
                file=P/'scores'/f'{arm}_{b}_{T}.npz';assert E.sha(file)==E.load(file.with_suffix('.json'))['sha256']
                with np.load(file) as d:A=d['matched'];N=d['null'];sd=d['calibration_sd'][0];nf=int(d['scale_count'])
                for r in range(2):
                    for m,method in enumerate(E.METHODS):
                        for c,cond in enumerate(E.CONDS):descriptive.append({'arm':arm,'band':b,'effective_s':T-2,'readout':['interference','rectified'][r],'method':method,'condition':cond,'mean':float(A[c,r,m].mean()),'CAL_baseline_SD':float(sd[r,m])})
                        add(A[0,r,m]-N[r,m],arm,b,T,r,'association',method,'shared_minus_independent')
                        for c in [1,2,3]:add(A[0,r,m]-A[c,r,m],arm,b,T,r,'zero_sham' if c==3 else 'attenuation',method,E.CONDS[c],c==3)
                    for c in [1,2]:
                        for i,j in itertools.combinations(range(3),2):
                            valid=sd[r,i]>0 and sd[r,j]>0 and np.isfinite(sd[r,i]+sd[r,j]);v=(A[0,r,i]-A[c,r,i])/sd[r,i]-(A[0,r,j]-A[c,r,j])/sd[r,j] if valid else np.zeros(30)
                            add(v,arm,b,T,r,'direct_method',E.METHODS[i]+'_minus_'+E.METHODS[j],E.CONDS[c],True,valid)
                    nulls.append({'arm':arm,'band':b,'effective_s':T-2,'readout':['interference','rectified'][r],'method':'area_calibrated','null':'independent_donor','pixel_coverage':float(N[r,2].mean()/nf),'n_rows':30})
    for arm in E.ARMS[:2]:
        for b,lo,hi in E.BANDS:
            T=11
            with np.load(P/'sensitivity'/f'{arm}_{b}_11.npz') as d:a=d['areas'];ss=d['calibration_sd'];coverage=d['AR1_check_coverage'];nf=len(d['frequencies'])
            with np.load(P/'scores'/f'{arm}_{b}_11.npz') as d:g=d['matched'];sg=d['calibration_sd'][0]
            for r in range(2):
                for k,method in enumerate(['Ucal1000','Uar1_30']):
                    add(a[0,r,k]-a[3,r,k],arm,b,T,r,'association',method,'shared_minus_independent')
                    add(a[0,r,k]-a[1,r,k],arm,b,T,r,'attenuation',method,'loss5')
                    add(a[0,r,k]-a[2,r,k],arm,b,T,r,'zero_sham',method,'sham',True)
                    nulls.append({'arm':arm,'band':b,'effective_s':9,'readout':['interference','rectified'][r],'method':method,'null':'independent_donor','pixel_coverage':float(a[3,r,k].mean()/nf),'n_rows':30})
                    nulls.append({'arm':arm,'band':b,'effective_s':9,'readout':['interference','rectified'][r],'method':method,'null':'fresh_AR1_baseline_checks','pixel_coverage':float(coverage[0,r,:,k].mean()),'n_rows':30})
                changes=[g[0,r,2]-g[2,r,2],a[0,r,0]-a[1,r,0],a[0,r,1]-a[1,r,1]];sds=[sg[r,2],ss[r,0],ss[r,1]];names=['area_calibrated','Ucal1000','Uar1_30']
                for i,j in itertools.combinations(range(3),2):
                    valid=sds[i]>0 and sds[j]>0 and np.isfinite(sds[i]+sds[j]);v=changes[i]/sds[i]-changes[j]/sds[j] if valid else np.zeros(30)
                    add(v,arm,b,T,r,'direct_method',names[i]+'_minus_'+names[j],'loss5',True,valid)
    assert len(vectors)==1152;return np.array(vectors),labels,descriptive,nulls

def main():
    E.verify();V,labels,raw,nulls=assemble();two=np.array([r['alternative']=='two-sided' for r in labels]);pv=np.concatenate([pvalues(V[i:i+64],two[i:i+64]) for i in range(0,len(V),64)]);adjusted=holm(pv)
    ix=np.random.default_rng(202612056501).integers(0,30,(5000,30));bounds=np.empty((2,len(V)))
    for i in range(0,len(V),24):bounds[:,i:i+24]=np.quantile(V[i:i+24,ix].mean(2),[.025,.975],axis=1)
    rows=[{**r,'n_seeds':30,'mean':float(V[i].mean()),'ci025':float(bounds[0,i]),'ci975':float(bounds[1,i]),'p_exact':float(pv[i]),'p_Holm1152':float(adjusted[i]),'reject':bool(adjusted[i]<=.05 and r['estimable']),'family':'single_Holm1152'} for i,r in enumerate(labels)]
    E.csvsave(P/'ALL_1152_TESTS.csv',rows);E.csvsave(P/'RAW_STATISTICS.csv',raw);E.csvsave(P/'NULL_PIXEL_COVERAGE.csv',nulls)
    np.savez_compressed(P/'INFERENCE_VECTORS.npz',vectors=V,two_sided=two)
    counts=[]
    for arm in E.ARMS:
        for method in E.METHODS+(['Ucal1000','Uar1_30'] if arm in E.ARMS[:2] else []):
            for kind in ['association','attenuation','zero_sham']:
                rr=[r for r in rows if r['arm']==arm and r['method_or_comparison']==method and r['kind']==kind]
                counts.append({'arm':arm,'method':method,'kind':kind,'corrected_hits':sum(r['reject'] for r in rr),'tests':len(rr),'nominal_hits':sum(r['p_exact']<=.05 for r in rr)})
    E.csvsave(P/'DETECTION_COUNTS.csv',counts)
    minimum=[]
    for arm in E.ARMS:
        for b,_,_ in E.BANDS:
            for T in E.TIMES:
                for r in ['interference','rectified']:
                    for m in E.METHODS:
                        rr=[row for row in rows if row['arm']==arm and row['band']==b and row['effective_s']==T-2 and row['readout']==r and row['method_or_comparison']==m and row['kind']=='attenuation' and row['reject'] and row['mean']>0]
                        minimum.append({'arm':arm,'band':b,'effective_s':T-2,'readout':r,'method':m,'minimum_tested_reduction_percent':min(2.5 if row['condition']=='loss2p5' else 5. for row in rr) if rr else None})
    E.csvsave(P/'MINIMUM_TESTED_REDUCTION.csv',minimum)
    summary={'status':'COMPLETE','date':'2026-12-05','evaluation_seeds':30,'CAL':E.CAL,'donor_seeds':30,'new_pool_conditions':225,'reused_poolA_conditions':195,'tests':1152,'AR1_train_pairs':30240,'AR1_new_check_pairs':10080,'primary_area':'Gaussian_CAL_pixel_area','AR1':'sensitivity_only_9s','corrected_zero_rejections':sum(r['reject'] and r['kind']=='zero_sham' for r in rows),'zero_tests':sum(r['kind']=='zero_sham' for r in rows),'nominal_zero_rejections':sum(r['p_exact']<=.05 and r['kind']=='zero_sham' for r in rows),'not_estimable':sum(not r['estimable'] for r in rows),'human_records_opened':False,'new_neural_parameter_fits':0,'native_M1_PMFR_parameters_changed':False,'field':'synthetic_EEG_not_magnetic_MEG'}
    E.save(P/'SUMMARY.json',summary);print('MODAL_INFERENCE_COMPLETE',summary,flush=True)
if __name__=='__main__':main()