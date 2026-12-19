from pathlib import Path
import numpy as np,pandas as pd
import sys
p=Path(sys.argv[1])
a=pd.read_csv(p/'per_anatomy.csv')
a['negative']=a.MSC_polarity< -1e-12
a['consistent']=a.MSC_order_max< -1e-12
a['strict']=a.MSC_worst_order_seed< -1e-12
a['largest']=(a.MSC_dominant=='polarity')&a.negative
a['alt_negative']=a.MSC_alt< -1e-12
a['power']=(a.D_dominant=='common')&(a.D_common<0)
a['nonzero']=a.minority>0
a['alt_disagree']=a.different_units>0
a['alt_diff']=abs(a.MSC_polarity-a.MSC_alt)
a['flip_pos']=a.MSC_flip>1e-12
a['flip_dom']=a.MSC_flip>0.01
def agg(g):
    t=g.mean(numeric_only=True).drop(columns=['anatomy'],errors='ignore')
    for k in ['negative','consistent','strict','largest','power','alt_negative','alt_disagree','flip_pos','nonzero']:
        t[k]=g[k].sum()
    for k in ['MSC_polarity','MSC_total','MSC_flip','D_polarity','D_common','MSC_alt']:
        for q in [.1,.5,.9]: t[k+str(int(q*100))]=g[k].quantile(q)
    return t
g=agg(a.groupby(['study','model','gap','offset','arm']))
g.to_csv(p/'grouped.csv')
b=a.query('study=="P22" and gap==16 and arm=="B"')
cols='MSC_polarity MSC_weight MSC_residual MSC_flip MSC_alt negative consistent largest strict power D_common D_polarity'.split()
k=a.query('study!="ref" and gap==16 and offset==0 and arm=="B"')
def pairs(x):
    out=[]
    for key,w in x.groupby(['study','model','gap','arm']):
        parts=w.pivot(index='anatomy',columns='offset',values=['MSC_polarity','MSC_total','MSC_alt','MSC_flip','D_common','D_polarity','MSC_weight','MSC_residual'])
        d=(parts.xs(-8,axis=1,level=1)+parts.xs(8,axis=1,level=1))/2-parts.xs(0,axis=1,level=1)
        out.append(d.assign(study=key[0],model=key[1],gap=key[2],arm=key[3]))
    return pd.concat(out).reset_index()
d=pairs(a.query('study!="ref" and gap!=20'))
d.to_csv(p/'paired.csv',index=False)
w=d.groupby(['study','model','gap','arm'])
z=w.mean(numeric_only=True).drop(columns='anatomy')
for c in ['MSC_polarity','MSC_alt','MSC_total','MSC_flip']:
    z[c+'_positive']=w[c].apply(lambda y: (y>1e-12).sum())
    z[c+'_10']=w[c].quantile(.1);z[c+'_90']=w[c].quantile(.9)
z.to_csv(p/'contrast.csv')
