"""Approximate relative-magnitudes breakdown (own calculation) from the universal-base event study of definition (b).
The official HonestDiD (R) is run in the last section of the notebook on the same inputs."""
import pandas as pd, numpy as np
rows=[]
for z in ['all','inner','outer']:
    E=pd.read_csv(f'honest_beta_{z}.csv'); S=pd.read_csv(f'honest_sigma_{z}.csv',index_col=0).values
    pre=E[E.e<0].sort_values('e'); d=np.r_[pre.beta.values,0.0]          # delta_-5..-2, delta_-1 = 0
    M=np.abs(np.diff(d)).max(); post=(E.e>=0).values; ep=E.e[post].values
    for name,l in [('e=0',(E.e==0).astype(float).values),('avg 0..6',post.astype(float)/post.sum()),('e=6',(E.e==6).astype(float).values)]:
        th=l@E.beta.values; se=np.sqrt(l@S@l); k=(l[post]*(ep+1)).sum()
        rows.append(dict(zone=z,target=name,est=round(th,2),se=round(se,2),max_pre_jump=round(M,2),approx_breakdown_Mbar=round(max(th-1.96*se,0)/(M*k),2)))
r=pd.DataFrame(rows); print(r.to_string(index=False)); r.to_csv('honest_approx.csv',index=False)
