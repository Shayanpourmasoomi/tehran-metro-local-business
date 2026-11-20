"""Randomization inference for the reduced form of the straight-line IV, (a) definition, centre/periphery split at 11 km: shift every segment 1.5-3 km."""
from iv_base import *
SPECS=[('n_ntl','periphery',1000),('n_ntl','center',1000),('n_ntl','periphery',1500),('n_ntl','center',1500),
       ('n_incumbent','periphery',1500),('n_professional','periphery',1500),('n_filers','periphery',1500)]
def rf(spec,gz):
    col,zone,R=spec
    t=T[(T.R==R)&(T.old_exposed==0)].merge(geo,on='grid_id'); t=t[Danc[t.grid_id.values-1]>1000] if False else t
    t=t[pd.Series(Danc,index=g.grid_id.values).reindex(t.grid_id).values>1000]
    if zone=='periphery': t=t[t.d_cbd>=CUT[R]]
    if zone=='center': t=t[t.d_cbd<CUT[R]]
    t=t.assign(gZ=gz.reindex(t.grid_id).values)
    src='ntl' if col=='n_ntl' else 'tax'
    base=panel(src).merge(geo[['grid_id','area']],on='grid_id'); base=base[base.grid_id.isin(t.grid_id)]
    d=(adj(base,col,set(t[t.gZ.isna()].grid_id)) if col!='n_ntl' else base.assign(yadj=np.log1p(base[col]))).merge(t[['grid_id','gZ']],on='grid_id'); d=d[~(d.gZ>d.yg.max())]
    if d.gZ.notna().sum()<10: return np.nan
    out=csdid.att_gt(d,'grid_id','yg','yadj','gZ',B=2); th,_=csdid.simple_if(out); return th*100
rng=np.random.default_rng(2026); NDRAW=200
res={sp:[] for sp in SPECS}; actual={}
for sp in SPECS: actual[sp]=rf(sp,gz_from(real,sp[2]))
for k in range(NDRAW):
    lines=shifted(rng); cache={}
    for sp in SPECS:
        R=sp[2]; cache.setdefault(R,gz_from(lines,R)); res[sp].append(rf(sp,cache[R]))
rows=[]
for sp in SPECS:
    a=np.array(res[sp]); a=a[~np.isnan(a)]
    rows.append(dict(outcome=sp[0],zone=sp[1],R=sp[2],actual_RF=round(actual[sp],2),placebo_mean=round(a.mean(),2),placebo_sd=round(a.std(),2),
                     p_two_sided=round(((np.abs(a-a.mean())>=abs(actual[sp]-a.mean())).sum()+1)/(len(a)+1),3),n_draws=len(a)))
ri=pd.DataFrame(rows); print(ri.to_string(index=False)); ri.to_csv('iv_randomization_inference_10km.csv',index=False)
pd.DataFrame([dict(outcome=sp[0],zone=sp[1],R=sp[2],draw=i,rf=v) for sp in SPECS for i,v in enumerate(res[sp])]).to_csv('iv_ri_draws_10km.csv',index=False)
