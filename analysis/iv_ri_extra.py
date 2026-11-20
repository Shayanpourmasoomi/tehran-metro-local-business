"""Randomization inference for further specs + placebo on unbuilt segments (L6 south, L7 Takhti), (a) definition."""
from iv_base import *
SPECS=[('n_incumbent','all',1500),('n_incumbent','center',1500),('n_filers','all',1500),('n_ntl','all',1000)]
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
ri=pd.DataFrame(rows); print(ri.to_string(index=False)); ri.to_csv('iv_ri_extra.csv',index=False)

# (2) placebo: unbuilt segments, fake opening 2019 / 2017
ub=[]
Tst=pd.read_pickle('stations_v2.pkl'); Tst=Tst[Tst.open_year.notna()]
SP=gpd.GeoSeries(gpd.points_from_xy(Tst.lon,Tst.lat),crs=4326).to_crs(32639); Dst=np.stack([c.distance(p).values for p in SP],1).min(1)
for R in (1000,1500):
    Dp=np.stack([c.distance(LineString([P[a],P[b]])).values for _,a,b,_ in PL],1)
    yr=np.array([y for *_,y in PL],float); gzp=np.where(Dp<=R,yr[None,:],np.inf).min(1); gzp[np.isinf(gzp)]=np.nan
    t=T[(T.R==R)&(T.old_exposed==0)&T.g_first.isna()].merge(geo,on='grid_id')   # never actually treated
    t=t.assign(gZ=pd.Series(gzp,index=g.grid_id.values).reindex(t.grid_id).values)
    t=t[pd.Series(Dst,index=g.grid_id.values).reindex(t.grid_id).values>R]          # no opened station (any list) within R
    for col in ['n_ntl','n_filers','n_incumbent']:
        src='ntl' if col=='n_ntl' else 'tax'
        base=panel(src).merge(geo[['grid_id','area']],on='grid_id'); base=base[base.grid_id.isin(t.grid_id)]
        d=adj(base,col,set(t[t.gZ.isna()].grid_id)).merge(t[['grid_id','gZ']],on='grid_id')
        if d.gZ.notna().sum()==0: print(R,col,'no placebo cells'); continue
        r,_=est(d,'yadj',gcol='gZ',control='never',logy=False)
        print(f'placebo unbuilt R={R} {col}: RF={r["att"]:+.2f} ({r["se"]:.2f}) n_placebo_cells={r["n_tr"]}')
        ub.append(dict(R=R,outcome=col,rf=round(r['att'],2),se=round(r['se'],2),n_placebo_cells=r['n_tr']))
pd.DataFrame(ub).to_csv('iv_unbuilt_placebo_a.csv',index=False)
