"""IV (straight anchor lines, Wald-DiD stacked by cohort) for definition (b): firms present before each opening.
Randomization inference with shifted lines, contamination check, and unbuilt-line placebo."""
from iv_base import *
pb=pd.read_csv('../panel/87_cell_year_present_by_base.csv')
pbw=pb.pivot_table(index=['grid_id','year'],columns='base',values='n_present').fillna(0)
R=1500
base=panel('tax').merge(geo[['grid_id','area']],on='grid_id')
t=T[(T.R==R)&(T.old_exposed==0)].merge(geo,on='grid_id')
t=t[pd.Series(Danc,index=g.grid_id.values).reindex(t.grid_id).values>1000]
ZONES={'all':t.d_cbd>=0,'inner':t.d_cbd<CUT[R],'outer':t.d_cbd>=CUT[R]}
B=999; xi_all=None
def stacked_iv(tz, gz, B=B, seed=7, need_se=True):
    tz=tz.assign(gZ=gz.reindex(tz.grid_id).values)
    never=set(tz.grid_id[tz.gZ.isna()]); cells=np.array(sorted(tz.grid_id))
    xi=pd.DataFrame(np.random.default_rng(seed).choice([-1.0,1.0],size=(B,len(cells))),columns=cells) if need_se else None
    parts=[]
    for z in sorted(tz.gZ.dropna().unique()):
        bs=int(z)-622
        if z>base.yg.max(): continue
        ids=set(tz.grid_id[tz.gZ==z])|never
        b=base[base.grid_id.isin(ids)][['grid_id','yg','year','area']].copy()
        b['n_pres']=pbw[bs].reindex(pd.MultiIndex.from_frame(b[['grid_id','year']])).fillna(0).values
        d=adj(b,'n_pres',never).merge(tz[['grid_id','gZ','g_first']],on='grid_id')
        d=d[d.gZ.isna()|(d.gZ==z)]
        if (d.gZ==z).sum()==0: continue
        d['D']=((d.g_first.notna())&(d.yg>=d.g_first)).astype(float)
        o1=csdid.att_gt(d,'grid_id','yg','yadj','gZ',B=2); rf,IFr=csdid.simple_if(o1)
        o2=csdid.att_gt(d,'grid_id','yg','D','gZ',B=2); fs,IFf=csdid.simple_if(o2)
        n=int((o1['G']==z).sum())
        dr=xi[o1['units']].values@IFr/o1['N'] if need_se else None
        df=xi[o2['units']].values@IFf/o2['N'] if need_se else None
        parts.append((z,n,rf,fs,dr,df))
    W=sum(p[1] for p in parts)
    RF=sum(p[1]*p[2] for p in parts)/W; FS=sum(p[1]*p[3] for p in parts)/W
    if not need_se: return RF
    dRF=sum(p[1]*p[4] for p in parts)/W; dFS=sum(p[1]*p[5] for p in parts)/W
    wald=RF/FS; dW=(dRF-wald*dFS)/FS
    return dict(rf=RF*100,rf_se=dRF.std(ddof=1)*100,fs=FS,fs_se=dFS.std(ddof=1),wald=wald*100,wald_se=dW.std(ddof=1)*100,
                n_z=W,detail=[(int(p[0]),p[1],round(p[2]*100,2),round(p[3],2)) for p in parts])

def ri(dist_fn, seed, sample=None, ND=200):
    """reduced form under ND randomly shifted line sets; sample: optional restricted cell table (e.g. never-treated only)"""
    rng=np.random.default_rng(seed); dist={z:[] for z in ZONES}
    for k in range(ND):
        gzs=gz_from(dist_fn(rng),R)
        for zname,cond in ZONES.items():
            tz=t[cond] if sample is None else sample[cond.reindex(sample.index)]
            try: dist[zname].append(stacked_iv(tz,gzs,need_se=False)*100)
            except Exception: pass
    return dist
gz_real=gz_from(real,R); real_rows={}
for zname,cond in ZONES.items():
    r=stacked_iv(t[cond],gz_real); r.update(zone=zname); real_rows[zname]=r; print(r,flush=True)
out=[]; draws=[]
for label,fn,seed,sample in (('shift 3-5 km (main)',shifted2,2027,None),('shift 1.5-3 km',shifted,2026,None),
                             ('shift 1.5-3 km, never-treated cells only',shifted,2026,t[t.g_first.isna()])):
    dist=ri(fn,seed,sample)
    draws+= [dict(ri=label,zone=z_,draw=i,rf=v) for z_,vals in dist.items() for i,v in enumerate(vals)]
    for zname in ZONES:
        r=dict(real_rows[zname]); a=np.array(dist[zname]); r['ri']=label
        r['ri_mean']=round(a.mean(),2); r['ri_p']=round(((np.abs(a-a.mean())>=abs(r['rf']-a.mean())).sum()+1)/(len(a)+1),3); r['ri_draws']=len(a)
        out.append(r)
x=pd.DataFrame(out)[['ri','zone','rf','rf_se','fs','fs_se','wald','wald_se','n_z','ri_mean','ri_p','ri_draws','detail']]
x.to_csv('iv_cohort_specific_all.csv',index=False); pd.DataFrame(draws).to_csv('iv_cohort_ri_draws.csv',index=False)
print(x.drop(columns='detail').round(3).to_string(index=False))

# contamination: share of placebo-path cells that actually received a station
tr=set(t.grid_id[t.g_first.notna()]); cont=[]
for name,fn in (('1.5-3km',shifted),('3-5km',shifted2)):
    rng=np.random.default_rng(1); sh=[]
    for k in range(30):
        gz=gz_from(fn(rng),R); on=set(gz.dropna().index)&set(t.grid_id); sh.append(len(on&tr)/max(len(on),1))
    cont.append(dict(lines=name,share_treated=round(np.mean(sh),2)))
on=set(gz_real.dropna().index)&set(t.grid_id); cont.append(dict(lines='real',share_treated=round(len(on&tr)/len(on),2)))
print(pd.DataFrame(cont).to_string(index=False)); pd.DataFrame(cont).to_csv('iv_cohort_contamination.csv',index=False)

# placebo: unbuilt segments (planned, no station yet), cells never treated and with no opened station within R
Tst=pd.read_pickle('stations_v2.pkl'); Tst=Tst[Tst.open_year.notna()]
SP=gpd.GeoSeries(gpd.points_from_xy(Tst.lon,Tst.lat),crs=4326).to_crs(32639); Dst=np.stack([c.distance(p).values for p in SP],1).min(1)
ub=[]
for RR in (1000,1500):
    Dp=np.stack([c.distance(LineString([P[a],P[b]])).values for _,a,b,_ in PL],1)
    yr=np.array([y for *_,y in PL],float); gzp=np.where(Dp<=RR,yr[None,:],np.inf).min(1); gzp[np.isinf(gzp)]=np.nan
    tt=T[(T.R==RR)&(T.old_exposed==0)&T.g_first.isna()].merge(geo,on='grid_id')
    tt=tt[pd.Series(Dst,index=g.grid_id.values).reindex(tt.grid_id).values>RR]
    tt=tt.assign(g_first=np.nan)
    r=stacked_iv(tt,pd.Series(gzp,index=g.grid_id.values))
    print(f"unbuilt R={RR}: RF={r['rf']:+.2f} ({r['rf_se']:.2f}) cells={r['n_z']} detail={r['detail']}")
    ub.append(dict(R=RR,rf=round(r['rf'],2),rf_se=round(r['rf_se'],2),cells=r['n_z']))
pd.DataFrame(ub).to_csv('iv_unbuilt_placebo_b.csv',index=False)
