from base import *
OUT=['n_ntl','n_filers','n_incumbent','n_consumer','n_industrial','n_professional','n_other_services','n_entry','n_exit']
rows=[]
for R in (1000,1500):
    t=T[(T.R==R)&(T.old_exposed==0)].rename(columns={'g_first':'g'}).merge(geo,on='grid_id')
    for zone,cond in (('inner',t.d_cbd<CUT[R]),('outer',t.d_cbd>=CUT[R])):
        tz=t[cond]; never=set(tz[tz.g.isna()].grid_id)
        for col in OUT:
            src='ntl' if col=='n_ntl' else 'tax'
            base=panel(src).merge(geo[['grid_id','area']],on='grid_id')
            P=(adj(base[base.grid_id.isin(tz.grid_id)],col,never) if col!='n_ntl' else base[base.grid_id.isin(tz.grid_id)].assign(yadj=lambda x: np.log1p(x[col]))).merge(tz[['grid_id','g','first_is_infill']],on='grid_id')
            if col=='n_entry': P=P[P.yg>=2014]
            if col=='n_exit': P=P[P.yg<=2023]
            row=dict(R=R,zone=zone,outcome=col)
            r,_=est(P,'yadj',control='never',logy=False); row.update(never=r['att'],never_se=r['se'],pre_p=r['pre_p'],n_tr=r['n_tr'],N=r['N'])
            r,_=est(P[P.g.notna()],'yadj',control='notyet',logy=False); row.update(notyet=r['att'],notyet_se=r['se'])
            m=Z[Z.R==R].merge(tz[['grid_id','g']],on='grid_id'); m=m[m.dist_anchor>1000]
            d=(adj(base[base.grid_id.isin(m.grid_id)],col,set(m[m.gZ.isna()].grid_id)) if col!='n_ntl' else base[base.grid_id.isin(m.grid_id)].assign(yadj=lambda x: np.log1p(x[col]))).merge(m[['grid_id','gZ','g']],on='grid_id')
            if col=='n_entry': d=d[d.yg>=2014]
            if col=='n_exit': d=d[d.yg<=2023]
            d=d[~(d.gZ>d.yg.max())]; d['D']=((d.g.notna())&(d.yg>=d.g)).astype(float)
            try:
                w=csdid.wald_did(d,'grid_id','yg','yadj','D','gZ'); row.update(iv=w['wald']*100,iv_se=w['wald_se']*100,fs=w['fs'])
            except Exception as e: row.update(iv=np.nan,iv_se=np.nan,fs=np.nan)
            rows.append(row)
r=pd.DataFrame(rows); r.to_csv('hetero_center_periphery_10km.csv',index=False)
f=lambda a,b: '' if pd.isna(a) else f"{a:+.1f} ({b:.1f})"
s=r.assign(never=[f(a,b) for a,b in zip(r.never,r.never_se)],notyet=[f(a,b) for a,b in zip(r.notyet,r.notyet_se)],iv=[f(a,b) for a,b in zip(r.iv,r.iv_se)])
pd.set_option('display.width',250); print(s[['R','zone','outcome','never','pre_p','notyet','iv','fs','n_tr','N']].round(2).to_string(index=False))
