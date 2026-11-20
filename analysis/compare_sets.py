from common import *
Z=pd.read_csv('iv_straight_cells.csv')
SETS={'user list':'treatment_cells_user.csv','v2 first-open':'treatment_cells_v2.csv','v2 operational L7':'treatment_cells_v2B.csv'}
R=1000; rows=[]
for sname,f in SETS.items():
    T=pd.read_csv(f); T=T[(T.R==R)&(T.old_exposed==0)].rename(columns={'g_first':'g'})
    for win,ymax in (('1392-1399',2020),('1392-1403',2025)):
        for src,col in (('ntl','n_ntl'),('tax','n_filers'),('tax','n_incumbent'),('tax','n_consumer')):
            P=panel(src).merge(T[['grid_id','g']+(['first_is_infill'] if 'first_is_infill' in T else [])],on='grid_id'); P=P[P.yg<=ymax]
            row=dict(stations=sname,window=win,outcome=col)
            r,_=est(P,col,control='never'); row['DiD_never']=f"{r['att']:+.1f} ({r['se']:.1f})"
            r,_=est(P[P.g.notna()],col,control='notyet'); row['DiD_notyet']=f"{r['att']:+.1f} ({r['se']:.1f})"
            if 'first_is_infill' in P:
                r,_=est(P[P.first_is_infill==1],col,control='notyet'); row['infill']=f"{r['att']:+.1f} ({r['se']:.1f})"
                m=Z[Z.R==R].merge(T[['grid_id','g']],on='grid_id'); m=m[m.dist_anchor>1000]
                d=panel(src).merge(m[['grid_id','gZ','g']],on='grid_id'); d=d[d.yg<=ymax]; d=d[~(d.gZ>d.yg.max())]
                d['D']=((d.g.notna())&(d.yg>=d.g)).astype(float); d['y']=np.log1p(d[col])
                w=csdid.wald_did(d,'grid_id','yg','y','D','gZ'); row['IV_straight']=f"{w['wald']*100:+.1f} ({w['wald_se']*100:.1f})"; row['FS']=round(w['fs'],2)
            rows.append(row)
out=pd.DataFrame(rows).fillna(''); out.to_csv('compare_station_sets.csv',index=False)
pd.set_option('display.width',250); print(out.to_string(index=False))
