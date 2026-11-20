from common import *
import geopandas as gpd
Z=pd.read_csv('iv_straight_cells.csv'); T=pd.read_csv('treatment_cells_user.csv')
# cells within R of the 15 stations not in the user's file (for an optional exclusion check)
s=pd.read_pickle('stations_v2.pkl'); s=s[~s.in_user_file & s.open_year.notna() & (s.open_year<=2025)]
g=gpd.read_file('../data/tehran_grid_with_metro_buffers_finall_1.gpkg'); c=g.geometry.centroid
P15=gpd.GeoSeries(gpd.points_from_xy(s.lon,s.lat),crs=4326).to_crs(32639)
d15=np.stack([c.distance(p).values for p in P15],1).min(1); D15=pd.Series(d15,index=g.grid_id)
OUT=['n_ntl','n_filers','n_incumbent','n_consumer','n_industrial','n_professional','n_other_services','n_entry','n_exit']
rows=[]
for R in (500,1000,1500):
    t=T[(T.R==R)&(T.old_exposed==0)].rename(columns={'g_first':'g'})
    for excl in (False,True):
        tt=t[~t.grid_id.map(D15<=R)] if excl else t
        for win,ymax in (('1392-1399',2020),('1392-1403',2025)):
            if excl and (R!=1000): continue
            for col in OUT:
                if excl and col not in ('n_ntl','n_filers','n_incumbent','n_consumer'): continue
                src='ntl' if col=='n_ntl' else 'tax'
                P=panel(src).merge(tt[['grid_id','g','first_is_infill']],on='grid_id'); P=P[P.yg<=ymax]
                row=dict(R=R,excl15=excl,window=win,outcome=col)
                r,_=est(P,col,control='never'); row.update(never=r['att'],never_se=r['se'],never_pre_p=r['pre_p'])
                r,_=est(P[P.g.notna()],col,control='notyet'); row.update(notyet=r['att'],notyet_se=r['se'])
                r,_=est(P[P.first_is_infill==1],col,control='notyet'); row.update(infill=r['att'],infill_se=r['se'])
                m=Z[Z.R==R].merge(tt[['grid_id','g']],on='grid_id'); m=m[m.dist_anchor>1000]
                d=panel(src).merge(m[['grid_id','gZ','g']],on='grid_id'); d=d[d.yg<=ymax]
                if col=='n_entry': d=d[d.yg>=2014]
                if col=='n_exit': d=d[d.yg<=min(ymax,2023)]
                d=d[~(d.gZ>d.yg.max())]; d['D']=((d.g.notna())&(d.yg>=d.g)).astype(float); d['y']=np.log1p(d[col])
                w=csdid.wald_did(d,'grid_id','yg','y','D','gZ'); row.update(iv=w['wald']*100,iv_se=w['wald_se']*100,fs=w['fs'])
                rows.append(row)
r=pd.DataFrame(rows); r.to_csv('results_user_stations.csv',index=False)
f=lambda a,b: f"{a:+.1f} ({b:.1f})"
show=r.assign(**{k:[f(a,b) for a,b in zip(r[k],r[k+'_se'])] for k in ['never','notyet','infill','iv']})
pd.set_option('display.width',250); pd.set_option('display.max_rows',300)
print(show[['R','excl15','window','outcome','never','notyet','infill','iv','fs']].round(2).to_string(index=False))
