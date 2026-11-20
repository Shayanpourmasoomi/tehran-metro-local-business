from common import *
import geopandas as gpd
g=gpd.read_file('../data/tehran_grid_with_metro_buffers_finall_1.gpkg')[['grid_id','area']]
Z=pd.read_csv('iv_straight_cells.csv'); T=pd.read_csv('treatment_cells_user.csv')
def adj(P, col, never_ids):
    """log outcome minus district-year mean of never-treated cells (district x year fixed effects from controls)."""
    P=P.copy(); P['ly']=np.log1p(P[col])
    m=P[P.grid_id.isin(never_ids)].groupby(['area','yg']).ly.agg(dmean='mean',dcount='count').reset_index()
    P=P.merge(m,on=['area','yg'],how='left'); P=P[P['dcount']>=5]
    P['yadj']=P.ly-P['dmean']; return P
rows=[]
for R in (1000,1500):
    t=T[(T.R==R)&(T.old_exposed==0)].rename(columns={'g_first':'g'}); never=set(t[t.g.isna()].grid_id)
    for col in ['n_ntl','n_filers','n_incumbent','n_consumer','n_industrial','n_entry','n_entry_consumer','n_exit']:
        src='ntl' if col=='n_ntl' else 'tax'
        base=panel(src).merge(g,on='grid_id')
        P=adj(base,col,never).merge(t[['grid_id','g','first_is_infill']],on='grid_id')
        if col=='n_entry' or col=='n_entry_consumer': P=P[P.yg>=2014]
        if col=='n_exit': P=P[P.yg<=2023]
        row=dict(R=R,outcome=col)
        for name,d,ctl,gc in (('never',P,'never','g'),('notyet',P[P.g.notna()],'notyet','g'),('infill',P[P.first_is_infill==1],'notyet','g')):
            r,_=est(d,'yadj',gcol=gc,control=ctl,logy=False); row[name]=f"{r['att']:+.1f} ({r['se']:.1f})"; row[name+'_prep']=round(r['pre_p'],2)
        m=Z[Z.R==R].merge(t[['grid_id','g']],on='grid_id'); m=m[m.dist_anchor>1000]
        d=adj(base,col,set(m[m.gZ.isna()].grid_id)).merge(m[['grid_id','gZ','g']],on='grid_id')
        if col in('n_entry','n_entry_consumer'): d=d[d.yg>=2014]
        if col=='n_exit': d=d[d.yg<=2023]
        d=d[~(d.gZ>d.yg.max())]; d['D']=((d.g.notna())&(d.yg>=d.g)).astype(float)
        w=csdid.wald_did(d,'grid_id','yg','yadj','D','gZ'); row['IV']=f"{w['wald']*100:+.1f} ({w['wald_se']*100:.1f})"
        rows.append(row)
r=pd.DataFrame(rows); r.to_csv('district_adjusted.csv',index=False); pd.set_option('display.width',250); print(r.to_string(index=False))
