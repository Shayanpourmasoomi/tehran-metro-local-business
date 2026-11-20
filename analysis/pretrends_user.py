from common import *
Z=pd.read_csv('iv_straight_cells.csv'); T=pd.read_csv('treatment_cells_user.csv')
rows=[]
for R in (1000,1500):
    t=T[(T.R==R)&(T.old_exposed==0)].rename(columns={'g_first':'g'})
    for col in ['n_ntl','n_filers','n_incumbent','n_consumer']:
        src='ntl' if col=='n_ntl' else 'tax'
        P=panel(src).merge(t[['grid_id','g','first_is_infill']],on='grid_id')
        out={}
        r,_=est(P,col,control='never'); out['never']=r
        r,_=est(P[P.g.notna()],col,control='notyet'); out['notyet']=r
        r,_=est(P[P.first_is_infill==1],col,control='notyet'); out['infill']=r
        m=Z[Z.R==R].merge(t[['grid_id']],on='grid_id'); m=m[m.dist_anchor>1000]
        r,_=est(panel(src).merge(m[['grid_id','gZ']],on='grid_id'),col,gcol='gZ'); out['IV_RF']=r
        for k,r in out.items(): rows.append(dict(R=R,outcome=col,design=k,pre_avg=round(r['pre'],2),pre_se=round(r['pre_se'],2),pre_wald_p=round(r['pre_p'],3),n=r['N'],n_tr=r['n_tr']))
x=pd.DataFrame(rows); print(x.to_string(index=False)); x.to_csv('pretrends_user.csv',index=False)
