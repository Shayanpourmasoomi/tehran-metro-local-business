from common import *
from cut import CUT
from scipy import stats
T=pd.read_csv('treatment_cells_user.csv'); geo=pd.read_csv('cell_geo_imam.csv')
def joint(out,es):
    N=out['N']; xi=np.random.default_rng(2).choice([-1.,1.],size=(999,N)); b=[];Bm=[]
    for e in es:
        th,IFe=csdid._agg(out,(out['R']['e']==e).values,None,None); b.append(th); Bm.append(xi@IFe/N)
    b=np.array(b); V=np.cov(np.stack(Bm,1),rowvar=False); return 1-stats.chi2.cdf(float(b@np.linalg.pinv(V)@b),len(b))
rows=[]
for R,src in ((1000,'ntl'),(1500,'ntl'),(1500,'tax')):
    t=T[(T.R==R)&(T.old_exposed==0)].rename(columns={'g_first':'g'}).merge(geo[['grid_id','d_cbd']],on='grid_id')
    for z,c in (('all',t.d_cbd>=0),('centre',t.d_cbd<11),('periphery',t.d_cbd>=11)):
        P=panel(src).merge(t[c][['grid_id','g']],on='grid_id'); P=P[P.n_ntl.notna()]; P=P[~(P.g>P.yg.max())]; P['y']=np.log1p(P.n_ntl)
        out,A=csdid.run(P,'grid_id','yg','y','g',B=999,emin=-5,emax=8); s=A.set_index('kind')
        ev=A[A.kind=='event'].set_index('e')
        rows.append(dict(R=R,sample='full grid' if src=='ntl' else 'tax sample',zone=z,att=round(s.loc['simple','att']*100,2),se=round(s.loc['simple','se']*100,2),
            post_avg=round(s.loc['dynamic_avg','att']*100,2),post_se=round(s.loc['dynamic_avg','se']*100,2),
            e_m4=round(ev.loc[-4,'att']*100,2),p_near=round(joint(out,[-3,-2,-1]),3),p_all5=round(joint(out,[-5,-4,-3,-2,-1]),3),
            cells=out['N'],treated=int((~np.isnan(out['G'])).sum())))
r=pd.DataFrame(rows); print(r.to_string(index=False)); r.to_csv('../results/ntl_pretrend_windows.csv',index=False)
