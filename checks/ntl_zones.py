from common import *
from cut import CUT
from scipy import stats
T=pd.read_csv('treatment_cells_user.csv'); geo=pd.read_csv('cell_geo_imam.csv')
t=T[(T.R==1000)&(T.old_exposed==0)].rename(columns={'g_first':'g'}).merge(geo[['grid_id','d_cbd']],on='grid_id')
print('CUT',CUT)
def joint(out,es):
    N=out['N']; xi=np.random.default_rng(2).choice([-1.,1.],size=(999,N)); b=[];Bm=[]
    for e in es:
        th,IFe=csdid._agg(out,(out['R']['e']==e).values,None,None); b.append(th); Bm.append(xi@IFe/N)
    b=np.array(b); V=np.cov(np.stack(Bm,1),rowvar=False); return 1-stats.chi2.cdf(float(b@np.linalg.pinv(V)@b),len(b))
for z,c in (('all',t.d_cbd>=0),('centre',t.d_cbd<CUT[1000]),('periph',t.d_cbd>=CUT[1000])):
    P=panel('ntl').merge(t[c][['grid_id','g']],on='grid_id'); P=P[~(P.g>P.yg.max())]; P['y']=np.log1p(P.n_ntl)
    out=csdid.att_gt(P,'grid_id','yg','y','g',B=999)
    print(z,{str(es):round(joint(out,es),3) for es in ([-3,-2,-1],[-5,-4,-3,-2,-1],[-5,-3,-2,-1])})
