import sys; sys.path.insert(0,'.')
from common import *
from scipy import stats
T=pd.read_csv('treatment_cells_user.csv'); geo=pd.read_csv('cell_geo_imam.csv')
t=T[(T.R==1000)&(T.old_exposed==0)].rename(columns={'g_first':'g'})
P=panel('ntl').merge(t[['grid_id','g']],on='grid_id'); last=P.yg.max(); P=P[~(P.g>last)]
P['y']=np.log1p(P.n_ntl)
out=csdid.att_gt(P,'grid_id','yg','y','g',B=999)
R=out['R']; R['att']*=100; R['se']*=100
print("ATT(g,t) at e=-4 by cohort:"); print(R[R.e==-4][['g','t','att','se','n_g']].round(2).to_string(index=False))
print("\nNTL year-on-year city mean change (all cells):")
m=P.groupby('yg').y.mean(); print((m.diff()*100).round(2).to_string())
# joint tests over different lead windows
def joint(out, es):
    import numpy as np
    A=[]
    N=out['N']; rng=np.random.default_rng(2); xi=rng.choice([-1.,1.],size=(999,N))
    b=[];Bm=[]
    for e in es:
        th,IFe=csdid._agg(out,(out['R']['e']==e).values,None,None); b.append(th); Bm.append(xi@IFe/N)
    b=np.array(b); V=np.cov(np.stack(Bm,1),rowvar=False); w=float(b@np.linalg.pinv(np.atleast_2d(V))@b)
    return 1-stats.chi2.cdf(w,len(b))
out['R']['att']/=100; out['R']['se']/=100
for es in ([-3,-2,-1],[-5,-4,-3,-2,-1],[-5,-3,-2,-1],[-6,-5,-4,-3,-2,-1]):
    print(es,'joint p =',round(joint(out,es),3))
