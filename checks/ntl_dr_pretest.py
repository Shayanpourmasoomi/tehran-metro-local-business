src=open('robust_10km.py').read()
exec(src.split('# ---------- 0)')[0])
exec('def logit'+src.split('def logit')[1].split('def dr_gt')[0])
from scipy import stats
EV=list(range(-5,9))
def dr_ev(Y,T_,G,X):
    never=np.isnan(G); groups=sorted(set(G[~never])&set(T_[1:])); res=[]
    for g in groups:
        gi=G==g
        for ti,t in enumerate(T_):
            if ti==0: continue
            b=T_[ti-1] if t<g else g-1
            if b not in T_: continue
            bi=int(np.where(T_==b)[0][0]); sub=gi|never
            dY=Y[sub,ti]-Y[sub,bi]; Xs=X[sub]; dd=gi[sub].astype(float)
            p=np.clip(logit(Xs,dd),1e-4,1-1e-4)
            bc=np.linalg.lstsq(Xs[dd==0],dY[dd==0],rcond=None)[0]; mres=dY-Xs@bc
            w0=p*(1-dd)/(1-p); res.append((g,t,t-g,mres[dd==1].mean()-(w0*mres).sum()/w0.sum(),gi.sum()))
    R_=pd.DataFrame(res,columns=['g','t','e','att','n']); po=R_[R_.t>=R_.g]
    ev=R_.groupby('e').apply(lambda x:(x.att*x.n).sum()/x.n.sum()).reindex(EV)
    return np.r_[(po.att*po.n).sum()/po.n.sum(), ev.values]
rows=[]
for spec in ['NTL_all_R1000','NTL_center_R1000','NTL_periphery_R1000']:
    d=build(spec); d=d[~(d.g>d.yg.max())]
    W=d.pivot(index='grid_id',columns='yg',values='yadj').dropna()
    G=d.drop_duplicates('grid_id').set_index('grid_id').g.reindex(W.index).values
    X=cov_matrix(W.index.values,False); Y=W.values; T_=np.array(W.columns,float)
    th=dr_ev(Y,T_,G,X); rng=np.random.default_rng(5); bs=[]
    for _ in range(199):
        ix=rng.integers(0,len(G),len(G))
        try: bs.append(dr_ev(Y[ix],T_,G[ix],X[ix]))
        except Exception: pass
    bs=np.array(bs)*100; th=th*100; se=bs.std(0)
    ev=dict(zip(EV,th[1:])); evse=dict(zip(EV,se[1:]))
    def jt(es):
        k=[EV.index(e)+1 for e in es]; b=th[k]; V=np.cov(bs[:,k],rowvar=False)
        return 1-stats.chi2.cdf(float(b@np.linalg.pinv(V)@b),len(es))
    post=[EV.index(e)+1 for e in range(0,9)]
    pa=th[post].mean(); pse=bs[:,post].mean(1).std()
    rows.append(dict(spec=spec,simple=round(th[0],2),simple_se=round(se[0],2),post_avg=round(pa,2),post_se=round(pse,2),
        p_near=round(jt([-3,-2,-1]),3),p_all5=round(jt([-5,-4,-3,-2,-1]),3),
        **{f'e{e}':f"{ev[e]:.2f} ({evse[e]:.2f})" for e in EV}))
    print(rows[-1],flush=True)
pd.DataFrame(rows).to_csv('../results/ntl_dr_pretest.csv',index=False)
