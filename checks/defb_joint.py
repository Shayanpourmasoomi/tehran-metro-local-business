exec(open('nb06_analysis.py').read().split('out=[]')[0])
R=1500; t=treat(R); t=t[~t.old].merge(geo,on='grid_id')
zones={'all':t.d_cbd>=0,'inner':t.d_cbd<CUT[R],'outer':t.d_cbd>=CUT[R]}
pbw=pb.pivot_table(index=['grid_id','year'],columns='base',values='n_present').fillna(0)
B=999; rows=[]
for z,cond in zones.items():
    tz=t[cond]; never=set(tz[tz.g.isna()].grid_id); cells=np.array(sorted(tz.grid_id))
    xi=pd.DataFrame(np.random.default_rng(3).choice([-1.0,1.0],size=(B,len(cells))),columns=cells)
    ev={}
    for g in sorted(tz.g.dropna().unique()):
        bs=int(g)-622
        if g>base.yg.max(): continue
        ids=set(tz.grid_id[tz.g==g])|never
        b=base[base.grid_id.isin(ids)][['grid_id','yg','year','area']].copy()
        b['n_pres']=pbw[bs].reindex(pd.MultiIndex.from_frame(b[['grid_id','year']])).fillna(0).values
        P=adj(b,'n_pres',never).merge(tz[['grid_id','g']],on='grid_id'); P=P[P.g.isna()|(P.g==g)]
        o=csdid.att_gt(P,'grid_id','yg','yadj','g',B=2); n=int((o['G']==g).sum())
        X=xi[o['units']].values
        for k,(e,a) in enumerate(zip(o['R'].e,o['R'].att)):
            ev.setdefault(e,[]).append((n,a,X@o['IF'][:,k]/o['N']))
    est_e={}
    for e,L in sorted(ev.items()):
        if e<-5 or e>8: continue
        W=sum(n for n,_,_ in L); est_e[e]=(sum(n*a for n,a,_ in L)/W, sum(n*d for n,_,d in L)/W)
    pre=[e for e in est_e if e<0]; post=[e for e in est_e if e>=0]
    for name,es in (('pre_avg',pre),('post_avg',post)):
        a=np.mean([est_e[e][0] for e in es]); d=np.mean([est_e[e][1] for e in es],axis=0)
        rows.append(dict(zone=z,term=name,att=round(a*100,2),se=round(d.std(ddof=1)*100,2)))
    for e in sorted(est_e): rows.append(dict(zone=z,term=f'e={int(e)}',att=round(est_e[e][0]*100,2),se=round(est_e[e][1].std(ddof=1)*100,2)))


    from scipy import stats
    for es in ([-3,-2,-1],[-5,-4,-3,-2,-1],[-5,-3,-2,-1]):
        b=np.array([est_e[e][0] for e in es]); D=np.stack([est_e[e][1] for e in es],1); V=np.cov(D,rowvar=False)
        w=float(b@np.linalg.pinv(V)@b); print(z,es,'joint p =',round(1-stats.chi2.cdf(w,len(es)),3))
