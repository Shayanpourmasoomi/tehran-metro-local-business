# Event study for definition (b) with UNIVERSAL base period (g-1), full bootstrap covariance -> inputs for HonestDiD
exec(open('nb06_analysis.py').read().split('out=[]')[0])
R=1500; t=treat(R); t=t[~t.old].merge(geo,on='grid_id')
zones={'all':t.d_cbd>=0,'inner':t.d_cbd<CUT[R],'outer':t.d_cbd>=CUT[R]}
pbw=pb.pivot_table(index=['grid_id','year'],columns='base',values='n_present').fillna(0)
B=1999; ES=list(range(-5,7))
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
        o=csdid.att_gt(P,'grid_id','yg','yadj','g',B=2,base_period='universal'); n=int((o['G']==g).sum())
        X=xi[o['units']].values
        for k,(e,a) in enumerate(zip(o['R'].e,o['R'].att)):
            ev.setdefault(int(e),[]).append((n,a,X@o['IF'][:,k]/o['N']))
    est,draws=[],[]
    for e in ES:
        if e==-1 or e not in ev: continue
        L=ev[e]; W=sum(n for n,_,_ in L)
        est.append((e,sum(n*a for n,a,_ in L)/W*100, W)); draws.append(sum(n*d for n,_,d in L)/W*100)
    D=np.array(draws).T; S=np.cov(D,rowvar=False)
    E=pd.DataFrame(est,columns=['e','beta','n_treated_cells']); E['se']=np.sqrt(np.diag(S))
    E.to_csv(f'honest_beta_{z}.csv',index=False); pd.DataFrame(S,index=E.e,columns=E.e).to_csv(f'honest_sigma_{z}.csv')
    print(z); print(E.round(2).to_string(index=False))
