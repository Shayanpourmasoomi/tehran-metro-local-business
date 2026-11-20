from base import *
OUTS=['n_filers','n_incumbent','n_consumer','n_industrial','n_professional','n_other_services','n_entry','n_exit']
B=4999; rng=np.random.default_rng(11)
rows=[]
for R in (1500,1000):
    t=T[(T.R==R)&(T.old_exposed==0)].rename(columns={'g_first':'g'}).merge(geo,on='grid_id')
    for zone,cond in (('all',t.d_cbd>=0),('inner',t.d_cbd<CUT[R]),('outer',t.d_cbd>=CUT[R])):
        tz=t[cond]; never=set(tz[tz.g.isna()].grid_id)
        base=panel('tax').merge(geo[['grid_id','area']],on='grid_id'); base=base[base.grid_id.isin(tz.grid_id)]
        res={}; allids=sorted(base.grid_id.unique()); XI=pd.DataFrame(rng.choice([-1.0,1.0],size=(B,len(allids))),columns=allids)
        for col in OUTS:
            P=adj(base,col,never).merge(tz[['grid_id','g']],on='grid_id')
            if col=='n_entry': P=P[P.yg>=2014]
            if col=='n_exit': P=P[P.yg<=2023]
            P=P[~(P.g>P.yg.max())]
            W=P.pivot(index='grid_id',columns='yg',values='yadj').sort_index(); ids=W.index[~W.isna().any(axis=1)]
            out=csdid.att_gt(P,'grid_id','yg','yadj','g',B=2); th,IF=csdid.simple_if(out)
            boot=XI[ids].values@IF/len(ids); se=boot.std(ddof=1)
            res[col]=(th*100,se*100,boot/se)
        t_obs=np.array([abs(res[c][0]/res[c][1]) for c in OUTS]); T_b=np.abs(np.column_stack([res[c][2] for c in OUTS]))
        # Romano-Wolf stepdown
        order=np.argsort(-t_obs); prw=np.zeros(len(OUTS)); prev=0
        for k,j in enumerate(order):
            rem=order[k:]; maxb=T_b[:,rem].max(1); p=(maxb>=t_obs[j]).mean(); prev=max(prev,p); prw[j]=prev
        from scipy import stats
        praw=2*(1-stats.norm.cdf(t_obs))
        # BH q-values
        o=np.argsort(praw); q=np.empty_like(praw); m_=len(praw); cm=1
        for rank,j in reversed(list(enumerate(o,1))): cm=min(cm,praw[j]*m_/rank); q[j]=cm
        for i,c in enumerate(OUTS):
            rows.append(dict(R=R,zone=zone,outcome=c,att=round(res[c][0],2),se=round(res[c][1],2),p_raw=round(praw[i],3),p_romano_wolf=round(prw[i],3),q_bh=round(q[i],3)))
x=pd.DataFrame(rows); x.to_csv('multiple_testing_10km.csv',index=False); pd.set_option('display.width',200); print(x.to_string(index=False))
