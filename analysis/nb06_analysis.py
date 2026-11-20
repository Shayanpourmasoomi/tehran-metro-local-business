exec(open('robust_10km.py').read().split('rows = []')[0])
v=pd.read_csv('../panel/86_cell_year_incumbent_variants.csv'); pb=pd.read_csv('../panel/87_cell_year_present_by_base.csv')
base=panel('tax').merge(geo[['grid_id','area']],on='grid_id')
base=base.merge(v,on=['grid_id','year'],how='left')
for c in ['n_inc_balanced','n_inc_old','n_bridge','n_excl_wave','n_bal_9903']: base[c]=base[c].fillna(0)
base['n_wave']=base.n_filers-base.n_excl_wave
out=[]
R=1500; t=treat(R); t=t[~t.old].merge(geo,on='grid_id')
zones={'all':t.d_cbd>=0,'inner':t.d_cbd<CUT[R],'outer':t.d_cbd>=CUT[R]}
# A) simple variants with CS
for col in ['n_incumbent','n_inc_balanced','n_inc_old','n_bridge','n_excl_wave','n_wave']:
    for z,cond in zones.items():
        tz=t[cond]; b=base[base.grid_id.isin(tz.grid_id)]
        if col=='n_wave': b=b[b.yg>=2020]   # wave exists only from 1399 on
        P=adj(b,col,set(tz[tz.g.isna()].grid_id)).merge(tz[['grid_id','g']],on='grid_id')
        r,_=est(P,'yadj',logy=False,B=999)
        out.append(dict(test='variant',outcome=col,zone=z,att=round(r['att'],2),se=round(r['se'],2),pre_p=round(r['pre_p'],3),n_tr=r['n_tr']))
        print(out[-1],flush=True)
# B) cohort-specific incumbents: firms present (first filing <= year before opening), stacked by cohort
pbw=pb.pivot_table(index=['grid_id','year'],columns='base',values='n_present').fillna(0)
def stacked(zone_mask,B=999,seed=3):
    tz=t[zone_mask]; never=set(tz[tz.g.isna()].grid_id); cells=np.array(sorted(tz.grid_id))
    rng=np.random.default_rng(seed); xi=pd.DataFrame(rng.choice([-1.0,1.0],size=(B,len(cells))),columns=cells)
    th_all=0; dev=np.zeros(B); W=0; rows_g=[]
    for g in sorted(tz.g.dropna().unique()):
        bs=int(g)-622
        if g>base.yg.max() or bs>1402: continue
        ids=set(tz.grid_id[(tz.g==g)])|never
        b=base[base.grid_id.isin(ids)][['grid_id','yg','year','area']].copy()
        b['n_pres']=pbw[bs].reindex(pd.MultiIndex.from_frame(b[['grid_id','year']])).fillna(0).values
        P=adj(b,'n_pres',never).merge(tz[['grid_id','g']],on='grid_id')
        P=P[P.g.isna()|(P.g==g)]
        o=csdid.att_gt(P,'grid_id','yg','yadj','g',B=2); th,IF=csdid.simple_if(o)
        n=int((o['G']==g).sum()); 
        if n==0: continue
        d=xi[o['units']].values@IF/o['N']
        rows_g.append((g,th,n,d))
    W=sum(n for _,_,n,_ in rows_g)
    th=sum(th*n for _,th,n,_ in rows_g)/W; dev=sum(d*n for _,_,n,d in rows_g)/W
    return th*100, dev.std(ddof=1)*100, W, [(int(g),round(x*100,2),n) for g,x,n,_ in rows_g]
for z,cond in zones.items():
    a,s,W,detail=stacked(cond)
    out.append(dict(test='cohort_specific_incumbents',outcome='n_present_before_opening',zone=z,att=round(a,2),se=round(s,2),pre_p=np.nan,n_tr=W,note=str(detail)))
    print(out[-1],flush=True)
pd.DataFrame(out).to_csv('nb06_results.csv',index=False)
