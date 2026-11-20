exec(open('district_adj.py').read().split('rows=[]')[0])
R=1500; t=T[(T.R==R)&(T.old_exposed==0)].rename(columns={'g_first':'g'}); never=set(t[t.g.isna()].grid_id)
rows=[]
for col,lab in (('n_filers','All filers'),('n_entry','Entrants (first return in year t)'),('n_exit','Exits (last return in year t)')):
    base=panel('tax').merge(g,on='grid_id')
    P=adj(base,col,never).merge(t[['grid_id','g']],on='grid_id')
    if col=='n_entry': P=P[P.yg>=2014]
    if col=='n_exit': P=P[P.yg<=2023]
    r,A=est(P,'yadj',control='never',logy=False,emin=-5,emax=8); s=A.set_index('kind')
    rows.append(dict(outcome=lab,post_avg=round(s.loc['dynamic_avg','att']*100,1),post_se=round(s.loc['dynamic_avg','se']*100,1),
      simple=round(r['att'],1),simple_se=round(r['se'],1),pre=round(r['pre'],1),pre_se=round(r['pre_se'],1),pre_p=round(r['pre_p'],3),cells=r['N'],treated=r['n_tr'],
      years=f"{int(P.yg.min())}-{int(P.yg.max())}"))
d=pd.DataFrame(rows); print(d.to_string(index=False)); d.to_csv('../results/alt_outcomes.csv',index=False)
