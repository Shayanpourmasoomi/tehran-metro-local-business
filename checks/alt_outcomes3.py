exec(open('district_adj.py').read().split('rows=[]')[0])
R=1500; t=T[(T.R==R)&(T.old_exposed==0)].rename(columns={'g_first':'g'}); never=set(t[t.g.isna()].grid_id)
rows=[]
for col in ('n_filers','n_entry','n_exit'):
    base=panel('tax').merge(g,on='grid_id'); P=adj(base,col,never).merge(t[['grid_id','g']],on='grid_id')
    if col=='n_entry': P=P[P.yg>=2014]
    if col=='n_exit': P=P[P.yg<=2023]
    r,_=est(P,'yadj',control='never',logy=False,emin=-3,emax=8)
    rows.append(dict(outcome=col,p_near=round(r['pre_p'],3)))
print(pd.DataFrame(rows).to_string(index=False)); pd.DataFrame(rows).to_csv('../results/alt_outcomes_p3.csv',index=False)
