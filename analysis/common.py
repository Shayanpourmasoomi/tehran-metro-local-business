import pandas as pd, numpy as np, csdid, warnings; warnings.filterwarnings('ignore')
tax=pd.read_csv('../panel/tax_cell_year.csv'); tax['yg']=tax.year_greg.astype(int)
ntl=pd.read_csv('../data/tehran_ntl_panel_2013_2025_VCMCFG.csv')[['grid_id','year','mean']]; ntl['yg']=ntl.year.astype(int)
lo,hi=ntl['mean'].quantile([.01,.99]); ntl['n_ntl']=np.expm1(np.log(ntl['mean'].clip(lo,hi)))
BASE=tax[tax.year==1392].set_index('grid_id').n_filers
def panel(src):  # src: 'ntl' (2013-2025, all cells) or 'tax' (2013-2024, base>=10)
    if src=='ntl': return ntl.copy()
    return tax[tax.grid_id.isin(BASE[BASE>=10].index)].merge(ntl[['grid_id','yg','n_ntl']],on=['grid_id','yg'],how='left')
def est(d, col, gcol='g', control='never', B=999, emin=-6, emax=9, logy=True, antic=0):
    d=d.copy(); last=d.yg.max()
    if col=='n_entry': d=d[d.yg>=2014]
    if col=='n_exit': d=d[d.yg<=min(last,2023)]
    if col=='n_active_m1': d=d[d.yg<=2019]
    last=d.yg.max()
    if control=='never': d=d[~(d[gcol]>last)]
    d['y']=np.log1p(d[col]) if logy else d[col]
    out,A=csdid.run(d,'grid_id','yg','y',gcol,B=B,control=control,emin=emin,emax=emax,antic=antic); s=A.set_index('kind')
    return dict(att=s.loc['simple','att']*100,se=s.loc['simple','se']*100,pre=s.loc['pre_avg','att']*100,pre_se=s.loc['pre_avg','se']*100,
                pre_p=s.loc['pre_wald_p','se'],N=out['N'],n_tr=int((~np.isnan(out['G'])).sum())), A
