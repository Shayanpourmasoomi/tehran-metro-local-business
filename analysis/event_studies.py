"""Event-study coefficients (Callaway-Sant'Anna, varying base period) for the figures: NTL and definition (a)
incumbents by centre/periphery, citywide NTL and all filers. Definition (b) event study comes from nb06_event.py."""
exec(open('robust_10km.py').read().split('rows = []')[0])
SPECS.update({'filers_all_R1500': (1500, 'all', 'n_filers', True), 'incumbent_all_R1500': (1500, 'all', 'n_incumbent', True)})
out = []
for spec in ['NTL_all_R1000', 'NTL_center_R1000', 'NTL_periphery_R1000', 'incumbent_center_R1500', 'incumbent_periphery_R1500',
             'incumbent_all_R1500', 'filers_all_R1500']:
    r, A = est(build(spec), 'yadj', logy=False, B=999)
    ev = A[A.kind == 'event'][['e', 'att', 'se']].assign(spec=spec, att=lambda x: x.att * 100, se=lambda x: x.se * 100)
    out.append(ev); print(spec, round(r['att'], 2), round(r['se'], 2))
pd.concat(out).to_csv('event_studies.csv', index=False)

# raw trends: mean log(1+NTL) and mean log(1+filers) by year for treated cohorts vs never-treated (R1000 for NTL, R1500 for tax)
rows = []
for col, R in (('n_ntl', 1000), ('n_filers', 1500), ('n_incumbent', 1500)):
    t = treat(R); t = t[~t.old]
    grp = pd.cut(t.g, [2014, 2016, 2019, 2025], labels=['opened 2015-16', 'opened 2017-19', 'opened 2020-25']).astype(str).where(t.g.notna(), 'never treated')
    base = panel('ntl' if col == 'n_ntl' else 'tax').merge(t[['grid_id']].assign(group=grp.values), on='grid_id')
    m = base.assign(ly=np.log1p(base[col])).groupby(['group', 'yg']).ly.agg(['mean', 'count']).reset_index().assign(outcome=col, R=R)
    rows.append(m)
pd.concat(rows).to_csv('raw_trends.csv', index=False); print('saved event_studies.csv, raw_trends.csv')
