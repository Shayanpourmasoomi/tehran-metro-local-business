src = open('robust_def_b.py').read()
exec(src.split('\nrows = []')[0])
T0 = treat(R)
tz = T0[~T0.old].merge(geo, on='grid_id')
never = set(tz.grid_id[tz.g.isna()]); used = set(); used_never = set()
for z in sorted(tz.g.dropna().unique()):
    if int(z) - 622 not in pbw.columns: continue
    d = cohort_panel(tz, z, never, 'g', 0, None)
    W = d.pivot(index='grid_id', columns='yg', values='yadj').dropna()
    G = d.drop_duplicates('grid_id').set_index('grid_id').g.reindex(W.index).values
    if (G == z).sum() < 2 or np.isnan(G).sum() < 10: continue
    used |= set(W.index[G == z]); used_never |= set(W.index[np.isnan(G)])
print('DR treated cells used:', len(used), ' never-treated used:', len(used_never))
