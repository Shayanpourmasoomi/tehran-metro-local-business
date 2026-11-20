"""3-year joint pre-test (e=-3..-1) for the night-light distance rings of robust_10km.py (section 9); same estimator,
same sample; only emin changes (the simple ATT does not depend on emin, which is checked against robustness_10km.csv)."""
exec(open('robust_10km.py').read().split('rows = []')[0])
rows = []
within = Dnew <= 2000; gfirst = np.where(within, yr[None, :], np.inf).min(1)
dfirst = np.where(within & (yr[None, :] == gfirst[:, None]), Dnew, np.inf).min(1)
cell = pd.DataFrame({'grid_id': gid, 'old': (D[:, old] <= 1500).any(1), 'g': np.where(np.isinf(gfirst), np.nan, gfirst), 'd': dfirst})
labs = ['0-500', '500-1000', '1000-1500', '1500-2000']
cell['ring'] = pd.cut(cell.d, [0, 500, 1000, 1500, 2000], labels=labs)
cell = cell[~cell.old].merge(geo, on='grid_id')
out = []
for zone, cond in (('periphery', cell.d_cbd >= CUT[1500]), ('center', cell.d_cbd < CUT[1500])):
    cz = cell[cond]; never = set(cz[cz.g.isna()].grid_id)
    base = panel('ntl').merge(geo[['grid_id', 'area']], on='grid_id'); base = base[base.grid_id.isin(cz.grid_id)]
    A = adj(base, 'n_ntl', never)
    for rg in labs:
        Pq = A.merge(cz[(cz.ring == rg) | cz.g.isna()][['grid_id', 'g']], on='grid_id')
        r, _ = est(Pq, 'yadj', logy=False, B=B, emin=-3)
        out.append(dict(ring=rg, zone=zone, att=round(r['att'], 2), se=round(r['se'], 2), p3=round(r['pre_p'], 3), n_tr=r['n_tr']))
        print(out[-1], flush=True)
pd.DataFrame(out).to_csv('../results/ntl_ring_p3.csv', index=False)
