src = open('robust_def_b.py').read()
exec(src.split('\nrows = []')[0])
from scipy import stats
def cells(tt):
    tt = tt[~tt.old].merge(geo, on='grid_id')
    return {'all': tt, 'centre': tt[tt.d_cbd < CUT[R]], 'periphery': tt[tt.d_cbd >= CUT[R]]}
def stack_ev(tz, years=None):
    tz = tz[~(tz.g > taxb.yg.max())]
    never = set(tz.grid_id[tz.g.isna()]); cells_ = np.array(sorted(tz.grid_id)); X_ = rademacher(cells_)
    ev = {}
    for z in sorted(tz.g.dropna().unique()):
        if int(z) - 622 not in pbw.columns: continue
        d = cohort_panel(tz, z, never, 'g', 0, years)
        if (d.g == z).sum() == 0: continue
        o = csdid.att_gt(d, 'grid_id', 'yg', 'yadj', 'g', B=2); n = int((o['G'] == z).sum())
        Xm = X_[o['units']].values
        for k, (e, a) in enumerate(zip(o['R'].e, o['R'].att)):
            ev.setdefault(e, []).append((n, a, Xm @ o['IF'][:, k] / o['N']))
    agg = lambda L: (sum(n * a for n, a, _ in L) / sum(n for n, _, _ in L), sum(n * dv for n, _, dv in L) / sum(n for n, _, _ in L))
    E = {int(e): agg(L) for e, L in ev.items() if -5 <= e <= 8}
    pre = [e for e in sorted(E) if -3 <= e < 0]
    b = np.array([E[e][0] for e in pre]); Dd = np.stack([E[e][1] for e in pre], 1); V = np.atleast_2d(np.cov(Dd, rowvar=False))
    w = float(b @ np.linalg.pinv(V) @ b)
    post = [e for e in E if e >= 0]
    return dict(post=round(np.mean([E[e][0] for e in post]) * 100, 2), post_se=round(sd(np.mean([E[e][1] for e in post], axis=0)) * 100, 2),
                leads=pre, lead_vals=[round(E[e][0] * 100, 2) for e in pre], p=round(1 - stats.chi2.cdf(w, len(pre)), 4), posts=sorted(post))
Z0 = cells(treat(R))
rows=[]
for z, tz in Z0.items():
    r = stack_ev(tz[tz.g.isna() | tz.g.between(2021, 2023)], years=(2020, 2024)); print(z, r)
    rows.append(dict(zone=z, post_avg=r['post'], post_se=r['post_se'], leads=' '.join(map(str, r['leads'])), lead_coefs=' '.join(map(str, r['lead_vals'])), p_joint_leads=r['p']))
pd.DataFrame(rows).to_csv('../results/short_sample_pretest.csv', index=False)
