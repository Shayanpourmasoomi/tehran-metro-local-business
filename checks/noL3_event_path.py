src = open('robust_def_b.py').read()
exec(src.split('\nrows = []')[0])
from scipy import stats
k = pd.read_csv('../panel/metro_new_stations_construction.csv'); fill = k.set_index('station_raw_name').line
lf = m.line.copy(); miss = lf.isna() & (m.is_old == 0); lf[miss] = m.station_raw_name[miss].map(fill); line = lf.values
def cells(tt):
    tt = tt[~tt.old].merge(geo, on='grid_id')
    return {'all': tt, 'centre': tt[tt.d_cbd < CUT[R]], 'periphery': tt[tt.d_cbd >= CUT[R]]}
def stack_ev(tz):
    tz = tz[~(tz.g > taxb.yg.max())]
    never = set(tz.grid_id[tz.g.isna()]); cells_ = np.array(sorted(tz.grid_id)); X_ = rademacher(cells_)
    ev = {}; coh = {}
    for z in sorted(tz.g.dropna().unique()):
        if int(z) - 622 not in pbw.columns: continue
        d = cohort_panel(tz, z, never, 'g', 0, None)
        if (d.g == z).sum() == 0: continue
        o = csdid.att_gt(d, 'grid_id', 'yg', 'yadj', 'g', B=2); n = int((o['G'] == z).sum())
        if n == 0: continue
        coh[int(z)] = n
        Xm = X_[o['units']].values
        for kk, (e, a) in enumerate(zip(o['R'].e, o['R'].att)):
            ev.setdefault(e, []).append((n, a, Xm @ o['IF'][:, kk] / o['N']))
    agg = lambda L: (sum(n * a for n, a, _ in L) / sum(n for n, _, _ in L), sum(n * dv for n, _, dv in L) / sum(n for n, _, _ in L), sum(n for n, _, _ in L))
    E = {int(e): agg(L) for e, L in ev.items() if -5 <= e <= 8}
    def avg(es):
        es = [e for e in es if e in E]
        return round(np.mean([E[e][0] for e in es]) * 100, 2), round(sd(np.mean([E[e][1] for e in es], axis=0)) * 100, 2)
    def joint(es):
        es = [e for e in es if e in E]; b = np.array([E[e][0] for e in es]); D_ = np.stack([E[e][1] for e in es], 1)
        return round(1 - stats.chi2.cdf(float(b @ np.linalg.pinv(np.atleast_2d(np.cov(D_, rowvar=False))) @ b), len(es)), 3)
    path = {e: (round(E[e][0] * 100, 2), round(sd(E[e][1]) * 100, 2), E[e][2]) for e in sorted(E)}
    return dict(cohorts=coh, avg08=avg(range(0, 9)), avg03=avg(range(0, 4)), avg46=avg(range(4, 7)), p3=joint([-3, -2, -1]), path=path)
Z0 = cells(treat(R)); rows = []
for z in ('all', 'centre', 'periphery'):
    tz = Z0[z]
    for lab, sub in (('baseline', tz), ('no Line 3', tz[tz.first_line != 3])):
        r = stack_ev(sub)
        print(z, lab, 'cohorts', r['cohorts']); print('   avg0-8', r['avg08'], 'avg0-3', r['avg03'], 'avg4-6', r['avg46'], 'pre p3', r['p3'])
        print('   path', {e: v for e, v in r['path'].items()}, flush=True)
        for e, (a, se, n) in r['path'].items():
            rows.append(dict(zone=z, sample=lab, e=e, att=a, se=se, treated_cells_at_e=n, avg_0_8=r['avg08'][0], avg_0_8_se=r['avg08'][1],
                             avg_0_3=r['avg03'][0], avg_0_3_se=r['avg03'][1], avg_4_6=r['avg46'][0], avg_4_6_se=r['avg46'][1], pretest_3yr_p=r['p3']))
pd.DataFrame(rows).to_csv('../results/noL3_event_path.csv', index=False)
