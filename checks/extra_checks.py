"""Extra checks requested by the critique (no change to existing estimates):
(1) joint Wald pre-test e=-3..-1 (and e=-5..-1) for the distance-ring specifications of robustness_def_b.py;
(2) difference-in-differences (average 0..8 and simple ATT) on the IV sample (cells > 1 km from an anchor station)."""
import sys
src = open('robust_def_b.py').read()
exec(src.split('\nrows = []')[0])
from scipy import stats
def cells(tt):
    tt = tt[~tt.old].merge(geo, on='grid_id')
    return {'all': tt, 'centre': tt[tt.d_cbd < CUT[R]], 'periphery': tt[tt.d_cbd >= CUT[R]]}

def stack_ev(tz, gcol='g'):
    tz = tz[~(tz[gcol] > taxb.yg.max())]
    never = set(tz.grid_id[tz[gcol].isna()]); cells_ = np.array(sorted(tz.grid_id)); X_ = rademacher(cells_)
    ev, simp = {}, []
    for z in sorted(tz[gcol].dropna().unique()):
        bs = int(z) - 622
        if bs not in pbw.columns: continue
        d = cohort_panel(tz, z, never, gcol, 0, None)
        if (d[gcol] == z).sum() == 0: continue
        o = csdid.att_gt(d, 'grid_id', 'yg', 'yadj', gcol, B=2); n = int((o['G'] == z).sum())
        if n == 0: continue
        Xm = X_[o['units']].values
        for k, (e, a) in enumerate(zip(o['R'].e, o['R'].att)):
            ev.setdefault(e, []).append((n, a, Xm @ o['IF'][:, k] / o['N']))
        th, IFs = csdid.simple_if(o); simp.append((n, th, Xm @ IFs / o['N']))
    agg = lambda L: (sum(n * a for n, a, _ in L) / sum(n for n, _, _ in L), sum(n * dv for n, _, dv in L) / sum(n for n, _, _ in L))
    E = {int(e): agg(L) for e, L in ev.items() if -5 <= e <= 8}
    post = [e for e in E if e >= 0]
    pa = np.mean([E[e][0] for e in post]) * 100; pse = sd(np.mean([E[e][1] for e in post], axis=0)) * 100
    S = agg(simp)
    def joint(es):
        es = [e for e in es if e in E]
        b = np.array([E[e][0] for e in es]); Dd = np.stack([E[e][1] for e in es], 1); V = np.cov(Dd, rowvar=False)
        w = float(b @ np.linalg.pinv(V) @ b); return round(1 - stats.chi2.cdf(w, len(es)), 3)
    ntr = int(sum(n for n, _, _ in simp))
    return dict(post=round(pa, 2), post_se=round(pse, 2), simple=round(S[0] * 100, 2), simple_se=round(sd(S[1]) * 100, 2),
                p3=joint([-3, -2, -1]), p5=joint([-5, -4, -3, -2, -1]), n_tr=ntr)

out = []
# (1) rings, exactly as section 9 of robust_def_b.py
within = Dnew <= 2000; gfirst = np.where(within, yr[None, :], np.inf).min(1)
dfirst = np.where(within & (yr[None, :] == gfirst[:, None]), Dnew, np.inf).min(1)
cell = pd.DataFrame({'grid_id': gid, 'old': (D[:, old] <= 1500).any(1), 'g': np.where(np.isinf(gfirst), np.nan, gfirst), 'd': dfirst})
labs = ['0-500', '500-1000', '1000-1500', '1500-2000']
cell['ring'] = pd.cut(cell.d, [0, 500, 1000, 1500, 2000], labels=labs)
for z, cz in cells(cell.assign(first_line=np.nan)).items():
    for rg in labs:
        r = stack_ev(cz[(cz.ring == rg) | cz.g.isna()]); r.update(check='ring_' + rg, zone=z); out.append(r); print(r, flush=True)
# (2) DiD on the IV sample: drop cells within 1 km of an anchor station
sys.argv = ['x']
import iv_base
danc = pd.Series(iv_base.Danc, index=iv_base.g.grid_id.values)
T0 = treat(R); Z0 = cells(T0)
for z, tz in Z0.items():
    keep = danc.reindex(tz.grid_id).values > 1000
    r = stack_ev(tz[keep]); r.update(check='did_on_iv_sample', zone=z); out.append(r); print(r, flush=True)
    r = stack_ev(tz); r.update(check='did_baseline_check', zone=z); out.append(r); print(r, flush=True)
pd.DataFrame(out).to_csv('../results/extra_checks.csv', index=False)
print('saved')
