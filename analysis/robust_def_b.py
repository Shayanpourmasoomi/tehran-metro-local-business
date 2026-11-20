"""Proposal robustness checks for the main tax outcome: firms present before each opening (definition b),
R = 1,500 m, district x year adjusted, stacked by cohort. Zones: whole city, centre (< 11 km), periphery (>= 11 km).
Each row reports the post-opening average of event-time effects (e = 0..8), the simple ATT and the pre-opening average.
Output: robustness_def_b.csv"""
exec(open('robust_10km.py').read().split('rows = []')[0])   # treat(), cov, BASE, geo, D/Dnew, mon, line, gid, near_any, CUT
_r = open('robust_10km.py').read(); exec('def logit' + _r.split('def logit')[1].split('def dr_gt')[0])   # logit(), cov_matrix()
R = 1500; B = 999; EMIN, EMAX = -5, 8
pb = pd.read_csv('../panel/87_cell_year_present_by_base.csv')
pbw = pb.pivot_table(index=['grid_id', 'year'], columns='base', values='n_present').fillna(0)
taxb = panel('tax').merge(geo[['grid_id', 'area']], on='grid_id')
sd = lambda v: float(np.std(v, ddof=1))

def rademacher(cells, seed=3):
    return pd.DataFrame(np.random.default_rng(seed).choice([-1.0, 1.0], size=(B, len(cells))), columns=cells)

def cohort_panel(tz, z, never, gcol, antic, years):
    ids = set(tz.grid_id[tz[gcol] == z]) | never
    b = taxb[taxb.grid_id.isin(ids)][['grid_id', 'yg', 'year', 'area']].copy()
    if years: b = b[b.yg.between(*years)]
    b['n_pres'] = pbw[int(z) - 622 - antic].reindex(pd.MultiIndex.from_frame(b[['grid_id', 'year']])).fillna(0).values
    d = adj(b, 'n_pres', never).merge(tz[['grid_id', gcol]], on='grid_id')
    return d[d[gcol].isna() | (d[gcol] == z)]

def stack_b(tz, gcol='g', antic=0, xi=None, years=None):
    """stacked CS-DiD for definition (b); xi: B x cells multiplier draws (default Rademacher by cell)."""
    tz = tz[~(tz[gcol] > taxb.yg.max())]   # cohorts opening after the panel ends are dropped (as in the main estimates)
    never = set(tz.grid_id[tz[gcol].isna()]); cells = np.array(sorted(tz.grid_id))
    X_ = rademacher(cells) if xi is None else xi(cells)
    ev, simp = {}, []
    for z in sorted(tz[gcol].dropna().unique()):
        bs = int(z) - 622 - antic
        if bs not in pbw.columns: continue
        d = cohort_panel(tz, z, never, gcol, antic, years)
        if (d[gcol] == z).sum() == 0: continue
        o = csdid.att_gt(d, 'grid_id', 'yg', 'yadj', gcol, B=2, antic=antic); n = int((o['G'] == z).sum())
        if n == 0: continue
        Xm = X_[o['units']].values
        for k, (e, a) in enumerate(zip(o['R'].e, o['R'].att)):
            ev.setdefault(e, []).append((n, a, Xm @ o['IF'][:, k] / o['N']))
        th, IFs = csdid.simple_if(o); simp.append((n, th, Xm @ IFs / o['N']))
    agg = lambda L: (sum(n * a for n, a, _ in L) / sum(n for n, _, _ in L), sum(n * dv for n, _, dv in L) / sum(n for n, _, _ in L))
    E = {e: agg(L) for e, L in ev.items() if EMIN <= e <= EMAX}
    post = [e for e in E if e >= 0]; pre = [e for e in E if e < 0]
    pa = np.mean([E[e][0] for e in post]); pd_ = np.mean([E[e][1] for e in post], axis=0)
    qa = np.mean([E[e][0] for e in pre]) if pre else np.nan; qd = np.mean([E[e][1] for e in pre], axis=0) if pre else None
    S = agg(simp)
    return dict(post=pa * 100, post_se=sd(pd_) * 100, pre=qa * 100, pre_se=sd(qd) * 100 if qd is not None else np.nan,
                simple=S[0] * 100, simple_se=sd(S[1]) * 100, n_tr=int(sum(n for n, _, _ in simp)))

rows = []
def rec(test, zone, r, note=''):
    rows.append(dict(test=test, zone=zone, **{k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}, note=note))
    print(f"{test:28s} {zone:9s} post {r['post']:+6.2f} ({r['post_se']:.2f})  simple {r['simple']:+6.2f} ({r['simple_se']:.2f})  pre {r['pre']:+5.2f}  n={r['n_tr']} {note}", flush=True)

def cells(tt):
    tt = tt[~tt.old].merge(geo, on='grid_id')
    return {'all': tt, 'centre': tt[tt.d_cbd < CUT[R]], 'periphery': tt[tt.d_cbd >= CUT[R]]}

full = np.where(np.isnan(mon) | (mon > 1), 1, 0)
half = np.where(~np.isnan(mon) & (mon >= 7), 1, 0)
T0 = treat(R); Z0 = cells(T0)
# 0-3) baseline, base period g-2, first full year, half-year rule
for z, tz in Z0.items(): rec('baseline', z, stack_b(tz))
for z, tz in Z0.items(): rec('base_period_g-2', z, stack_b(tz, antic=1), 'incumbents = firms present by g-2')
for z, tz in cells(treat(R, full)).items(): rec('first_full_year', z, stack_b(tz))
for z, tz in cells(treat(R, half)).items(): rec('half_year_rule', z, stack_b(tz))
# 4) donut: drop never-treated cells within R+1 km of a new station
far = set(gid[dmin_new > R + 1000])
for z, tz in Z0.items(): rec('donut_R_to_R+1km', z, stack_b(tz[tz.g.notna() | tz.grid_id.isin(far)]))
# 5) clustering by station catchment and by metro line (wild cluster bootstrap, Webb weights)
catch = dict(zip(gid, near_any))
ln = {g_: (f'L{int(l)}' if l == l else f'st{s}') for g_, l, s in zip(T0.grid_id, T0.first_line, T0.first_st)}
ln.update({g_: (f'L{int(line[j])}' if line[j] == line[j] else f'st{j}') for g_, j, gg in zip(gid, near_any, T0.g) if gg != gg})
WEBB = np.array([-np.sqrt(1.5), -1, -np.sqrt(.5), np.sqrt(.5), 1, np.sqrt(1.5)])
def cluster_xi(cmap, seed=11):
    def f(cs):
        cl = pd.Series(cs).map(cmap).values; codes, uniq = pd.factorize(cl)
        w = np.random.default_rng(seed).choice(WEBB, size=(B, len(uniq)))
        return pd.DataFrame(w[:, codes], columns=cs)
    return f
for name, cmap in (('cluster_catchment', catch), ('cluster_line', ln)):
    for z, tz in Z0.items():
        rec(name, z, stack_b(tz, xi=cluster_xi(cmap)), f'{len(set(pd.Series(tz.grid_id).map(cmap)))} clusters, wild bootstrap Webb')
# 6) leave one line / one cohort out (treated cells of that line or cohort dropped)
for z in ('all', 'periphery'):
    tz = Z0[z]
    for L in sorted(set(tz.first_line.dropna())):
        rec(f'leave_line_out_L{int(L)}', z, stack_b(tz[tz.first_line != L]))
    for c in sorted(tz.g.dropna().unique()):
        if (tz.g == c).sum() >= 5: rec(f'leave_cohort_out_{int(c)}', z, stack_b(tz[tz.g != c]))
# 7) overlap trimming: propensity of ever-treated on baseline covariates, keep [0.1, 0.9]
for z, tz in Z0.items():
    X = cov_matrix(tz.grid_id.values, True); p = logit(X, tz.g.notna().values.astype(float))
    keep = (p >= 0.1) & (p <= 0.9)
    rec('overlap_trim_0.1_0.9', z, stack_b(tz[keep]), f'dropped {int((~keep).sum())} cells')
# 8) doubly robust (Sant'Anna-Zhao), stacked by cohort, cell bootstrap
def dr_stack(tz, ix=None):
    never = set(tz.grid_id[tz.g.isna()]); ev = {}; simp = []
    for z in sorted(tz.g.dropna().unique()):
        if int(z) - 622 not in pbw.columns: continue
        d = cohort_panel(tz, z, never, 'g', 0, None)
        W = d.pivot(index='grid_id', columns='yg', values='yadj').dropna()
        if ix is not None: W = W.loc[[c for c in ix if c in W.index]]
        G = d.drop_duplicates('grid_id').set_index('grid_id').g.reindex(W.index).values
        if (G == z).sum() < 2 or np.isnan(G).sum() < 10: continue
        Xc = cov_matrix(W.index.values, True); Y = W.values; T_ = np.array(W.columns, float)
        gi = G == z; nv = np.isnan(G)
        for ti, t in enumerate(T_):
            if ti == 0: continue
            b = T_[ti - 1] if t < z else z - 1
            if b not in T_: continue
            bi = int(np.where(T_ == b)[0][0]); sub = gi | nv
            dY = Y[sub, ti] - Y[sub, bi]; Xs = Xc[sub]; dd = gi[sub].astype(float)
            pr = np.clip(logit(Xs, dd), 1e-4, 1 - 1e-4)
            bc = np.linalg.lstsq(Xs[dd == 0], dY[dd == 0], rcond=None)[0]; mres = dY - Xs @ bc
            w0 = pr * (1 - dd) / (1 - pr)
            ev.setdefault(t - z, []).append((gi.sum(), mres[dd == 1].mean() - (w0 * mres).sum() / w0.sum()))
    E = {e: sum(n * a for n, a in L) / sum(n for n, _ in L) for e, L in ev.items() if EMIN <= e <= EMAX}
    return np.mean([E[e] for e in E if e >= 0]), np.mean([E[e] for e in E if e < 0])
for z, tz in Z0.items():
    post, pre = dr_stack(tz); cl = np.array(sorted(tz.grid_id)); rng = np.random.default_rng(5); bs = []
    for _ in range(99):
        try: bs.append(dr_stack(tz, list(rng.choice(cl, len(cl)))))
        except Exception: pass
    bs = np.array(bs)
    rec('doubly_robust_covariates', z, dict(post=post * 100, post_se=bs[:, 0].std() * 100, pre=pre * 100, pre_se=bs[:, 1].std() * 100,
                                         simple=np.nan, simple_se=np.nan, n_tr=int((tz.g <= taxb.yg.max()).sum())), 'cell bootstrap 99; covariates: baseline NTL, distance to centre, population, NDVI, filers 1392')
# 9) distance rings around the first new station; controls farther than 2 km from any new station
within = Dnew <= 2000; gfirst = np.where(within, yr[None, :], np.inf).min(1)
dfirst = np.where(within & (yr[None, :] == gfirst[:, None]), Dnew, np.inf).min(1)
cell = pd.DataFrame({'grid_id': gid, 'old': (D[:, old] <= 1500).any(1), 'g': np.where(np.isinf(gfirst), np.nan, gfirst), 'd': dfirst})
labs = ['0-500', '500-1000', '1000-1500', '1500-2000']
cell['ring'] = pd.cut(cell.d, [0, 500, 1000, 1500, 2000], labels=labs)
for z, cz in cells(cell.assign(first_line=np.nan)).items():
    for rg in labs:
        rec(f'ring_{rg}_ctrl>2000', z, stack_b(cz[(cz.ring == rg) | cz.g.isna()]))
# 10) common sample 1399-1403 (2020-2024), cohorts 2021-2023
for z, tz in Z0.items():
    rec('common_sample_1399_1403', z, stack_b(tz[tz.g.isna() | tz.g.between(2021, 2023)], years=(2020, 2024)))
pd.DataFrame(rows).to_csv('robustness_def_b.csv', index=False)
print('saved robustness_def_b.csv', len(rows))
