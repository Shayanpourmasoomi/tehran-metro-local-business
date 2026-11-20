"""Remaining proposal robustness checks + extra checks for the main findings.
Output: robustness2.csv (one row per test x spec)."""
from base import *
import geopandas as gpd, sys
from scipy import stats
B = 999
from cut import CUT
grid = gpd.read_file('../data/tehran_grid_with_metro_buffers_finall_1.gpkg')
cen = grid.geometry.centroid
m = pd.read_csv('../panel/metro_clean_fixed.csv')
M = gpd.GeoDataFrame(m, geometry=gpd.points_from_xy(m.lon, m.lat), crs=4326).to_crs(grid.crs)
D = np.stack([cen.distance(p).values for p in M.geometry], 1)
old = m.is_old.values == 1; yr = m.effect_year_greg.values.astype(float)
mon = m.open_month_shamsi.values; line = m.line.values
gid = grid.grid_id.values
Dnew = np.where(old[None, :], np.inf, D)
dmin_new = Dnew.min(1)
near_any = D.argmin(1)                                   # catchment = nearest station (any)
lat = cen.to_crs(4326).y.values
cov = pd.read_csv('../data/tehran_baseline_covariates_pre2015_2016_FINAL.csv')

def treat(R, shift=None):
    """first new station within R; shift(j) -> years added to station j's effect year."""
    y = yr + (shift if shift is not None else 0)
    w = Dnew <= R
    YY = np.where(w, y[None, :], np.inf); gf = YY.min(1); j = YY.argmin(1)
    return pd.DataFrame({'grid_id': gid, 'g': np.where(np.isinf(gf), np.nan, gf),
                         'old': (D[:, old] <= R).any(1), 'first_line': np.where(np.isinf(gf), np.nan, line[j]),
                         'first_st': np.where(np.isinf(gf), -1, j)})

SPECS = {  # name: (R, zone, outcome, district-adjusted)
    'NTL_all_R1000': (1000, 'all', 'n_ntl', False),
    'filers_all_R1500': (1500, 'all', 'n_filers', True),
    'incumbent_periphery_R1500': (1500, 'periphery', 'n_incumbent', True),
    'professional_periphery_R1500': (1500, 'periphery', 'n_professional', True),
    'NTL_center_R1000': (1000, 'center', 'n_ntl', False),
    'NTL_periphery_R1000': (1000, 'periphery', 'n_ntl', False),
    'incumbent_center_R1500': (1500, 'center', 'n_incumbent', True),
}

def build(spec, t=None, keep=None):
    R, zone, col, adjust = SPECS[spec]
    if t is None: t = treat(R)
    t = t[~t.old].merge(geo, on='grid_id')
    if zone == 'periphery': t = t[t.d_cbd >= CUT[R]]
    if zone == 'center': t = t[t.d_cbd < CUT[R]]
    if keep is not None: t = t[t.grid_id.isin(keep)]
    src = 'ntl' if col == 'n_ntl' else 'tax'
    base = panel(src).merge(geo[['grid_id', 'area']], on='grid_id'); base = base[base.grid_id.isin(t.grid_id)]
    if adjust: P = adj(base, col, set(t[t.g.isna()].grid_id))
    else: P = base.assign(yadj=np.log1p(base[col]))
    return P.merge(t[['grid_id', 'g']], on='grid_id')

rows = []
def rec(test, spec, att, se, pre=np.nan, pre_p=np.nan, n_tr=np.nan, N=np.nan, note=''):
    rows.append(dict(test=test, spec=spec, att=round(att, 2), se=round(se, 2), pre_avg=round(pre, 2) if pre == pre else pre,
                     pre_p=round(pre_p, 3) if pre_p == pre_p else pre_p, n_tr=n_tr, N=N, note=note))
    print(f'{test:28s} {spec:30s} {att:+6.2f} ({se:4.2f}) pre_p={pre_p} n_tr={n_tr} {note}', flush=True)

def run_est(test, spec, P, **kw):
    r, A = est(P, 'yadj', logy=False, B=B, **kw)
    rec(test, spec, r['att'], r['se'], r['pre'], r['pre_p'], r['n_tr'], r['N']); return r, A

# ---------- 0) baseline, 1) base period g-2, 2) first full year, 3) half-year rule
full = np.where(np.isnan(mon) | (mon > 1), 1, 0)
half = np.where(~np.isnan(mon) & (mon >= 7), 1, 0)
BASEA = {}
for spec in SPECS:
    R = SPECS[spec][0]
    r, A = run_est('baseline', spec, build(spec)); BASEA[spec] = (r, A)
    run_est('base_period_g-2', spec, build(spec), antic=1)
    run_est('first_full_year', spec, build(spec, treat(R, full)))
    run_est('half_year_rule', spec, build(spec, treat(R, half)))

# ---------- 4) donut: drop cells with first new station in (R, R+1000], control beyond R+1000
for spec in SPECS:
    R = SPECS[spec][0]; t = treat(R)
    drop = set(gid[(np.isnan(t.g.values)) & (dmin_new <= R + 1000)])
    run_est('donut_R_to_R+1km', spec, build(spec, t, keep=set(gid) - drop))

# ---------- 5) clustering: catchment and line, wild cluster bootstrap (Webb weights)
def cluster_se(P, clus_of_cell, Bc=9999, seed=11):
    d = P.copy(); last = d.yg.max(); d = d[~(d.g > last)]
    out = csdid.att_gt(d, 'grid_id', 'yg', 'yadj', 'g', B=2)
    th, IFa = csdid.simple_if(out)
    cl = pd.Series(out['units']).map(clus_of_cell).values
    codes, uniq = pd.factorize(cl); S = np.bincount(codes, IFa)
    rng = np.random.default_rng(seed)
    w = rng.choice(np.array([-np.sqrt(1.5), -1, -np.sqrt(.5), np.sqrt(.5), 1, np.sqrt(1.5)]), size=(Bc, len(S)))
    se = (w @ S / out['N']).std(ddof=1)
    return th * 100, se * 100, len(S)
catch = dict(zip(gid, near_any))
for spec in SPECS:
    R = SPECS[spec][0]; t = treat(R)
    ln = {g_: (f'L{int(l)}' if l == l else f'st{s}') for g_, l, s in zip(t.grid_id, t.first_line, t.first_st)}
    # never-treated: line of nearest station of any kind
    ln.update({g_: (f'L{int(line[j])}' if line[j] == line[j] else f'st{j}') for g_, j, gg in zip(gid, near_any, t.g) if gg != gg})
    P = build(spec, t)
    for name, cmap in (('cluster_catchment', catch), ('cluster_line', ln)):
        a, s, G = cluster_se(P, cmap); rec(name, spec, a, s, note=f'{G} clusters, wild bootstrap Webb')

# ---------- 6) leave-one-line-out and leave-one-cohort-out (treated cells dropped; controls kept)
for spec in ['incumbent_periphery_R1500', 'NTL_periphery_R1000', 'NTL_center_R1000']:
    R = SPECS[spec][0]; t = treat(R)
    for L in sorted(set(t.first_line.dropna())) + ['unknown']:
        drop = set(t.grid_id[(t.first_line == L)] if L != 'unknown' else t.grid_id[t.g.notna() & t.first_line.isna()])
        if not drop: continue
        run_est(f'leave_line_out_L{L}' if L != 'unknown' else 'leave_line_out_unknown', spec, build(spec, t, keep=set(gid) - drop))
    for c in sorted(t.g.dropna().unique()):
        drop = set(t.grid_id[t.g == c])
        run_est(f'leave_cohort_out_{int(c)}', spec, build(spec, t, keep=set(gid) - drop))

# ---------- 7) breakdown of the relative-magnitudes bound (approximate HonestDiD)
for spec in SPECS:
    r, A = BASEA[spec]; pre = A[(A.kind == 'event') & (A.e < 0)]
    mx = pre.att.abs().max() * 100
    post = A[(A.kind == 'event') & (A.e >= 0)]
    lo = r['att'] - 1.96 * r['se']
    rec('breakdown_Mbar', spec, (abs(r['att']) - 1.96 * r['se']) / mx if mx > 0 else np.nan, np.nan,
        note=f'max|pre event coef|={mx:.2f}; ratio of (|ATT|-1.96se) to it; >1 = robust to violations as large as the worst pre-period')

# ---------- 8) doubly robust (Sant'Anna-Zhao) with baseline covariates + overlap
def logit(X, d, it=25):
    b = np.zeros(X.shape[1])
    for _ in range(it):
        p = 1 / (1 + np.exp(-X @ b)); W = p * (1 - p)
        H = X.T @ (X * W[:, None]) + 1e-6 * np.eye(len(b)); b += np.linalg.solve(H, X.T @ (d - p))
    return 1 / (1 + np.exp(-X @ b))
def cov_matrix(ids, tax_out):
    c = cov.merge(geo[['grid_id', 'd_cbd']], on='grid_id').set_index('grid_id').reindex(ids)
    X = np.column_stack([np.log1p(c.ntl_pre.clip(lower=0)), c.d_cbd, np.log1p(c['pop'].clip(lower=0)), c.ndvi]
                        + ([np.log1p(BASE.reindex(ids).fillna(0).values)] if tax_out else []))
    X = np.nan_to_num((X - np.nanmean(X, 0)) / np.nanstd(X, 0))
    return np.column_stack([np.ones(len(ids)), X])
def dr_gt(Y, T_, G, X, rows_idx=None):
    """returns simple ATT and pre-average; Y: N x T wide, G: cohorts (nan never)."""
    never = np.isnan(G); groups = sorted(set(G[~never]) & set(T_[1:]))
    res = []
    for g in groups:
        gi = G == g
        for ti, t in enumerate(T_):
            if ti == 0: continue
            b = T_[ti - 1] if t < g else g - 1
            if b not in T_: continue
            bi = int(np.where(T_ == b)[0][0]); sub = gi | never
            dY = Y[sub, ti] - Y[sub, bi]; Xs = X[sub]; dd = gi[sub].astype(float)
            p = np.clip(logit(Xs, dd), 1e-4, 1 - 1e-4)
            bc = np.linalg.lstsq(Xs[dd == 0], dY[dd == 0], rcond=None)[0]; mres = dY - Xs @ bc
            w0 = p * (1 - dd) / (1 - p)
            att = mres[dd == 1].mean() - (w0 * mres).sum() / w0.sum()
            res.append((g, t, t - g, att, gi.sum()))
    R_ = pd.DataFrame(res, columns=['g', 't', 'e', 'att', 'n'])
    po = R_[R_.t >= R_.g]; simple = (po.att * po.n).sum() / po.n.sum()
    ev = R_.groupby('e').apply(lambda x: (x.att * x.n).sum() / x.n.sum())
    return simple, ev[ev.index < 0].mean()
def dr_est(spec, P, Bd=199, trim=None):
    d = P.copy(); last = d.yg.max(); d = d[~(d.g > last)]
    W = d.pivot(index='grid_id', columns='yg', values='yadj').dropna()
    G = d.drop_duplicates('grid_id').set_index('grid_id').g.reindex(W.index).values
    X = cov_matrix(W.index.values, SPECS[spec][2] != 'n_ntl')
    Y = W.values; T_ = np.array(W.columns, float)
    th, pr = dr_gt(Y, T_, G, X)
    rng = np.random.default_rng(5); bs = []
    for _ in range(Bd):
        ix = rng.integers(0, len(G), len(G))
        try: bs.append(dr_gt(Y[ix], T_, G[ix], X[ix]))
        except Exception: pass
    bs = np.array(bs)
    return th * 100, bs[:, 0].std() * 100, pr * 100, bs[:, 1].std() * 100, len(G), int((~np.isnan(G)).sum())
for spec in SPECS:
    a, s, p_, ps, N, ntr = dr_est(spec, build(spec))
    rec('doubly_robust_covariates', spec, a, s, p_, np.nan, ntr, N, note=f'pre_avg se {ps:.2f}; cell bootstrap 199')
# overlap: unit-level propensity of ever-treated; Crump trimming [0.1, 0.9]
for spec in SPECS:
    P = build(spec); u = P.drop_duplicates('grid_id')
    X = cov_matrix(u.grid_id.values, SPECS[spec][2] != 'n_ntl'); p = logit(X, u.g.notna().values.astype(float))
    keep = set(u.grid_id[(p >= 0.1) & (p <= 0.9)])
    qt = np.quantile(p[u.g.notna().values], [.05, .5, .95]); qc = np.quantile(p[u.g.isna().values], [.05, .5, .95])
    r, _ = est(P[P.grid_id.isin(keep)], 'yadj', logy=False, B=B)
    rec('overlap_trim_0.1_0.9', spec, r['att'], r['se'], r['pre'], r['pre_p'], r['n_tr'], r['N'],
        note=f'dropped {len(u) - len(keep)} cells; pscore treated p5/50/95 {qt.round(2).tolist()} control {qc.round(2).tolist()}')

# ---------- 9) TWFE for NTL (static), cell + year FE, cluster by cell
P = build('NTL_all_R1000'); P = P[~(P.g > P.yg.max())]
P['D'] = ((P.g.notna()) & (P.yg >= P.g)).astype(float)
def dm2(v, a, b):
    v = v - v.groupby(a).transform('mean'); return v - v.groupby(b).transform('mean')
y = P.yadj.copy(); x = P.D.copy()
for _ in range(50): y = dm2(y, P.grid_id, P.yg); x = dm2(x, P.grid_id, P.yg)
bt = (x * y).sum() / (x * x).sum(); e = y - bt * x
S = (x * e).groupby(P.grid_id).sum(); se = np.sqrt((S ** 2).sum()) / (x * x).sum()
rec('TWFE_static', 'NTL_all_R1000', bt * 100, se * 100, note='cell and year FE, cluster by cell')

# ---------- 10) distance bins with 1500-2000 bin, control beyond 2000 m (proposal version)
within = Dnew <= 2000; gfirst = np.where(within, yr[None, :], np.inf).min(1)
dfirst = np.where(within & (yr[None, :] == gfirst[:, None]), Dnew, np.inf).min(1)
cell = pd.DataFrame({'grid_id': gid, 'old': (D[:, old] <= 1500).any(1), 'g': np.where(np.isinf(gfirst), np.nan, gfirst), 'd': dfirst})
labs = ['0-500', '500-1000', '1000-1500', '1500-2000']
cell['ring'] = pd.cut(cell.d, [0, 500, 1000, 1500, 2000], labels=labs)
cell = cell[~cell.old].merge(geo, on='grid_id')
for zone, cond in (('all', cell.d_cbd >= 0), ('periphery', cell.d_cbd >= CUT[1500]), ('center', cell.d_cbd < CUT[1500])):
    cz = cell[cond]; never = set(cz[cz.g.isna()].grid_id)
    for col in ['n_incumbent', 'n_ntl', 'n_professional']:
        src = 'ntl' if col == 'n_ntl' else 'tax'
        base = panel(src).merge(geo[['grid_id', 'area']], on='grid_id'); base = base[base.grid_id.isin(cz.grid_id)]
        A = adj(base, col, never)
        for rg in labs:
            Pq = A.merge(cz[(cz.ring == rg) | cz.g.isna()][['grid_id', 'g']], on='grid_id')
            r, _ = est(Pq, 'yadj', logy=False, B=B)
            rec(f'ring_{rg}_ctrl>2000', f'{col}_{zone}', r['att'], r['se'], r['pre'], r['pre_p'], r['n_tr'], r['N'])

# ---------- 12) common sample of both measures: tax cells, 1399-1403 (2020-2024), cohorts 2021-2023
for R in (1000, 1500):
    t = treat(R); t = t[~t.old].merge(geo, on='grid_id')
    for zone, cond in (('all', t.d_cbd >= 0), ('periphery', t.d_cbd >= CUT[R]), ('center', t.d_cbd < CUT[R])):
        tz = t[cond & (t.g.isna() | t.g.between(2021, 2023))]
        base = panel('tax').merge(geo[['grid_id', 'area']], on='grid_id')
        base = base[base.grid_id.isin(tz.grid_id) & base.yg.between(2020, 2024)]
        never = set(tz[tz.g.isna()].grid_id)
        for col in ['n_ntl', 'n_filers', 'n_incumbent']:
            Pq = adj(base, col, never).merge(tz[['grid_id', 'g']], on='grid_id')
            r, _ = est(Pq, 'yadj', logy=False, B=B, emin=-3, emax=3)
            rec(f'common_sample_R{R}', f'{col}_{zone}', r['att'], r['se'], r['pre'], r['pre_p'], r['n_tr'], r['N'])

pd.DataFrame(rows).to_csv('robustness_10km.csv', index=False)
print('saved robustness_10km.csv', len(rows))
