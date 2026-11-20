"""Centre/periphery heterogeneity at the cut (11 km from Imam Khomeini Sq).
For the cut and zone (all / centre / periphery):
  NTL (R=1000) and incumbents (a) (R=1500): CS-DiD simple ATT + Wald-DiD IV (straight anchor lines, 1 km donut);
  definition (b) (firms present before each opening, R=1500, stacked by cohort): event-time DiD (pre avg, post avg, e=6)
  plus the simple ATT (all post cohort-years pooled); stacked IV with the same two aggregations: simple Wald ratio, and by
  event time (ratio of reduced form to first stage at each e; e=6 and the average of e=0..8).
  Note: simple aggregations weight short horizons more (late cohorts only reach e=0..2), so simple < post average.
Outputs: cutoff_sensitivity.csv (one row per cut x outcome x method x zone), cutoff_event_b.csv (event-time DiD and IV, def. b)."""
exec(open('robust_10km.py').read().split('rows = []')[0])          # treat(), build(), SPECS, est, adj, geo, T, Z, CUT
from iv_base import gz_from, real, Danc, g as grid_iv
CUTS = (11.0,); MAIN = CUT[1500]; B = 999; EMIN, EMAX = -5, 8
pb = pd.read_csv('../panel/87_cell_year_present_by_base.csv')
pbw = pb.pivot_table(index=['grid_id', 'year'], columns='base', values='n_present').fillna(0)
taxb = panel('tax').merge(geo[['grid_id', 'area']], on='grid_id')
rows, evrows = [], []
def zones(t, cut):
    return {'all': t.d_cbd >= 0, 'centre': t.d_cbd < cut, 'periphery': t.d_cbd >= cut}
def rec(**k):
    rows.append(k); print({a: (round(v, 3) if isinstance(v, float) else v) for a, v in k.items()}, flush=True)

# ---------- 1) NTL and incumbents (a): DiD
for spec, R, col, adjust in (('NTL', 1000, 'n_ntl', False), ('incumbents_a', 1500, 'n_incumbent', True)):
    t = treat(R); t = t[~t.old].merge(geo, on='grid_id'); SPECS['_c'] = (R, 'all', col, adjust)
    for cut in CUTS:
        for zone, cond in zones(t, cut).items():
            if zone == 'all' and cut != MAIN: continue
            r, _ = est(build('_c', keep=set(t.grid_id[cond])), 'yadj', logy=False, B=B)
            rec(cut=cut, outcome=spec, method='DiD', zone=zone, att=r['att'], se=r['se'], pre_p=r['pre_p'], n_tr=r['n_tr'])
# ---------- 2) NTL and incumbents (a): Wald-DiD IV
for spec, R, col in (('NTL', 1000, 'n_ntl'), ('incumbents_a', 1500, 'n_incumbent')):
    t = T[(T.R == R) & (T.old_exposed == 0)].rename(columns={'g_first': 'g'}).merge(geo, on='grid_id')
    base0 = panel('ntl' if col == 'n_ntl' else 'tax').merge(geo[['grid_id', 'area']], on='grid_id')
    for cut in CUTS:
        for zone, cond in zones(t, cut).items():
            if zone == 'all' and cut != MAIN: continue
            m_ = Z[Z.R == R].merge(t[cond][['grid_id', 'g']], on='grid_id'); m_ = m_[m_.dist_anchor > 1000]
            bb = base0[base0.grid_id.isin(m_.grid_id)]
            d = (adj(bb, col, set(m_[m_.gZ.isna()].grid_id)) if col != 'n_ntl' else bb.assign(yadj=np.log1p(bb[col]))).merge(m_[['grid_id', 'gZ', 'g']], on='grid_id')
            d = d[~(d.gZ > d.yg.max())]; d['D'] = ((d.g.notna()) & (d.yg >= d.g)).astype(float)
            w = csdid.wald_did(d, 'grid_id', 'yg', 'yadj', 'D', 'gZ')
            rec(cut=cut, outcome=spec, method='IV', zone=zone, att=w['wald'] * 100, se=w['wald_se'] * 100, fs=w['fs'], n_tr=int(m_.gZ.notna().sum()))

# ---------- 3) definition (b): stacked event-time DiD (actual opening year g)
def stacked_event(tz, gcol, D_col=None, seed=3):
    """stack cohorts of gcol; outcome = firms present before that cohort's opening (district x year adjusted).
    Returns {e: [(n, att, dev)]} for the outcome and, if D_col, for the treatment dummy (first stage)."""
    never = set(tz.grid_id[tz[gcol].isna()]); cells = np.array(sorted(tz.grid_id))
    xi = pd.DataFrame(np.random.default_rng(seed).choice([-1.0, 1.0], size=(B, len(cells))), columns=cells)
    ev_y, ev_d, simp = {}, {}, []
    for z in sorted(tz[gcol].dropna().unique()):
        if z > taxb.yg.max(): continue
        ids = set(tz.grid_id[tz[gcol] == z]) | never
        b = taxb[taxb.grid_id.isin(ids)][['grid_id', 'yg', 'year', 'area']].copy()
        b['n_pres'] = pbw[int(z) - 622].reindex(pd.MultiIndex.from_frame(b[['grid_id', 'year']])).fillna(0).values
        keep = ['grid_id', gcol] + (['g_first'] if D_col else [])
        d = adj(b, 'n_pres', never).merge(tz[keep], on='grid_id'); d = d[d[gcol].isna() | (d[gcol] == z)]
        if (d[gcol] == z).sum() == 0: continue
        for yv, ev in (('yadj', ev_y), ('D', ev_d)) if D_col else (('yadj', ev_y),):
            if yv == 'D': d['D'] = ((d.g_first.notna()) & (d.yg >= d.g_first)).astype(float)
            o = csdid.att_gt(d, 'grid_id', 'yg', yv, gcol, B=2); n = int((o['G'] == z).sum()); X = xi[o['units']].values
            for k, (e, a) in enumerate(zip(o['R'].e, o['R'].att)):
                ev.setdefault(e, []).append((n, a, X @ o['IF'][:, k] / o['N']))
            if yv == 'yadj': th, IFs = csdid.simple_if(o); simp.append((n, th, X @ IFs / o['N']))   # simple ATT of this cohort
    agg = lambda L: (sum(n * a for n, a, _ in L) / sum(n for n, _, _ in L), sum(n * dv for n, _, dv in L) / sum(n for n, _, _ in L))
    Ey = {e: agg(L) for e, L in ev_y.items() if EMIN <= e <= EMAX}
    Ed = {e: agg(L) for e, L in ev_d.items() if EMIN <= e <= EMAX} if D_col else None
    return Ey, Ed, agg(simp)
sd = lambda dv: float(np.std(dv, ddof=1))
t = treat(1500); t = t[~t.old].merge(geo, on='grid_id')
for cut in CUTS:
    for zone, cond in zones(t, cut).items():
        if zone == 'all' and cut != MAIN: continue
        Ey, _, S = stacked_event(t[cond], 'g')
        rec(cut=cut, outcome='def_b', method='DiD simple', zone=zone, att=S[0] * 100, se=sd(S[1]) * 100, n_tr=int(t[cond].g.notna().sum()))
        pre = [e for e in Ey if e < 0]; post = [e for e in Ey if e >= 0]
        for term, es in (('pre_avg', pre), ('post_avg', post), ('e=6', [6])):
            a = np.mean([Ey[e][0] for e in es]); dv = np.mean([Ey[e][1] for e in es], axis=0)
            rec(cut=cut, outcome='def_b', method='DiD ' + term, zone=zone, att=a * 100, se=sd(dv) * 100, n_tr=int(t[cond].g.notna().sum()))
        for e in sorted(Ey): evrows.append(dict(cut=cut, zone=zone, method='DiD', e=int(e), att=Ey[e][0] * 100, se=sd(Ey[e][1]) * 100))

# ---------- 4) definition (b): stacked IV, overall (simple) and by event time
ti = T[(T.R == 1500) & (T.old_exposed == 0)].merge(geo, on='grid_id')
ti = ti[pd.Series(Danc, index=grid_iv.grid_id.values).reindex(ti.grid_id).values > 1000]
ti['gZ'] = gz_from(real, 1500).reindex(ti.grid_id).values
src = open('iv_cohort_b.py').read(); exec('def stacked_iv' + src.split('def stacked_iv')[1].split('def ri(')[0])
base = taxb; R = 1500
for cut in CUTS:
    for zone, cond in zones(ti, cut).items():
        if zone == 'all' and cut != MAIN: continue
        tz = ti[cond]
        r = stacked_iv(tz.drop(columns='gZ'), gz_from(real, 1500))
        rec(cut=cut, outcome='def_b', method='IV simple', zone=zone, att=r['wald'], se=r['wald_se'], fs=r['fs'], rf=r['rf'], n_tr=r['n_z'])
        Ey, Ed, _ = stacked_event(tz, 'gZ', D_col=True, seed=7)
        es = sorted(set(Ey) & set(Ed))
        for e in es:
            iv = Ey[e][0] / Ed[e][0] if Ed[e][0] > 0.05 else np.nan
            dv = (Ey[e][1] - iv * Ed[e][1]) / Ed[e][0] if iv == iv else None
            evrows.append(dict(cut=cut, zone=zone, method='IV', e=int(e), att=iv * 100, se=sd(dv) * 100 if dv is not None else np.nan,
                               rf=Ey[e][0] * 100, fs=Ed[e][0]))
        for term, sel in (('post_avg', [e for e in es if e >= 0]), ('e=6', [6])):
            rf = np.mean([Ey[e][0] for e in sel]); fs = np.mean([Ed[e][0] for e in sel])
            drf = np.mean([Ey[e][1] for e in sel], axis=0); dfs = np.mean([Ed[e][1] for e in sel], axis=0)
            iv = rf / fs; dv = (drf - iv * dfs) / fs
            rec(cut=cut, outcome='def_b', method='IV ' + term, zone=zone, att=iv * 100, se=sd(dv) * 100, fs=fs, rf=rf * 100, n_tr=r['n_z'])

out = pd.DataFrame(rows); out.to_csv('cutoff_sensitivity.csv', index=False)
pd.DataFrame(evrows).to_csv('cutoff_event_b.csv', index=False)
out['est'] = [f"{a:+.1f} ({s:.1f})" for a, s in zip(out.att, out.se)]
pd.set_option('display.width', 250)
print(out.pivot_table(index=['outcome', 'method'], columns=['cut', 'zone'], values='est', aggfunc='first', sort=False).to_string())
