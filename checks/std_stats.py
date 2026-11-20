"""Standard-table statistics: N obs, cells, clusters, means, TWFE R2, first-stage F with cell / catchment / line clustering."""
import warnings; warnings.filterwarnings('ignore')
src = open('cutoff_sensitivity.py').read()
exec(src.split('# ---------- 1)')[0])
OUT = '../results/'
sd = lambda dv: float(np.std(dv, ddof=1))
rows = []
def rec(**k):
    rows.append(k); print({a: (round(v, 4) if isinstance(v, float) else v) for a, v in k.items()}, flush=True)

# ---------- helper: two-way FE regression with R2 and cluster SE
def twfe(P, y, x, a, b, cl):
    P = P.reset_index(drop=True)
    Y, X = P[y].astype(float), P[x].astype(float)
    sst = ((Y - Y.mean()) ** 2).sum()
    def dm2(v):
        for _ in range(60):
            v = v - v.groupby(P[a]).transform('mean'); v = v - v.groupby(P[b]).transform('mean')
        return v
    yt, xt = dm2(Y), dm2(X)
    bt = (xt * yt).sum() / (xt * xt).sum(); e = yt - bt * xt
    S = (xt * e).groupby(P[cl]).sum(); ncl = P[cl].nunique()
    se = np.sqrt((S ** 2).sum() * ncl / (ncl - 1)) / (xt * xt).sum()
    ssr = (e ** 2).sum()
    return dict(b=bt * 100, se=se * 100, r2_within=1 - ssr / (yt ** 2).sum(), r2_overall=1 - ssr / sst, n_obs=len(P), n_cl=ncl)

# ---------- 1) tax def (b): stacked DiD stats + stacked TWFE
sb = src.split('def stacked_event')[1].split('# ---------- 4)')[0].split('sd = lambda')[0]
sb = sb.replace("        if (d[gcol] == z).sum() == 0: continue",
 "        if (d[gcol] == z).sum() == 0: continue\n"
 "        STK.append(dict(z=z, n_obs=len(d), cells=set(d.grid_id), n_tr=int((d[gcol] == z).sum()), n_ctl=int(d[gcol].isna().sum()),\n"
 "                        mean_tr=float(b[(b.grid_id.isin(set(tz.grid_id[tz[gcol] == z]))) & (b.year == int(z) - 622)].n_pres.mean()),\n"
 "                        frame=d[['grid_id', 'yg', 'yadj', gcol]].assign(stack=int(z))))")
exec('def stacked_event' + sb)
t = treat(1500); t = t[~t.old].merge(geo, on='grid_id')
for zone, cond in zones(t, 11.0).items():
    STK = []
    Ey, _, S = stacked_event(t[cond], 'g')
    n_obs = sum(s['n_obs'] for s in STK); cells = set().union(*[s['cells'] for s in STK])
    n_tr = sum(s['n_tr'] for s in STK); mean_tr = np.average([s['mean_tr'] for s in STK], weights=[s['n_tr'] for s in STK])
    ctl = max(s['n_ctl'] for s in STK)
    P = pd.concat([s['frame'] for s in STK]); P['D'] = ((P['g'] == P['stack']) & (P['yg'] >= P['stack'])).astype(float)
    P['ci'] = P['grid_id'].astype(str) + '_' + P['stack'].astype(str); P['yi'] = P['yg'].astype(str) + '_' + P['stack'].astype(str)
    w = twfe(P, 'yadj', 'D', 'ci', 'yi', 'grid_id')
    rec(block='TAX_DiD', zone=zone, n_obs=n_obs, n_cells=len(cells), n_treated=n_tr, n_control=ctl, n_stacks=len(STK), mean_firms_treated_g1=mean_tr,
        twfe_b=w['b'], twfe_se=w['se'], twfe_r2_within=w['r2_within'], twfe_r2_overall=w['r2_overall'], twfe_n=w['n_obs'], twfe_ncl=w['n_cl'])

# ---------- 2) tax IV: obs and F with cell / catchment / line clustering
ti = T[(T.R == 1500) & (T.old_exposed == 0)].merge(geo, on='grid_id')
ti = ti[pd.Series(Danc, index=grid_iv.grid_id.values).reindex(ti.grid_id).values > 1000]
ti['gZ'] = gz_from(real, 1500).reindex(ti.grid_id).values
base = taxb; R = 1500
catch = pd.Series(near_any, index=gid); lin = pd.Series(line[near_any], index=gid).astype(str)
s2 = open('iv_cohort_b.py').read(); body = 'def stacked_iv' + s2.split('def stacked_iv')[1].split('def ri(')[0]
old_s = "xi=pd.DataFrame(np.random.default_rng(seed).choice([-1.0,1.0],size=(B,len(cells))),columns=cells) if need_se else None"
assert old_s in body
body = body.replace(old_s, "xi=make_xi(cells,B,seed) if need_se else None")
body = body.replace("        d['D']=((d.g_first.notna())&(d.yg>=d.g_first)).astype(float)", "        d['D']=((d.g_first.notna())&(d.yg>=d.g_first)).astype(float); OBSIV.append(len(d))")
exec(body)
CL = None
def make_xi(cells, B, seed):
    rng = np.random.default_rng(seed)
    if CL is None: return pd.DataFrame(rng.choice([-1.0, 1.0], size=(B, len(cells))), columns=cells)
    cl = np.array(['na' if (v != v) else str(v) for v in CL.reindex(cells).values], dtype=object); uc = np.unique(cl); X = rng.choice([-1.0, 1.0], size=(B, len(uc)))
    return pd.DataFrame(X[:, np.searchsorted(uc, cl)], columns=cells)
tgz = gz_from(real, 1500)
for zone, cond in zones(ti, 11.0).items():
    tz = ti[cond]; res = {}
    for nm, cm in (('cell', None), ('catchment', catch), ('line', lin)):
        CL = cm; OBSIV = []
        r = stacked_iv(tz.drop(columns='gZ'), tgz); res[nm] = r
        ncl = len(set(tz.grid_id)) if cm is None else int(cm.reindex(tz.grid_id).fillna(-1).nunique())
        rec(block='TAX_IV', zone=zone, cluster=nm, n_clusters=ncl, n_obs=sum(OBSIV), rf=r['rf'], rf_se=r['rf_se'], fs=r['fs'], fs_se=r['fs_se'],
            F=(r['fs'] / r['fs_se']) ** 2, wald=r['wald'], wald_se=r['wald_se'], n_z=r['n_z'])
CL = None

# ---------- 3) NTL: DiD obs, TWFE with R2, IV obs
for zone in ('all', 'centre', 'periphery'):
    tt = treat(1000); tt = tt[~tt.old].merge(geo, on='grid_id'); SPECS['_c'] = (1000, 'all', 'n_ntl', False)
    cond = zones(tt, 11.0)[zone]
    P = build('_c', keep=set(tt.grid_id[cond])); P = P[~(P.g > P.yg.max())].copy()
    P['D'] = ((P.g.notna()) & (P.yg >= P.g)).astype(float)
    w = twfe(P, 'yadj', 'D', 'grid_id', 'yg', 'grid_id')
    pre = P[(P.g.notna()) & (P.yg < P.g)]
    rec(block='NTL_DiD', zone=zone, n_obs=len(P), n_cells=P.grid_id.nunique(), n_treated=int(P[P.g.notna()].grid_id.nunique()),
        n_control=int(P[P.g.isna()].grid_id.nunique()), mean_radiance_pre_treated=float(pre.n_ntl.mean()),
        twfe_b=w['b'], twfe_se=w['se'], twfe_r2_within=w['r2_within'], twfe_r2_overall=w['r2_overall'])

pd.DataFrame(rows).to_csv(OUT + 'std_stats.csv', index=False)
print('DONE')
