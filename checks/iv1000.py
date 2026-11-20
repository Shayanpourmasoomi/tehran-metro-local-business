"""Tax IV (firms present before opening) with R = 1000 m; SE clustered by station catchment (and by cell for comparison)."""
import warnings; warnings.filterwarnings('ignore')
src = open('cutoff_sensitivity.py').read()
exec(src.split('# ---------- 1)')[0])
OUT = '../results/'
R = 1000
ti = T[(T.R == R) & (T.old_exposed == 0)].merge(geo, on='grid_id')
ti = ti[pd.Series(Danc, index=grid_iv.grid_id.values).reindex(ti.grid_id).values > 1000]
base = taxb
catch = pd.Series(near_any, index=gid)
s2 = open('iv_cohort_b.py').read(); body = 'def stacked_iv' + s2.split('def stacked_iv')[1].split('def ri(')[0]
old_s = "xi=pd.DataFrame(np.random.default_rng(seed).choice([-1.0,1.0],size=(B,len(cells))),columns=cells) if need_se else None"
assert old_s in body
body = body.replace(old_s, "xi=make_xi(cells,B,seed) if need_se else None")
body = body.replace("        d['D']=((d.g_first.notna())&(d.yg>=d.g_first)).astype(float)", "        d['D']=((d.g_first.notna())&(d.yg>=d.g_first)).astype(float); OBSIV.append(len(d))")
pb = pd.read_csv('../panel/87_cell_year_present_by_base.csv')
pbw = pb.pivot_table(index=['grid_id', 'year'], columns='base', values='n_present').fillna(0)
exec(body)
CL = None
def make_xi(cells, B, seed):
    rng = np.random.default_rng(seed)
    if CL is None: return pd.DataFrame(rng.choice([-1.0, 1.0], size=(B, len(cells))), columns=cells)
    cl = np.array(['na' if (v != v) else str(v) for v in CL.reindex(cells).values], dtype=object); uc = np.unique(cl); X = rng.choice([-1.0, 1.0], size=(B, len(uc)))
    return pd.DataFrame(X[:, np.searchsorted(uc, cl)], columns=cells)
tgz = gz_from(real, R)
rows = []
for zone, cond in zones(ti, 11.0).items():
    tz = ti[cond]
    for nm, cm in (('cell', None), ('catchment', catch)):
        CL = cm; OBSIV = []
        r = stacked_iv(tz.drop(columns='gZ', errors='ignore'), tgz)
        ncl = len(set(tz.grid_id)) if cm is None else int(cm.reindex(tz.grid_id).fillna(-1).nunique())
        d = dict(R=R, zone=zone, cluster=nm, n_clusters=ncl, n_obs=sum(OBSIV), rf=r['rf'], rf_se=r['rf_se'], fs=r['fs'], fs_se=r['fs_se'],
                 F=(r['fs'] / r['fs_se']) ** 2, wald=r['wald'], wald_se=r['wald_se'], n_z=r['n_z'], detail=str(r['detail']))
        rows.append(d); print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in d.items()}, flush=True)
CL = None
pd.DataFrame(rows).to_csv(OUT + 'iv1000.csv', index=False); print('DONE')
