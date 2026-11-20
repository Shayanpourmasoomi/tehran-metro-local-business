"""True number of distinct cells with outcome data used in the stacked IV, by R and zone; catchment clusters among them."""
import warnings; warnings.filterwarnings('ignore')
src = open('cutoff_sensitivity.py').read()
exec(src.split('# ---------- 1)')[0])
OUT = '../results/'
catch = pd.Series(near_any, index=gid)
s2 = open('iv_cohort_b.py').read(); body = 'def stacked_iv' + s2.split('def stacked_iv')[1].split('def ri(')[0]
body = body.replace("        d=d[d.gZ.isna()|(d.gZ==z)]", "        d=d[d.gZ.isna()|(d.gZ==z)]; USED.append(d[['grid_id','gZ']].assign(z=z))")
pb = pd.read_csv('../panel/87_cell_year_present_by_base.csv')
pbw = pb.pivot_table(index=['grid_id', 'year'], columns='base', values='n_present').fillna(0)
base = taxb
exec(body)
rows = []
for R in (1500, 1000):
    ti = T[(T.R == R) & (T.old_exposed == 0)].merge(geo, on='grid_id')
    ti = ti[pd.Series(Danc, index=grid_iv.grid_id.values).reindex(ti.grid_id).values > 1000]
    tgz = gz_from(real, R)
    for zone, cond in zones(ti, 11.0).items():
        USED = []
        r = stacked_iv(ti[cond].drop(columns='gZ', errors='ignore'), tgz, B=2)
        u = pd.concat(USED); ids = u.grid_id.unique()
        on = u[u.gZ.notna()].grid_id.unique()
        rows.append(dict(R=R, zone=zone, cells_in_treatment_table=int(cond.sum()), cells_with_data_used=len(ids), cells_on_paths_used=len(on),
                         never_treated_used=len(set(ids) - set(on)), stack_rows=len(u), catchments_among_used=int(catch.reindex(ids).nunique()),
                         catchments_among_path_cells=int(catch.reindex(on).nunique()), n_z=r['n_z']))
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(OUT + 'ncells.csv', index=False)
