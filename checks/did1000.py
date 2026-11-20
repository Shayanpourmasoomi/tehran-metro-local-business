"""R = 1000: DiD (firms present before opening) event-time summary, TWFE benchmark stats, and IV event-time / pre-avg RF / first-stage post-average."""
import warnings; warnings.filterwarnings('ignore')
src = open('cutoff_sensitivity.py').read()
exec(src.split('# ---------- 1)')[0])
exec('def stacked_event' + src.split('def stacked_event')[1].split('# ---------- 4)')[0].split('sd = lambda')[0])
sd = lambda dv: float(np.std(dv, ddof=1))
OUT = '../results/'
R = 1000; rows = []; ev = []
t = treat(R); t = t[~t.old].merge(geo, on='grid_id')
for zone, cond in zones(t, 11.0).items():
    Ey, _, S = stacked_event(t[cond], 'g')
    pre = [e for e in Ey if e < 0]; post = [e for e in Ey if 0 <= e <= 8]
    def ag(es): return np.mean([Ey[e][0] for e in es]) * 100, sd(np.mean([Ey[e][1] for e in es], axis=0)) * 100
    r = dict(block='DiD', zone=zone, n_treated=int(t[cond].g.notna().sum()), simple=S[0] * 100, simple_se=sd(S[1]) * 100)
    for nm, es in (('pre_avg', pre), ('post_avg', post), ('e0', [0]), ('e2', [2]), ('e4', [4]), ('e6', [6])):
        if all(e in Ey for e in es): r[nm], r[nm + '_se'] = ag(es)
    rows.append(r); print(r, flush=True)
    for e in sorted(Ey): ev.append(dict(block='DiD', zone=zone, e=int(e), att=Ey[e][0] * 100, se=sd(Ey[e][1]) * 100))
ti = T[(T.R == R) & (T.old_exposed == 0)].merge(geo, on='grid_id')
ti = ti[pd.Series(Danc, index=grid_iv.grid_id.values).reindex(ti.grid_id).values > 1000]
ti['gZ'] = gz_from(real, R).reindex(ti.grid_id).values
s2 = open('iv_cohort_b.py').read(); exec('def stacked_iv' + s2.split('def stacked_iv')[1].split('def ri(')[0])
pb = pd.read_csv('../panel/87_cell_year_present_by_base.csv'); pbw = pb.pivot_table(index=['grid_id', 'year'], columns='base', values='n_present').fillna(0)
base = taxb
for zone, cond in zones(ti, 11.0).items():
    tz = ti[cond]
    Ey, Ed, _ = stacked_event(tz, 'gZ', D_col=True, seed=7)
    pre = [e for e in Ey if e < 0]; post = [e for e in Ey if 0 <= e <= 8]
    rfp = np.mean([Ey[e][0] for e in pre]) * 100; rfp_se = sd(np.mean([Ey[e][1] for e in pre], axis=0)) * 100
    fsp = np.mean([Ed[e][0] for e in post]); fsp_se = sd(np.mean([Ed[e][1] for e in post], axis=0))
    rfpost = np.mean([Ey[e][0] for e in post]) * 100; rfpost_se = sd(np.mean([Ey[e][1] for e in post], axis=0)) * 100
    es = sorted(set(Ey) & set(Ed))
    ivs = {}
    for e in es:
        iv = Ey[e][0] / Ed[e][0] if Ed[e][0] > 0.05 else np.nan
        dv = (Ey[e][1] - iv * Ed[e][1]) / Ed[e][0] if iv == iv else None
        ev.append(dict(block='IV', zone=zone, e=int(e), att=iv * 100, se=sd(dv) * 100 if dv is not None else np.nan, rf=Ey[e][0] * 100, fs=Ed[e][0]))
    pe = [e for e in es if 0 <= e <= 8 and Ed[e][0] > 0.05]
    ivp = np.mean([Ey[e][0] / Ed[e][0] for e in pe]) * 100
    dvp = np.mean([(Ey[e][1] - (Ey[e][0] / Ed[e][0]) * Ed[e][1]) / Ed[e][0] for e in pe], axis=0)
    r = dict(block='IV_event', zone=zone, rf_pre=rfp, rf_pre_se=rfp_se, rf_post=rfpost, rf_post_se=rfpost_se, fs_postavg=fsp, fs_postavg_se=fsp_se, iv_postavg=ivp, iv_postavg_se=sd(dvp) * 100,
             n_cells=int(tz.grid_id.nunique()), n_path=int(tz.gZ.notna().sum()))
    rows.append(r); print(r, flush=True)
pd.DataFrame(rows).to_csv(OUT + 'did1000.csv', index=False); pd.DataFrame(ev).to_csv(OUT + 'did1000_events.csv', index=False); print('DONE')
