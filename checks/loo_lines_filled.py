"""Leave-one-line-out with line codes for all 49 new stations.
The 17 new stations without a line code in metro_clean_fixed.csv get the line recorded in
metro_new_stations_construction.csv (line_source = 'filled', taken from public information on the network).
Everything else is exactly robust_def_b.py (definition b, R = 1.5 km, district-year adjusted, stacked CS-DiD, cell bootstrap).
Run from repro/analysis with PYTHONPATH=. ; output: paper/loo_lines_filled.csv"""
src = open('robust_def_b.py').read()
exec(src.split('\nrows = []')[0])
k = pd.read_csv('../panel/metro_new_stations_construction.csv')
fill = k.set_index('station_raw_name').line
line_filled = m.line.copy()
miss = line_filled.isna() & (m.is_old == 0)
line_filled[miss] = m.station_raw_name[miss].map(fill)
assert line_filled[m.is_old == 0].notna().all(), 'some new station still has no line'
print('filled', int(miss.sum()), 'stations:', dict(zip(m.station_raw_name[miss], line_filled[miss])))
line = line_filled.values                     # treat() reads the global `line`
def cells(tt):
    tt = tt[~tt.old].merge(geo, on='grid_id')
    return {'all': tt, 'centre': tt[tt.d_cbd < CUT[R]], 'periphery': tt[tt.d_cbd >= CUT[R]]}
Z0 = cells(treat(R)); out = []
for z, tz in Z0.items():
    used = tz[tz.g.notna() & (tz.g <= taxb.yg.max())]
    print(z, 'treated cells by first line (before tax-sample filter):', used.first_line.value_counts().sort_index().to_dict(), flush=True)
    base = stack_b(tz)
    out.append(dict(zone=z, dropped='none (baseline)', post=round(base['post'], 3), post_se=round(base['post_se'], 3), n_tr=base['n_tr']))
    for L in sorted(set(tz.first_line.dropna())):
        r = stack_b(tz[tz.first_line != L])
        out.append(dict(zone=z, dropped=f'Line {int(L)}', post=round(r['post'], 3), post_se=round(r['post_se'], 3), n_tr=r['n_tr']))
        print(out[-1], flush=True)
pd.DataFrame(out).to_csv('../results/loo_lines_filled.csv', index=False)
print('saved')
