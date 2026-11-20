"""Step 0: build every derived input from the raw inputs.
Outputs (in analysis/): stations_v2.pkl, ../ext/stations_graph.pkl, cell_geo_imam.csv, cell_geo.csv,
treatment_cells_user.csv, cut.py, iv_straight_cells.csv, segments.py, treatment_cells_v2.csv, treatment_cells_v2B.csv,
table_treatment_cells.csv"""
import pandas as pd, numpy as np, geopandas as gpd, json
from shapely.geometry import LineString

# --- 1) station table (graph from tehran-metro-data + hand-coded opening years and flags)
S = pd.DataFrame(json.load(open('../ext/tehran_metro_stations_v2.json')))
S[['name','fa','lines','lat','lon','rel','match_dist','m_id']].to_pickle('../ext/stations_graph.pkl')
S[['name','fa','lines','lat','lon','open_year','is_old','infill','rel','open_year_B','in_user_file']].to_pickle('stations_v2.pkl')
print('stations:', len(S), '| opened by 2025:', int(S.open_year.notna().sum()), '| in user list:', int(S.in_user_file.sum()))

# --- 2) grid geography: distance to Imam Khomeini Sq (main centre) and Ferdowsi Sq (robustness); municipal district
g = gpd.read_file('../data/tehran_grid_with_metro_buffers_finall_1.gpkg'); c = g.geometry.centroid
for name, (lat, lon) in {'cell_geo_imam.csv': (35.685667, 51.419611), 'cell_geo.csv': (35.7015, 51.4191)}.items():
    p = gpd.GeoSeries(gpd.points_from_xy([lon], [lat]), crs=4326).to_crs(g.crs).iloc[0]
    pd.DataFrame({'grid_id': g.grid_id, 'd_cbd': c.distance(p).values / 1000, 'area': g['area']}).to_csv(name, index=False)

# --- 3) treatment of each cell from the user's station list (identical to the NTL paper)
m = pd.read_csv('../panel/metro_clean_fixed.csv')
gr = pd.read_pickle('../ext/stations_graph.pkl'); v2 = pd.read_pickle('stations_v2.pkl')[['name', 'infill']]
gr = gr.merge(v2, on='name'); gr = gr[gr.match_dist <= 400]
inf = gr.groupby('m_id').infill.max(); m['infill'] = m.index.map(inf).fillna(0).astype(int)
m.loc[m.station_raw_name.str.contains('مولوی'), 'infill'] = 1   # graph coordinate error prevented the match
M = gpd.GeoDataFrame(m, geometry=gpd.points_from_xy(m.lon, m.lat), crs=4326).to_crs(32639)
D = np.stack([c.distance(p).values for p in M.geometry], 1)
old = m.is_old.values == 1; yr = m.effect_year_greg.values.astype(float); inf = m.infill.values == 1
rows = []
for R in (500, 1000, 1500):
    w = D <= R; YY = np.where(w & ~old, yr, np.inf); gf = YY.min(1); j = YY.argmin(1); gf[np.isinf(gf)] = np.nan
    rows.append(pd.DataFrame({'grid_id': g.grid_id, 'R': R, 'old_exposed': (w & old).any(1).astype(int), 'g_first': gf,
                              'first_is_infill': np.where(np.isnan(gf), np.nan, inf[j])}))
T = pd.concat(rows); T.to_csv('treatment_cells_user.csv', index=False)
print('user-file new stations:', (m.is_old == 0).sum(), 'of which infill:', m[m.is_old == 0].infill.sum())

# table in report section 5
geo = pd.read_csv('cell_geo_imam.csv'); tab = []
for R in (500, 1000, 1500):
    t = T[T.R == R]; tr = t[(t.old_exposed == 0) & t.g_first.notna()]
    top = tr.g_first.value_counts().head(3)
    tab.append(dict(R=R, old_exposed_dropped=int(t.old_exposed.sum()), treated=len(tr), of_which_infill=int(tr.first_is_infill.sum()),
                    largest_cohorts=', '.join(f'{int(k)} ({v})' for k, v in top.items())))
tab = pd.DataFrame(tab); tab.to_csv('table_treatment_cells.csv', index=False); print(tab.to_string(index=False))

# --- 4) centre/periphery cut = 11 km from Imam Khomeini Sq
cut = {R: 11.0 for R in (500, 1000, 1500)}
open('cut.py', 'w').write('# centre/periphery cut: 11 km from Imam Khomeini Sq (the only cut used)\nCUT = %r\n' % cut)
print('CUT =', cut)

# --- 5) straight-line anchor instrument: 19 segments between consecutive anchors (terminals + interchanges)
SEG = [ # (line, anchor A, anchor B, year the segment opened)
 ('L3','Teatr-e Shahr','Shahid Beheshti',2015),('L3','Shahid Beheshti',"Qa'em",2015),('L3','Rahahan','Azadegan',2015),
 ('L6',"Be'sat",'Shohada-ye Hefdah-e Shahrivar',2019),('L6','Shohada-ye Hefdah-e Shahrivar','Meydan-e Shohada',2019),
 ('L6','Meydan-e Shohada','Imam Hossein',2019),('L6','Imam Hossein','Shohada-ye Haftom-e Tir',2023),
 ('L6','Shohada-ye Haftom-e Tir','Meydan-e Hazrat Vali Asr',2023),('L6','Meydan-e Hazrat Vali Asr','Daneshgah-e Tarbiat Modarres',2023),
 ('L6','Daneshgah-e Tarbiat Modarres','Ayatollah Kashani',2021),('L6','Ayatollah Kashani','Kouhsar',2023),
 ('L7',"Meydan-e San'at",'Daneshgah-e Tarbiat Modarres',2017),('L7','Daneshgah-e Tarbiat Modarres','Towhid',2017),
 ('L7','Towhid','Shahid Navab-e Safavi',2017),('L7','Shahid Navab-e Safavi','Mahdiyeh',2017),('L7','Mahdiyeh','Meydan-e Mohammadiyeh',2017),
 ('L7','Meydan-e Mohammadiyeh','Shohada-ye Hefdah-e Shahrivar',2017),('L7','Shohada-ye Hefdah-e Shahrivar','Basij',2017),
 ('L7',"Meydan-e San'at",'Meydan-e Ketab',2023),
]
# unbuilt (planned, no station yet) segments used as placebos, with a fake opening year
PL = [('L6', 'Shohada-ye Dowlat Abad', 'Haram-e Hazrat-e Abdol Azim', 2019), ('L7', 'Basij', 'Varzeshgah-e Takhti', 2017)]
open('segments.py', 'w').write('SEG = %r\nPL = %r\n' % (SEG, PL))
s = pd.read_pickle('stations_v2.pkl').set_index('name')
P = gpd.GeoSeries(gpd.points_from_xy(s.lon, s.lat), index=s.index, crs=4326).to_crs(32639)
segs = gpd.GeoDataFrame([dict(line=l, a=a, b=b, year=y) for l, a, b, y in SEG], geometry=[LineString([P[a], P[b]]) for _, a, b, _ in SEG], crs=32639)
anchors = sorted(set(segs.a) | set(segs.b))
Dseg = np.stack([c.distance(L).values for L in segs.geometry], 1)
Danc = np.stack([c.distance(P[a]).values for a in anchors], 1).min(1)
Z = pd.concat([pd.DataFrame({'grid_id': g.grid_id, 'R': R, 'gZ': np.where(np.isinf(gz := np.where(Dseg <= R, segs.year.values, np.inf).min(1)), np.nan, gz),
                             'dist_anchor': Danc, 'dist_line': Dseg.min(1)}) for R in (500, 1000, 1500)])
Z.to_csv('iv_straight_cells.csv', index=False)
print(segs.assign(km=(segs.length / 1000).round(1)).drop(columns='geometry').to_string(index=False))

# --- 6) alternative station set (full graph, operational Line 7 dates) for the station-set robustness check
s = pd.read_pickle('stations_v2.pkl'); s = s[s.open_year.notna()].reset_index(drop=True)
SS = gpd.GeoDataFrame(s, geometry=gpd.points_from_xy(s.lon, s.lat), crs=4326).to_crs(32639)
D2 = np.stack([c.distance(p).values for p in SS.geometry], 1); old2 = SS.is_old.values == 1; inf2 = SS.infill.values == 1
for var, col, fn in (('A', 'open_year', 'treatment_cells_v2.csv'), ('B', 'open_year_B', 'treatment_cells_v2B.csv')):
    yr2 = SS[col].values; rows = []
    for R in (500, 1000, 1500):
        w = D2 <= R; gf = np.where(w & ~old2, yr2, np.inf).min(1); j = np.where(w & ~old2, yr2, np.inf).argmin(1); gf[np.isinf(gf)] = np.nan
        rows.append(pd.DataFrame({'grid_id': g.grid_id, 'R': R, 'old_exposed': (w & old2).any(1).astype(int), 'g_first': gf,
                                  'first_is_infill': np.where(np.isnan(gf), np.nan, inf2[j])}))
    pd.concat(rows).to_csv(fn, index=False)
print('prep done')
