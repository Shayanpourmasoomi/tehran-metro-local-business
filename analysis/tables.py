"""Paper-ready tables (English) built from the result files: one CSV per table in tables/ and all tables in tables/tables.docx."""
import os, numpy as np, pandas as pd
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
OUT = 'tables'; os.makedirs(OUT, exist_ok=True)
f = lambda a, s: '' if pd.isna(a) else (f'{a:+.1f}' if pd.isna(s) else f'{a:+.1f} ({s:.1f})')
p3 = lambda p: '' if pd.isna(p) else ('< 0.001' if p < 0.001 else f'{p:.3f}')
TABLES = []
def add(name, title, df, note):
    df.to_csv(f'{OUT}/{name}.csv', index=False); TABLES.append((name, title, df, note)); print('table', name, df.shape)

ev = pd.read_csv('nb06_cohort_specific_event.csv').set_index(['zone', 'term'])
cs = pd.read_csv('cutoff_sensitivity.csv'); c10 = cs[cs.cut == 11].set_index(['outcome', 'method', 'zone'])
iv = pd.read_csv('iv_cohort_specific_all.csv')
rbb = pd.read_csv('robustness_def_b.csv'); rb = pd.read_csv('robustness_10km.csv')
h = pd.read_csv('hetero_center_periphery_10km.csv').set_index(['R', 'zone', 'outcome'])
ZB = [('all', 'Whole city'), ('inner', 'Centre (< 11 km)'), ('outer', 'Periphery (>= 11 km)')]
ZC = [('all', 'Whole city'), ('centre', 'Centre (< 11 km)'), ('periphery', 'Periphery (>= 11 km)')]

# T1 sample
t = pd.read_csv('table_treatment_cells.csv'); d = pd.read_csv('desc_filers_by_year.csv')
T1 = pd.DataFrame({'Radius R': [f'{r} m' for r in t.R], 'Cells dropped (old station within R)': t.old_exposed_dropped,
                   'Treated cells (grid)': t.treated, 'of which infill': t.of_which_infill, 'Largest cohorts (cells)': t.largest_cohorts})
add('T1_treatment_cells', 'Table 1. Treatment definition: cells within R of a new station (2015-2025)', T1,
    'Grid of 2,720 cells of 500 m. A cell is treated from the year the first new station (2015 or later) within R of its centroid opens; '
    'cells with a pre-2015 station within R are dropped. Tax sample: cells with at least 10 filers in 1392 (297 treated cells at R = 1,500 m). '
    'Centre/periphery: within/beyond 11 km of Imam Khomeini Sq.')
add('T1b_filers_by_year', 'Table 1b. Business tax filers in the grid by year', d.rename(columns={'year': 'Year (Iranian)', 'n_filers': 'Filers'}),
    'The jump from 1399 to 1400-1401 is an administrative registration wave; it motivates the district x year adjustment and the focus on firms present before opening.')

# T2 main result, event time
rows = []
for lab, term in (('Pre-opening average (e = -5..-1)', 'pre_avg'), ('Opening year (e = 0)', 'e=0'), ('e = 2', 'e=2'), ('e = 4', 'e=4'),
                  ('e = 6', 'e=6'), ('Post-opening average (e = 0..8)', 'post_avg')):
    rows.append([lab] + [f(ev.loc[(z, term), 'att'], ev.loc[(z, term), 'se']) for z, _ in ZB])
rows.append(['Simple ATT'] + [f(c10.loc[('def_b', 'DiD simple', z), 'att'], c10.loc[('def_b', 'DiD simple', z), 'se']) for z, _ in ZC])
rows.append(['Treated cells'] + [str(int(rbb[(rbb.test == 'baseline') & (rbb.zone == z)].n_tr.iloc[0])) for z, _ in ZC])
add('T2_main_firms_present', 'Table 2. Effect of a new metro station on firms present before opening',
    pd.DataFrame(rows, columns=[''] + [n for _, n in ZB]),
    'Outcome: log(1 + number of firms in the cell that had filed a business tax return by the year before the station opened), district x year adjusted. '
    'R = 1,500 m. Callaway-Sant\'Anna DiD with never-treated controls, estimated separately for each opening cohort (with its own incumbent set) and aggregated by '
    'number of treated cells. Effects in percent (log points x 100); multiplier-bootstrap SEs clustered by cell in parentheses (999 draws).')

# T3 IV
rows = []
m35 = iv[iv.ri == 'shift 3-5 km (main)'].set_index('zone'); m15 = iv[iv.ri == 'shift 1.5-3 km'].set_index('zone')
for lab, fn in (('Reduced form', lambda z: f(m35.loc[z, 'rf'], m35.loc[z, 'rf_se'])), ('First stage', lambda z: f'{m35.loc[z, "fs"]:.2f} ({m35.loc[z, "fs_se"]:.2f})'),
                ('IV (Wald-DiD)', lambda z: f(m35.loc[z, 'wald'], m35.loc[z, 'wald_se'])), ('DiD simple ATT (same weighting)', None),
                ('Cells on straight paths', lambda z: str(int(m35.loc[z, 'n_z']))),
                ('Randomisation inference p, lines shifted 3-5 km', lambda z: p3(m35.loc[z, 'ri_p'])),
                ('Randomisation inference p, lines shifted 1.5-3 km', lambda z: p3(m15.loc[z, 'ri_p']))):
    if fn is None: rows.append([lab] + [f(c10.loc[('def_b', 'DiD simple', z), 'att'], c10.loc[('def_b', 'DiD simple', z), 'se']) for z, _ in ZC]); continue
    rows.append([lab] + [fn(z) for z, _ in ZB])
ub = pd.read_csv('iv_unbuilt_placebo_b.csv').set_index('R')
add('T3_iv', 'Table 3. Instrumental variables: straight lines between anchor stations', pd.DataFrame(rows, columns=[''] + [n for _, n in ZB]),
    'Instrument: the cell lies within 1,500 m of the straight segment between consecutive anchors (terminals and interchanges) of Lines 3, 6 and 7, '
    'from the year that segment opened; cells within 1 km of an anchor are excluded. Wald-DiD stacked by instrument cohort. '
    f'Unbuilt-line placebo (south Line 6, Line 7 to Takhti): reduced form {f(ub.loc[1000, "rf"], ub.loc[1000, "rf_se"])} at R = 1,000 m and '
    f'{f(ub.loc[1500, "rf"], ub.loc[1500, "rf_se"])} at R = 1,500 m. 39% of cells on 1.5-3 km placebo lines received a real station (79% on real lines), '
    'so the 3-5 km shift is the clean test.')

# T4 robustness, firms present
TB = [('baseline', 'Baseline'), ('base_period_g-2', 'Base period g-2 (incumbents by g-2)'), ('first_full_year', 'Treatment from first full operating year'),
      ('half_year_rule', 'Half-year rule'), ('donut_R_to_R+1km', 'Donut: controls beyond R + 1 km'), ('overlap_trim_0.1_0.9', 'Overlap trimming [0.1, 0.9]'),
      ('doubly_robust_covariates', 'Doubly robust with baseline covariates'), ('cluster_catchment', 'SE clustered by station catchment'),
      ('cluster_line', 'SE clustered by metro line'), ('common_sample_1399_1403', 'Common sample 1399-1403, cohorts 2021-23')]
rows = []
for k, lab in TB:
    rr = rbb[rbb.test == k].set_index('zone'); rows.append([lab] + [f(rr.loc[z, 'post'], rr.loc[z, 'post_se']) if z in rr.index else '' for z, _ in ZC])
add('T4_robustness_firms_present', 'Table 4. Robustness: firms present before opening', pd.DataFrame(rows, columns=[''] + [n for _, n in ZC]),
    'Average of post-opening event-time effects (e = 0..8), percent. Clustered SEs: wild cluster bootstrap with Webb weights. Doubly robust: Sant\'Anna-Zhao '
    'with baseline night lights, distance to the centre, population, NDVI and filers in 1392; cell bootstrap (99 draws). Common sample: only late cohorts, '
    'observed for at most three post-opening years.')

# T5 leave-one-out and rings
rows = []
for z, lab in (('all', 'Whole city'), ('periphery', 'Periphery (>= 11 km)')):
    for _, r in rbb[(rbb.zone == z) & rbb.test.str.startswith('leave_')].iterrows():
        rows.append([lab, r.test.replace('leave_line_out_L', 'Drop Line ').replace('leave_cohort_out_', 'Drop cohort '), f(r.post, r.post_se), int(r.n_tr)])
add('T5_leave_one_out', 'Table 5. Leave one line / one cohort out: firms present before opening', pd.DataFrame(rows, columns=['Zone', 'Dropped', 'Effect (%)', 'Treated cells']),
    'Cells first treated by the named line or cohort are dropped; controls are kept. Cohorts with fewer than 5 treated cells are not shown.')
rows = []
labs = ['0-500', '500-1000', '1000-1500', '1500-2000']
for l in labs:
    rr = rbb[rbb.test == f'ring_{l}_ctrl>2000'].set_index('zone'); rn = rb[rb.test == f'ring_{l}_ctrl>2000'].set_index('spec')
    rows.append([f'{l} m'] + [f'{f(rr.loc[z, "post"], rr.loc[z, "post_se"])} [{int(rr.loc[z, "n_tr"])}]' for z, _ in ZC]
                + [f'{f(rn.loc[s, "att"], rn.loc[s, "se"])} [{int(rn.loc[s, "n_tr"])}]' for s in ('n_ntl_center', 'n_ntl_periphery')])
add('T6_distance_rings', 'Table 6. Effects by distance from the new station', pd.DataFrame(rows, columns=['Ring', 'Firms present: city', 'Firms present: centre',
    'Firms present: periphery', 'Night lights: centre', 'Night lights: periphery']),
    'Separate treatment for each ring around the first new station; controls are cells farther than 2 km from any new station. Firms present: average of '
    'post-opening event-time effects; night lights: simple ATT. Treated cells in brackets.')

# T7 night lights
ru = pd.read_csv('results_user_stations.csv'); ru = ru[(ru.R == 1000) & (ru.excl15 == False) & (ru.window == '1392-1403') & (ru.outcome == 'n_ntl')].iloc[0]
ri = pd.read_csv('iv_randomization_inference_10km.csv').set_index(['outcome', 'zone', 'R']); rx = pd.read_csv('iv_ri_extra.csv').set_index(['outcome', 'zone', 'R'])
rows = [['DiD, never-treated control'] + [f(c10.loc[('NTL', 'DiD', z), 'att'], c10.loc[('NTL', 'DiD', z), 'se']) for z, _ in ZC],
        ['Joint pre-trend test, p'] + [p3(c10.loc[('NTL', 'DiD', z), 'pre_p']) for z, _ in ZC],
        ['DiD, later-treated control'] + [f(ru.notyet, ru.notyet_se)] + [f(h.loc[(1000, z, 'n_ntl'), 'notyet'], h.loc[(1000, z, 'n_ntl'), 'notyet_se']) for z in ('inner', 'outer')],
        ['IV (Wald-DiD)'] + [f(c10.loc[('NTL', 'IV', z), 'att'], c10.loc[('NTL', 'IV', z), 'se']) if c10.loc[('NTL', 'IV', z), 'fs'] >= 0.35 else
                             f'weak first stage ({c10.loc[("NTL", "IV", z), "fs"]:.2f})' for z, _ in ZC],
        ['Reduced form, randomisation inference p (1.5-3 km)', p3(rx.loc[('n_ntl', 'all', 1000), 'p_two_sided']), p3(ri.loc[('n_ntl', 'center', 1000), 'p_two_sided']),
         p3(ri.loc[('n_ntl', 'periphery', 1000), 'p_two_sided'])],
        ['Treated cells'] + [str(int(c10.loc[('NTL', 'DiD', z), 'n_tr'])) for z, _ in ZC]]
add('T7_night_lights', 'Table 7. Night lights (VIIRS), R = 1,000 m', pd.DataFrame(rows, columns=[''] + [n for _, n in ZC]),
    'Outcome: log(1 + annual mean radiance), 2013-2025, unadjusted. Simple ATT in percent; SEs clustered by cell. TWFE (cell and year FE) for the whole city: '
    f'{f(rb[rb.test == "TWFE_static"].att.iloc[0], rb[rb.test == "TWFE_static"].se.iloc[0])}.')
TN = [('baseline', 'Baseline'), ('base_period_g-2', 'Base period g-2'), ('first_full_year', 'First full operating year'), ('half_year_rule', 'Half-year rule'),
      ('donut_R_to_R+1km', 'Donut'), ('overlap_trim_0.1_0.9', 'Overlap trimming'), ('doubly_robust_covariates', 'Doubly robust'),
      ('cluster_catchment', 'Cluster: catchment'), ('cluster_line', 'Cluster: line')]
rows = []
for k, lab in TN:
    rr = rb[rb.test == k].set_index('spec'); rows.append([lab] + [f(rr.loc[s, 'att'], rr.loc[s, 'se']) for s in ('NTL_all_R1000', 'NTL_center_R1000', 'NTL_periphery_R1000')])
add('T8_robustness_night_lights', 'Table 8. Robustness: night lights', pd.DataFrame(rows, columns=[''] + [n for _, n in ZC]), 'Simple ATT in percent, R = 1,000 m.')

# T10 HonestDiD (needs honestdid_results.csv from the R cell / notebook 07)
if os.path.exists('honestdid_results.csv'):
    hd = pd.read_csv('honestdid_results.csv'); hd = hd[hd.zone == 'all']
    rows = []
    for tg, lab in (('e=0', 'Opening year (e = 0)'), ('avg_0_6', 'Average of e = 0..6'), ('e=6', 'e = 6')):
        x = hd[hd.target == tg]; o = x[x.restriction == 'original'].iloc[0]
        def at(r, v):
            y = x[(x.restriction == r) & np.isclose(x.param, v)].iloc[0]; return f'[{y.lb:.1f}, {y.ub:.1f}]'
        bd = lambda r: x[(x.restriction == r) & (x.lb > 0)].param.max()
        rows.append([lab, f'[{o.lb:.1f}, {o.ub:.1f}]', at('relative_magnitudes', 0.2), f'{bd("relative_magnitudes"):.1f}', at('smoothness', 0.2), f'{bd("smoothness"):.1f}'])
    add('T9_honestdid', 'Table 9. Sensitivity to violations of parallel trends (HonestDiD), firms present before opening, whole city',
        pd.DataFrame(rows, columns=['Target', 'Original 95% CI', 'CI, relative magnitudes M-bar = 0.2', 'Breakdown M-bar', 'CI, smoothness M = 0.2', 'Breakdown M']),
        'Rambachan and Roth (2023), R package HonestDiD. Event study with a fixed base year (e = -1), pre-periods e = -5..-2. Relative magnitudes: post-opening '
        'deviations up to M-bar times the largest pre-opening deviation; smoothness: the deviation may change slope by up to M percentage points per year. '
        'Breakdown: largest value at which the 95% CI excludes zero.')


else: print('honestdid_results.csv not found: Table 9 skipped')
# Word document
doc = Document(); sec = doc.sections[0]; sec.orientation = WD_ORIENT.LANDSCAPE
sec.page_width, sec.page_height = sec.page_height, sec.page_width
for s in ('left_margin', 'right_margin', 'top_margin', 'bottom_margin'): setattr(sec, s, Cm(1.8))
st = doc.styles['Normal']; st.font.name = 'Times New Roman'; st.font.size = Pt(10)
doc.add_heading('Metro expansions and local economic activity in Tehran: tables', level=1)
for name, title, df, note in TABLES:
    p = doc.add_paragraph(); r = p.add_run(title); r.bold = True
    tb = doc.add_table(rows=1, cols=len(df.columns)); tb.style = 'Table Grid'
    for j, c in enumerate(df.columns):
        cell = tb.rows[0].cells[j]; cell.text = str(c); cell.paragraphs[0].runs[0].bold = True
    for _, row in df.iterrows():
        cells = tb.add_row().cells
        for j, v in enumerate(row): cells[j].text = '' if pd.isna(v) else str(v)
    for row in tb.rows:
        for j, cell in enumerate(row.cells):
            for pp in cell.paragraphs:
                pp.alignment = WD_ALIGN_PARAGRAPH.LEFT if j == 0 else WD_ALIGN_PARAGRAPH.CENTER
                for rn in pp.runs: rn.font.size = Pt(9)
    n = doc.add_paragraph(); rn = n.add_run('Notes: ' + note); rn.italic = True; rn.font.size = Pt(8.5)
    doc.add_paragraph()
doc.save(f'{OUT}/tables.docx'); print('saved', f'{OUT}/tables.docx')
