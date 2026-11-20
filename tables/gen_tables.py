"""Build every LaTeX table of the paper directly from the result files (no hand-copied numbers).
Stars: two-sided normal p-values from coefficient / standard error: * p<0.10, ** p<0.05, *** p<0.01.
Run from anywhere: python3 tables/gen_tables.py  -> reads results/*.csv, writes paper/latex/tab_*.tex."""
import os, math, pandas as pd
from scipy.stats import norm
HERE = os.path.dirname(os.path.abspath(__file__))
A = os.path.join(HERE, '..', 'results') + '/'
S = A
P = A
OUT = os.path.join(HERE, '..', 'paper', 'latex') + '/'
STARNOTE = '$^{*}\\,p<0.10$, $^{**}\\,p<0.05$, $^{***}\\,p<0.01$.'

def num(x, d=1):
    s = f'{x:,.{d}f}'
    return s.replace('-', '$-$') if x < 0 else s
def stars(b, se):
    if se is None or se != se or se == 0: return ''
    p = 2 * (1 - norm.cdf(abs(b / se)))
    return '***' if p < 0.01 else '**' if p < 0.05 else '*' if p < 0.10 else ''
def coef(b, se, d=1):
    st = stars(b, se)
    return num(b, d) + (f'\\sym{{{st}}}' if st else '')
def se_(se, d=1, br='()'):
    return f'{br[0]}{se:.{d}f}{br[1]}'
def pval(p):
    return '$<$0.01' if p < 0.01 else f'{p:.2f}'
def row(label, cells):
    return label + ' & ' + ' & '.join(cells) + ' \\\\'
def table(label, caption, colspec, header, body, notes):
    return (f'\\begin{{table}}[htbp]\\centering\n\\caption{{{caption}}}\\label{{{label}}}\n\\begin{{threeparttable}}\n'
            f'\\begin{{tabular}}{{{colspec}}}\n\\toprule\n{header}\n\\midrule\n{body}\n\\bottomrule\n\\end{{tabular}}\n'
            f'\\begin{{tablenotes}}\\footnotesize\n\\item \\textit{{Notes}}: {notes}\n\\end{{tablenotes}}\n\\end{{threeparttable}}\n\\end{{table}}\n')
def write(name, s):
    open(OUT + name, 'w').write(s); print('wrote', name)
H3 = ' & (1) & (2) & (3) \\\\\n & Whole city & Center & Periphery \\\\'
Z = ['all', 'inner', 'outer']; ZR = ['all', 'centre', 'periphery']

# ---------------- sources
ev = pd.read_csv(A + 'nb06_cohort_specific_event.csv').set_index(['term', 'zone'])
rb = pd.read_csv(A + 'robustness_def_b.csv'); rbi = rb.set_index(['test', 'zone'])
std = pd.read_csv(S + 'std_stats.csv')
tdid = std[std.block == 'TAX_DiD'].set_index('zone')
tiv = std[std.block == 'TAX_IV'].set_index(['zone', 'cluster'])
pre3 = pd.read_csv(P + 'tax_pretest.csv').set_index('zone').p_leads_m3_m1
pre5 = pd.read_csv(P + 'tax_pretest.csv').set_index('zone').p_leads_m5_m1
ncel = pd.read_csv(S + 'ncells.csv').set_index(['R', 'zone'])
STARPAR = 'Stars refer to the standard errors in parentheses. '
def plist(ps):
    ps = [pval(p) for p in ps]
    return ', '.join(ps[:-1]) + ' and ' + ps[-1]
alt = pd.read_csv(P + 'alt_outcomes.csv'); alt3 = pd.read_csv(P + 'alt_outcomes_p3.csv')
ivc = pd.read_csv(A + 'iv_cohort_specific_all.csv'); ivc = ivc[ivc.ri == 'shift 3-5 km (main)'].set_index('zone')
hon = pd.read_csv(A + 'honestdid_results.csv'); hon = hon[hon.target == 'avg_0_6']
ntlw = pd.read_csv(P + 'ntl_pretrend_windows.csv')
ntldr = pd.read_csv(P + 'ntl_dr_pretest.csv').set_index('spec')
r10 = pd.read_csv(A + 'robustness_10km.csv'); r10i = r10.set_index(['test', 'spec'])
het = pd.read_csv(A + 'hetero_center_periphery_10km.csv').set_index(['R', 'zone', 'outcome'])
ru = pd.read_csv(A + 'results_user_stations.csv')
ru = ru[(ru.R == 1000) & (ru.excl15 == False) & (ru.window == '1392-1403') & (ru.outcome == 'n_ntl')].iloc[0]
d1k = pd.read_csv(S + 'did1000.csv'); d1k = d1k[d1k.block == 'DiD'].set_index('zone')
i1k = pd.read_csv(S + 'iv1000.csv').set_index(['zone', 'cluster'])
ri1k = pd.read_csv(A + 'iv1000_ri_summary.csv'); ri1k = ri1k[ri1k.ri == 'shift 3-5 km (main)'].set_index('zone')

# ---------------- Table II: main
def evc(term, z): return ev.loc[(term, z), 'att'], ev.loc[(term, z), 'se']
body = []
b = [evc('post_avg', z) for z in Z]
body.append(row('Average effect, years 0--8', [coef(*x) for x in b]))
body.append(row('', [se_(x[1]) for x in b]))
body.append(row('', [se_(rbi.loc[('cluster_catchment', z), 'post_se'], br='[]') for z in ZR]) + '[3pt]')
for lab, t in (('Effect in the opening year', 'e=0'), ('Effect after six years', 'e=6')):
    b = [evc(t, z) for z in Z]
    body.append(row(lab, [coef(*x) for x in b])); body.append(row('', [se_(x[1]) for x in b]) + '[3pt]')
b = [(rbi.loc[('baseline', z), 'simple'], rbi.loc[('baseline', z), 'simple_se']) for z in ZR]
body.append(row('Simple ATT', [coef(*x) for x in b])); body.append(row('', [se_(x[1]) for x in b]))
body.append('\\midrule')
body.append(row('Pre-trend test, $p$-value', [pval(pre3[z]) for z in ('all', 'centre', 'periphery')]))
body.append(row('Mean incumbents per treated cell', [f'{tdid.loc[z, "mean_firms_treated_g1"]:.0f}' for z in ('all', 'centre', 'periphery')]))
body.append(row('Treated cells', [f'{int(rbi.loc[("baseline", z), "n_tr"])}' for z in ZR]))
body.append(row('Cells', [f'{int(tdid.loc[z, "n_cells"])}' for z in ('all', 'centre', 'periphery')]))
body.append(row('Observations', [f'{int(tdid.loc[z, "n_obs"]):,}' for z in ('all', 'centre', 'periphery')]))
write('tab_main.tex', table('tab:main', 'Effect of a New Station on Incumbent Businesses', 'lccc', H3, '\n'.join(body),
    'The dependent variable is $100\\times\\log(1+N^g_{ct})$, where $N^g_{ct}$ is the number of businesses in cell $c$ that filed their first return by $g-1$ and file in year $t$, minus the mean of never-treated cells in the same district and year. Treatment is the first new station (opened in 2015 or later) within 1.5 km of the cell center; cells with an older station within 1.5 km are dropped. The sample is cells with at least ten filers in 1392, observed in 1392--1403 (2013--2024). Estimates use the estimator of \\citet{callaway2021} with never-treated controls, by cohort, aggregated with weights equal to the number of treated cells. The center is the area within 11 km of Imam Khomeini Square; treated cells and cells in columns (2) and (3) do not add up to column (1) because the district adjustment is applied within each sample. Event-time coefficients for all years are in Appendix Table~\\ref{tab:event}. The pre-trend test is a joint Wald test on the three years before opening; when the fourth and fifth years before opening are added, the $p$-values are ' + plist([pre5[z] for z in ('all', 'centre', 'periphery')]) + '. Observations are cell-year-cohort. Standard errors clustered by cell (multiplier bootstrap, 999 draws) in parentheses; standard errors clustered by station catchment (wild bootstrap) in brackets. ' + STARPAR + STARNOTE))

# ---------------- Table III: incumbents vs all filers vs entrants
a = alt.set_index('outcome'); a3 = alt3.set_index('outcome').p_near
cols = [evc('post_avg', 'all'), (a.loc['All filers', 'post_avg'], a.loc['All filers', 'post_se']),
        (a.loc['Entrants (first return in year t)', 'post_avg'], a.loc['Entrants (first return in year t)', 'post_se'])]
body = [row('Average effect, years 0--8', [coef(*x) for x in cols]), row('', [se_(x[1]) for x in cols]), '\\midrule',
        row('Pre-trend test, $p$-value', [pval(pre3['all']), pval(a3['n_filers']), pval(a3['n_entry'])])]
write('tab_alt.tex', table('tab:alt', 'Incumbents, Total Filers and Entrants', 'lccc',
    ' & (1) & (2) & (3) \\\\\n & Incumbents & All filers & Entrants \\\\', '\n'.join(body),
    'Whole city, $R=1.5$ km, 858 cells (297 treated). The dependent variables are $100\\times\\log(1+\\text{count})$ with the district-by-year adjustment; estimator and inference as in Table~\\ref{tab:main}. Entrants are businesses that file their first return in year $t$, measured from 1393. For all filers and entrants the estimator is applied to the cell panel, without cohort-specific groups. Standard errors clustered by cell in parentheses. ' + STARNOTE))

# ---------------- Table IV: IV
zi = ['all', 'centre', 'periphery']
cell = [tiv.loc[(z, 'cell')] for z in zi]; cat = [tiv.loc[(z, 'catchment')] for z in zi]
body = [row('IV estimate', [coef(c.wald, c.wald_se) for c in cell]), row('', [se_(c.wald_se) for c in cell]),
        row('', [se_(c.wald_se, br='[]') for c in cat]) + '[3pt]',
        row('Reduced form', [coef(c.rf, c.rf_se) for c in cell]), row('', [se_(c.rf_se) for c in cell]) + '[3pt]',
        row('First stage', [coef(c.fs, c.fs_se, 2) for c in cell]), row('', [se_(c.fs_se, 2) for c in cell]),
        '\\midrule',
        row('First-stage $F$-statistic', [f'{c.F:.0f}' for c in cell]),
        row('Placebo lines, $p$-value', [f'{ivc.loc[z, "ri_p"]:.3f}' for z in ('all', 'inner', 'outer')]),
        row('Cells on straight paths', [f'{int(c.n_z)}' for c in cell]),
        row('Cells', [f'{int(ncel.loc[(1500, z), "cells_with_data_used"])}' for z in zi]),
        row('Observations', [f'{int(c.n_obs):,}' for c in cell])]
assert all(int(ncel.loc[(1500, z), 'stack_rows']) == int(c.n_obs) for z, c in zip(zi, cell))
write('tab_iv.tex', table('tab:iv', 'Straight-Line Instrument', 'lccc', H3, '\n'.join(body),
    'The dependent variable and sample are as in Table~\\ref{tab:main}, with incumbents defined by the year before each segment opened. The instrument is an indicator for a cell within 1.5 km of a straight segment between the terminals and interchanges of Lines 3, 6 and 7, switched on in the year the segment opened; cells on a straight path are compared with the cells that are not on any path, and cells within 1 km of an anchor station are dropped. Observations are stacked cell-year-cohort. The first-stage $F$-statistics with catchment clustering are ' + ', '.join(f'{c.F:.0f}' for c in cat) + '. The placebo $p$-value is the share of 200 draws, with all segments shifted sideways by 3 to 5 km, whose reduced form is at least as large as the actual one. Standard errors clustered by cell in parentheses and by station catchment (wild bootstrap) in brackets. ' + STARPAR + STARNOTE))

# ---------------- Table V: robustness
specs = [('A. Timing and definition', None), ('Incumbents and base year at $g-2$', 'base_period_g-2'), ('Treatment from the first full year', 'first_full_year'),
         ('Half-year rule for opening dates', 'half_year_rule'),
         ('B. Comparison group', None), ('Controls beyond $R+1$ km (donut)', 'donut_R_to_R+1km'), ('Propensity trimming [0.1, 0.9]', 'overlap_trim_0.1_0.9'),
         ('Doubly robust, baseline covariates', 'doubly_robust_covariates'),
         ('C. Inference and estimator', None), ('Clustered by station catchment', 'cluster_catchment'), ('Stacked two-way fixed effects', 'twfe')]
body = []
b = [(rbi.loc[('baseline', z), 'post'], rbi.loc[('baseline', z), 'post_se']) for z in ZR]
body += [row('Baseline', [coef(*x) for x in b]), row('', [se_(x[1]) for x in b]) + '[3pt]']
for lab, k in specs:
    if k is None: body.append(f'\\multicolumn{{4}}{{l}}{{\\textit{{{lab}}}}} \\\\'); continue
    if k == 'twfe': b = [(tdid.loc[z, 'twfe_b'], tdid.loc[z, 'twfe_se']) for z in ('all', 'centre', 'periphery')]
    else: b = [(rbi.loc[(k, z), 'post'], rbi.loc[(k, z), 'post_se']) for z in ZR]
    body += [row(lab, [coef(*x) for x in b]), row('', [se_(x[1]) for x in b])]
write('tab_robust.tex', table('tab:robust', 'Robustness', 'lccc', H3, '\n'.join(body),
    'Each row changes one element of the specification in Table~\\ref{tab:main}; entries are the average effect over years 0--8, except for the two-way fixed effects row, which is a static regression with cell-by-cohort and year-by-cohort fixed effects ($R^2$ = ' + ', '.join(f'{tdid.loc[z, "twfe_r2_overall"]:.2f}' for z in ('all', 'centre', 'periphery')) + '). The first-full-year rule moves the treatment to the following year for stations that did not open in the first month of the year and for stations whose opening month is unknown; the half-year rule moves it only for stations known to have opened in the second half of the year. In the donut specification only districts with enough distant controls remain (' + ', '.join(str(int(rbi.loc[("donut_R_to_R+1km", z), "n_tr"])) for z in ZR) + ' treated cells). The doubly robust estimator is \\citet{santanna2020} with baseline night lights, distance to the center, population, NDVI and filers in 1392 (99-draw cell bootstrap). Catchment clustering groups cells with the same nearest station (' + ', '.join(rbi.loc[("cluster_catchment", z), "note"].split(" ")[0] for z in ZR) + ' clusters) and uses a wild bootstrap with Webb weights. In the periphery all trimmed cells are outside the tax sample. Standard errors clustered by cell unless stated, in parentheses. ' + STARNOTE))

# ---------------- Table VI: HonestDiD (compact)
def ci(restr, m):
    r = hon[(hon.restriction == restr) & (abs(hon.param - m) < 1e-9)].iloc[0]
    return f'[{num(r.lb)}, {num(r.ub)}]'
ms = [0, 0.1, 0.2, 0.3]
body = [row('Relative magnitudes, $\\bar M$', [ci('relative_magnitudes', m) for m in ms]),
        row('Smoothness, $M$', [ci('smoothness', m) for m in ms])]
orig = hon[hon.restriction == 'original'].iloc[0]
write('tab_honest.tex', table('tab:honest', 'Sensitivity to Violations of Parallel Trends', 'lcccc',
    ' & \\multicolumn{4}{c}{Size of the allowed violation ($\\bar M$ or $M$)} \\\\\n\\cmidrule(lr){2-5}\n & 0 & 0.1 & 0.2 & 0.3 \\\\', '\n'.join(body),
    f'Robust 95 percent confidence intervals for the whole-city average effect over years 0--6 \\citep{{rambachan2023}}, from an event study with a fixed base year ($e=-1$) and pre-opening coefficients $e=-5,\\dots,-2$. The original interval is [{num(orig.lb)}, {num(orig.ub)}]. Under relative magnitudes, the post-opening violation can be up to $\\bar M$ times the largest change between two consecutive pre-opening years; under smoothness, the slope of the violation can change by up to $M$ log points per year. The interval excludes zero up to 0.2 under both restrictions.'))

# ---------------- Table VII: night lights
w1 = ntlw[(ntlw.R == 1000) & (ntlw['sample'] == 'full grid')].set_index('zone')
zn = ['all', 'centre', 'periphery']
base = [(w1.loc[z, 'att'], w1.loc[z, 'se']) for z in zn]
drs = [ntldr.loc[s] for s in ('NTL_all_R1000', 'NTL_center_R1000', 'NTL_periphery_R1000')]
ny = [(ru.notyet, ru.notyet_se), (het.loc[(1000, 'inner', 'n_ntl'), 'notyet'], het.loc[(1000, 'inner', 'n_ntl'), 'notyet_se']),
      (het.loc[(1000, 'outer', 'n_ntl'), 'notyet'], het.loc[(1000, 'outer', 'n_ntl'), 'notyet_se'])]
body = ['\\multicolumn{4}{l}{\\textit{A. Baseline}} \\\\',
        row('Effect', [coef(*x) for x in base]), row('', [se_(x[1]) for x in base]),
        row('Pre-trend test, $p$-value', [pval(w1.loc[z, 'p_near']) for z in zn]) + '[3pt]',
        '\\multicolumn{4}{l}{\\textit{B. With baseline covariates}} \\\\',
        row('Effect', [coef(r.simple, r.simple_se) for r in drs]), row('', [se_(r.simple_se) for r in drs]),
        row('Pre-trend test, $p$-value', [pval(r.p_near) for r in drs]) + '[3pt]',
        '\\multicolumn{4}{l}{\\textit{C. Later-treated cells as controls}} \\\\',
        row('Effect', [coef(*x) for x in ny]), row('', [se_(x[1]) for x in ny]),
        '\\midrule',
        row('Treated cells', [f'{int(w1.loc[z, "treated"])}' for z in zn]),
        row('Cells', [f'{int(w1.loc[z, "cells"]):,}' for z in zn])]
write('tab_ntl.tex', table('tab:ntl', 'Night Lights Around New Stations', 'lccc', H3, '\n'.join(body),
    'The dependent variable is $100\\times\\log(1+\\text{radiance})$, the annual mean of the VIIRS monthly cloud-free composites for 2013--2025, winsorized at the 1st and 99th percentiles. Treatment is a new station within 1 km; all grid cells without an older station within 1 km are used. Entries are simple ATTs from \\citet{callaway2021} with never-treated controls (Panels A and B) or with not-yet-treated controls (Panel C). Panel B uses the doubly robust estimator of \\citet{santanna2020} with baseline radiance, distance to the center, population and NDVI (199-draw cell bootstrap). The pre-trend test is a joint Wald test on the three years before opening, as for the tax outcome; when the fourth and fifth years before opening are added, the $p$-values are ' + plist([w1.loc[z, 'p_all5'] for z in zn]) + ' in Panel A and ' + plist([r.p_all5 for r in drs]) + ' in Panel B. Standard errors clustered by cell in parentheses. ' + STARNOTE))

# ================= APPENDIX
# A.II event-time coefficients
body = []
for e in range(-5, 9):
    if e == -1 and False: pass
    b = [evc(f'e={e}', z) for z in Z]
    body += [row(f'$e={e}$'.replace('-', '{-}'), [coef(*x) for x in b]), row('', [se_(x[1]) for x in b])]
write('tab_event.tex', table('tab:event', 'Event-Time Coefficients for Incumbent Businesses', 'lccc', H3, '\n'.join(body),
    'Coefficients $ATT(e)$ from the specification in Table~\\ref{tab:main}; $e$ is the year relative to the opening. Before the opening, consecutive years are compared; after the opening, the base year is $g-1$. Standard errors clustered by cell in parentheses. ' + STARNOTE))

# A.III leave-one-out
lf = pd.read_csv(P + 'loo_lines_filled.csv')          # line rows with codes for all 49 new stations (loo_lines_filled.py)
def loo(z):
    out = []
    nbase = int(lf[(lf.zone == z) & (lf.dropped == 'none (baseline)')].n_tr.iloc[0])
    for _, r in lf[(lf.zone == z) & lf.dropped.str.startswith('Line')].iterrows():
        if int(r.n_tr) == nbase: continue                  # line has no treated cell in this zone
        if z == 'periphery' and r.dropped == 'Line 3':     # only the 2023 cohort is left (two years observed)
            out.append((r.dropped, '--', str(int(r.n_tr)))); continue
        st = stars(r.post, r.post_se); out.append((r.dropped, num(r.post) + (f'$^{{{st}}}$' if st else '') + f' ({r.post_se:.1f})', str(int(r.n_tr))))
    for _, r in rb[(rb.zone == z) & rb.test.str.startswith('leave_cohort')].iterrows():
        lab = r.test.replace('leave_cohort_out_', 'Cohort ')
        st = stars(r.post, r.post_se); out.append((lab, num(r.post) + (f'$^{{{st}}}$' if st else '') + f' ({r.post_se:.1f})', str(int(r.n_tr))))
    return out
L1, L2 = loo('all'), loo('periphery')
n = max(len(L1), len(L2)); body = []
for i in range(n):
    a_ = L1[i] if i < len(L1) else ('', '', ''); b_ = L2[i] if i < len(L2) else ('', '', '')
    body.append(' & '.join(a_ + b_) + ' \\\\')
write('tab_loo.tex', table('tab:loo', 'Dropping One Line or One Cohort at a Time', 'lcc@{\\hspace{2em}}lcc',
    '\\multicolumn{3}{c}{Whole city} & \\multicolumn{3}{c}{Periphery} \\\\\n\\cmidrule(r){1-3}\\cmidrule(l){4-6}\nDropped & Effect & Treated cells & Dropped & Effect & Treated cells \\\\', '\n'.join(body),
    'Average effect over years 0--8 with the specification of Table~\\ref{tab:main}, standard errors clustered by cell in parentheses. The treated cells of the given line or cohort are dropped and all controls are kept. Lines without treated cells in a zone are not listed, and cohorts with fewer than five treated cells in a zone are not dropped separately. Line 3 includes all stations opened in 2015 and six of the ten opened in 2016; without it, the whole-city estimate eight years after opening rests on four treated cells, and in the periphery 64 of the 65 remaining treated cells belong to the 2023 cohort, observed for two years, so it is not reported. The last column of each panel is the number of treated cells that remain. ' + STARNOTE))

# A.IV rings
rings = ['0-500', '500-1000', '1000-1500', '1500-2000']; body = []
xc = pd.read_csv(P + 'extra_checks.csv').set_index(['check', 'zone'])      # 3-year pre-tests, incumbents (extra_checks.py)
nr = pd.read_csv(P + 'ntl_ring_p3.csv').set_index(['ring', 'zone'])         # 3-year pre-tests, night lights (ntl_ring_p3.py)
for g in rings:
    k = f'ring_{g}_ctrl>2000'
    vals = [(rbi.loc[(k, z), 'post'], rbi.loc[(k, z), 'post_se']) for z in ZR] + \
           [(r10i.loc[(k, s), 'att'], r10i.loc[(k, s), 'se']) for s in ('n_ntl_center', 'n_ntl_periphery')]
    for z in ZR: assert abs(xc.loc[('ring_' + g, z), 'post'] - rbi.loc[(k, z), 'post']) < 0.01
    for s, z in (('n_ntl_center', 'center'), ('n_ntl_periphery', 'periphery')): assert abs(nr.loc[(g, z), 'att'] - r10i.loc[(k, s), 'att']) < 0.01
    ps = [xc.loc[('ring_' + g, z), 'p3'] for z in ZR] + [nr.loc[(g, z), 'p3'] for z in ('center', 'periphery')]
    lab = g.replace('-', '--').replace('1000', '1,000').replace('1500', '1,500').replace('2000', '2,000') + ' m'
    body += [row(lab, [coef(*x) for x in vals]), row('', [se_(x[1]) for x in vals]),
             row('\\quad pre-trend test, $p$-value', [pval(p) for p in ps]) + ('[3pt]' if g != rings[-1] else '')]
nin = [int(rbi.loc[('ring_0-500_ctrl>2000', z), 'n_tr']) for z in ZR]
write('tab_rings.tex', table('tab:rings', 'Effect by Distance from the New Station', 'lccccc',
    ' & \\multicolumn{3}{c}{Incumbent businesses} & \\multicolumn{2}{c}{Night lights} \\\\\n\\cmidrule(lr){2-4}\\cmidrule(lr){5-6}\n & (1) & (2) & (3) & (4) & (5) \\\\\nRing & Whole city & Center & Periphery & Center & Periphery \\\\', '\n'.join(body),
    f'Each cell is assigned to a ring according to its distance from the first new station within 2 km; controls are cells with no new station within 2 km and no old station within 1.5 km. For incumbents the entry is the average effect over years 0--8 as in Table~\\ref{{tab:main}}; for night lights it is the simple ATT as in Panel A of Table~\\ref{{tab:ntl}}. The innermost ring has only {nin[0]}, {nin[1]} and {nin[2]} treated cells in columns (1) to (3), so its standard errors are not reliable. The pre-trend test is the joint test on the three years before opening used in the other tables. Standard errors clustered by cell in parentheses. ' + STARNOTE))

# A.V radius 1 km
body = ['\\multicolumn{4}{l}{\\textit{A. Difference-in-differences}} \\\\']
for lab, b_, s_ in (('Average effect, years 0--8', 'post_avg', 'post_avg_se'), ('Simple ATT', 'simple', 'simple_se')):
    v = [(d1k.loc[z, b_], d1k.loc[z, s_]) for z in ('all', 'centre', 'periphery')]
    body += [row(lab, [coef(*x) for x in v]), row('', [se_(x[1]) for x in v])]
ivpart = ['\\ifiv', '\\multicolumn{4}{l}{\\textit{B. Straight-line instrument}} \\\\']
v = [i1k.loc[(z, 'cell')] for z in ('all', 'centre', 'periphery')]; vc = [i1k.loc[(z, 'catchment')] for z in ('all', 'centre', 'periphery')]
ivpart += [row('IV estimate', [coef(r.wald, r.wald_se) for r in v]), row('', [se_(r.wald_se) for r in v]), row('', [se_(r.wald_se, br='[]') for r in vc]),
           row('First stage', [coef(r.fs, r.fs_se, 2) for r in v]), row('', [se_(r.fs_se, 2) for r in v]),
           row('Placebo lines, $p$-value', [f'{ri1k.loc[z, "ri_p"]:.3f}' for z in ('all', 'inner', 'outer')]), '\\fi']
write('tab_r1000.tex', table('tab:r1000', 'Results with a 1 km Radius', 'lccc', H3, '\n'.join(body + ivpart),
    'The specification is as in Table~\\ref{tab:main}\\ifiv\\ and Table~\\ref{tab:iv}\\fi, but with $R=1$ km for the treatment, for dropping cells near old stations\\ifiv\\ and for the instrument corridor\\fi. With the smaller radius, part of the area that gains from a station is coded as untreated. In the difference-in-differences, cells 1 to 1.5 km from a new station become controls, and since in the whole city these cells also gain (Appendix Table~\\ref{tab:rings}), the estimate is pushed toward zero.\\ifiv\\ In the IV, the same cells near a straight path raise the reduced form, while the first stage falls from 0.73 to 0.44, so the estimate is pushed up.\\fi\\ This is one reason we use 1.5 km in the main estimates. Standard errors clustered by cell in parentheses\\ifiv\\ and by catchment in brackets; stars refer to the standard errors in parentheses\\fi. ' + STARNOTE))

# A.VI night-light robustness
nspec = ['NTL_all_R1000', 'NTL_center_R1000', 'NTL_periphery_R1000']
rows_ = [('Baseline', 'baseline'), ('Base year $g-2$', 'base_period_g-2'), ('First full year of operation', 'first_full_year'), ('Half-year rule', 'half_year_rule'),
         ('Controls beyond $R+1$ km (donut)', 'donut_R_to_R+1km'), ('Propensity trimming', 'overlap_trim_0.1_0.9'), ('Clustered by station catchment', 'cluster_catchment')]
body = []
for lab, k in rows_:
    v = [(r10i.loc[(k, s), 'att'], r10i.loc[(k, s), 'se']) for s in nspec]
    body += [row(lab, [coef(*x) for x in v]), row('', [se_(x[1]) for x in v])]
w2 = ntlw[(ntlw.R == 1500) & (ntlw['sample'] == 'tax sample')].set_index('zone')
v = [(w2.loc[z, 'att'], w2.loc[z, 'se']) for z in zn]
body += [row('Tax-sample cells, $R=1.5$ km', [coef(*x) for x in v]), row('', [se_(x[1]) for x in v]),
         row('\\quad pre-trend test, $p$-value', [pval(w2.loc[z, 'p_near']) for z in zn])]
write('tab_ntlrob.tex', table('tab:ntlrob', 'Night Lights: Robustness', 'lccc', H3, '\n'.join(body),
    'Simple ATT, $R=1$ km and full grid unless stated. Each row changes one element of Panel A of Table~\\ref{tab:ntl}, as defined in Table~\\ref{tab:robust}. The last row uses the cells and the radius of the tax sample, without cohort stacking or district adjustment; its pre-trend test is on the three years before opening, as in Table~\\ref{tab:ntl}. Standard errors clustered by cell in parentheses (by catchment in the catchment row). ' + STARNOTE))
