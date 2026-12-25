"""All tables, written as LaTeX from the files in results/.  No number is typed by hand."""
import numpy as np
import pandas as pd
from scipy.stats import norm

import settings as s

OUT = s.TABLES
STARS = r'$^{*}\,p<0.10$, $^{**}\,p<0.05$, $^{***}\,p<0.01$.'


def read(name):
    return pd.read_csv(s.RESULTS / f'{name}.csv')


def one(table, **where):
    q = table
    for k, v in where.items():
        q = q[q[k].isna()] if v is None else q[q[k] == v]
    assert len(q) == 1, (where, len(q))
    return q.iloc[0]


def num(x, d=2):
    if pd.isna(x):
        return ''
    text = f'{abs(x):,.{d}f}'
    return f'$-${text}' if x < 0 and float(text.replace(',', '')) != 0 else text


def star(b, se):
    p = 2 * norm.sf(abs(b / se))
    return r'\sym{***}' if p < .01 else r'\sym{**}' if p < .05 else r'\sym{*}' if p < .10 else ''


def est(b, se, d=2):
    return num(b, d) + star(b, se)


def err(se, d=2):
    return f'({num(se, d)})'


def pval(p):
    return '' if pd.isna(p) else '$<$0.001' if p < .0005 else f'{p:.3f}'


PAIR = r'r@{\hspace{1.5em}}r'            # an estimate with its stars, and its standard error


def line(*cells):
    return ' & '.join(cells) + r' \\'


def write(name, caption, columns, head, body, notes, size='small', gap=None):
    text = [r'\begin{table}[tbp]\centering', rf'\caption{{{caption}}}\label{{tab:{name}}}', rf'\{size}' + (rf'\setlength{{\tabcolsep}}{{{gap}}}' if gap else ''),
            rf'\begin{{tabular}}{{{columns}}}', r'\toprule', *head, r'\midrule', *body, r'\bottomrule', r'\end{tabular}', r'\par\vspace{4pt}',
            rf'\begin{{minipage}}{{\linewidth}}\footnotesize\setstretch{{1}}\textit{{Notes}}: {notes}\end{{minipage}}', r'\end{table}']
    (OUT / f'{name}.tex').write_text('\n'.join(text) + '\n', encoding='utf-8')


ERRORS = 'Standard errors in parentheses come from a cluster bootstrap with 4,999 draws and are the larger of those clustered by station catchment and by cell.'
OUTCOME = (r'The dependent variable is $100\times\log(1+N)$, where $N$ is the number of businesses in the cell that had filed a return by the tax year before the opening and still file')


# ---------------------------------------------------------------- tables of the text
def balance():
    t = read('balance')
    t = t[t.radius == s.R_MAIN]
    names = {'Individual businesses on file, 1392': ('Individual businesses on file, 1392', 0),
             'Log individual businesses, 1392': ('Log individual businesses, 1392', 2),
             'Companies on file, 1396': ('Registered companies on file, 1396', 1),
             'Night light, 2013 to 2014': ('Night light, 2013 and 2014', 1),
             'Population of the cell, 2015': ('Population of the cell, 2015', 0),
             'Built up share of the cell, 2015': ('Built up share of the cell, 2015', 2),
             'Vegetation index, 2013 to 2014': ('Vegetation index, 2013 and 2014', 2),
             'Distance to Imam Khomeini Square (km)': ('Distance to Imam Khomeini Square (km)', 1),
             'Distance to the nearest station before 2015 (km)': ('Distance to a station open before 2015 (km)', 1)}
    body = []
    for key, (name, d) in names.items():
        q = one(t, variable=key)
        d2 = max(d, 1) if d != 2 else 2
        body.append(line(name, num(q.served, d), num(q.never, d), num(q.standardised), est(q.within, q.within_se, d2), err(q.within_se, d2)))
    q = t.iloc[0]
    body += [r'\midrule', line('Cells', num(q.n_served, 0), num(q.n_never, 0), '', '', '')]
    write('tab1_balance', 'Places With and Without a New Station', 'lccccc',
          [line('', '(1)', '(2)', '(3)', '(4)', '(5)'), line('', 'Served', 'Never', 'Difference', 'Within', 'Standard'),
           line('', '', 'served', '(s.d.)', 'districts', 'error')], body,
          'The sample is the 500 meter cells with at least ten individual filers in 1392 (March 2013 to March 2014) and no station opened before 2015 within 1 km. '
          'Served cells had a first new station within 1 km between 2015 and 2024; never served cells have no station within 1.5 km. Column (3) is the difference in means divided by the '
          'square root of the average of the two variances. Column (4) is the coefficient on served cells in a regression with district effects, with standard errors clustered by station catchment in column (5). '
          'Night light is the yearly NOAA composite in nW/cm$^2$/sr, population is LandScan 2015, the built up share is from the Global Human Settlement Layer and the vegetation index from MODIS. ' + STARS)


def main():
    m, r = read('main'), read('robustness')
    share = read('raw_share_still_filing')
    c = [one(m, radius=1000, outcome='still filing', years='0 to 5'), one(r, radius=1000, block='controls'),
         one(m, radius=1000, outcome='still filing', years='0 to 8'), one(m, radius=1500, outcome='still filing', years='0 to 5'),
         one(m, radius=1000, outcome='not closed for good'), one(m, radius=1000, outcome='all filers')]
    body = [line('New station', *[est(q.estimate, q.se) for q in c]), line('', *[err(q.se) for q in c]), r'\midrule',
            line('Station within (km)', '1', '1', '1', '1.5', '1', '1'), line('Years after opening', '0 to 5', '0 to 5', '0 to 8', '0 to 5', '0 to 5', '0 to 5'),
            line('District by year averages', *['Yes'] * 6), line('Starting conditions', 'No', 'Yes', 'No', 'No', 'No', 'No'),
            line('Test before opening, $p$', *[pval(q.pre_p) for q in c]), line('Served cells', *[num(q.treated, 0) for q in c]), line('Cells', *[num(q.cells, 0) for q in c])]
    write('tab2_main', 'New Stations and Established Businesses', 'lcccccc',
          [line('', r'\multicolumn{4}{c}{Still filing}', r'\shortstack{Not closed\\for good}', r'\shortstack{All\\filers}'), r'\cmidrule(lr){2-5}',
           line('', *[f'({k})' for k in range(1, 7)])], body,
          OUTCOME + ', in columns (1) to (4); businesses that filed in the year before the opening and are not closed for good in the tax registry, in column (5); and all individual filers of the cell, in column (6). '
          'Each coefficient is the average over the years shown of the effects by year since opening, from the estimator of \\citet{callaway2021} applied by opening year, net of the mean of the never served cells of the same district and year. '
          'Units are log points times 100, close to percent. Cells near a station opened before 2015 are left out. Column (2) adds night light in 2013 and 2014, distance to the center, population, vegetation and the number of filers in 1392 '
          'with the doubly robust estimator of \\citet{santanna2020}. The test before opening is a joint test of the three yearly coefficients before the opening. ' + ERRORS.replace('4,999 draws', '4,999 draws (299 in column (2))') + ' ' + STARS)


def instrument():
    t, m, d = read('instrument'), read('main'), read('instrument_distance')
    body = []
    for radius, title in ((1000, 'Panel A. Station within 1 km'), (1500, 'Panel B. Station within 1.5 km')):
        q = one(t, radius=radius, outcome='still filing', years='all after', lines=None, comparison=None, drawn=None)
        c = one(m, radius=radius, outcome='still filing', years='0 to 5')
        body += [rf'\multicolumn{{5}}{{l}}{{\textit{{{title}}}}} \\',
                 line(r'\quad Effect', est(c.estimate, c.se), est(q.reduced, q.reduced_se), est(q.first_stage, q.first_stage_se), est(q.estimate, q.se)),
                 line('', err(c.se), err(q.reduced_se), err(q.first_stage_se), err(q.se)),
                 line(r'\quad First stage $F$', '', '', num(q.F, 0), ''), line(r'\quad Shifted lines, $p$', '', pval(q.shifted_p), '', ''),
                 line(r'\quad Cells near a station or line', num(c.treated, 0), num(q.on_line, 0), num(q.on_line, 0), num(q.on_line, 0)),
                 line(r'\quad Cells', num(c.cells, 0), num(q.cells, 0), num(q.cells, 0), num(q.cells, 0)) + '[4pt]']
    q = one(d, outcome='still filing', weight='cell')
    body += [r'\multicolumn{5}{l}{\textit{Panel C. Distance to the nearest station halved}} \\',
             line(r'\quad Effect', est(q.plain, q.plain_se), est(q.reduced, q.reduced_se), num(q.first_stage) + r'\sym{***}', est(q.estimate, q.se)),
             line('', err(q.plain_se), err(q.reduced_se), err(q.first_stage / np.sqrt(q.F)), err(q.se)),
             line(r'\quad First stage $F$', '', '', num(q.F, 0), ''), line(r'\quad Shifted lines, $p$', '', pval(q.shifted_p), '', ''),
             line(r'\quad Cells', *[num(q.cells, 0)] * 4)]
    write('tab3_instrument', 'Straight Lines as an Instrument for the Route', 'lcccc',
          [line('', '(1)', '(2)', '(3)', '(4)'), line('', 'Comparison', 'Reduced form', 'First stage', 'Instrument')], body,
          'In panels A and B the outcome is as in Table~\\ref{tab:tab2_main}, column (1), which column (1) repeats. The instrument is one for cells within the stated distance of a straight line between two neighboring terminals or '
          'interchange stations of Lines 3, 6 and 7, from the year in which the line opened along that stretch (Appendix Table~\\ref{tab:tabA2_lines}). Columns (2) and (3) compare cells on a line with cells of the same district on no line, averaged over all years after that date; column (4) is their ratio. '
          'Cells within 1 km of a terminal or interchange station and cells near a station opened before 2015 are left out. The cells on no line may have a station or not, which is why there are more cells than in column (1), and panel B has fewer because more places lie within its wider distance of a station from before 2015. In panel C the outcome is the share of the businesses of 1392 that still file in each year from 1393 to 1403, '
          'the regressor is the change since 1392 in the log distance to the nearest open station, the instrument is the same change for the nearest open straight line, and district by year averages are removed; cells within 1 km of a terminal or interchange station are again left out, and the effect is in percent of the average share. '
          'The shifted lines $p$ value is the share of 500 sets of lines, all moved sideways by 3 to 5 km, whose reduced form is at least as far from the average as the true one. ' + ERRORS.replace('4,999 draws', '4,999 draws (999 in panel C)') + ' ' + STARS)


PAIRS = [('Not registered for VAT', 'Registered for VAT'), ('Centre (within 11 km)', 'Periphery'), ('1 to 2.5 km from the earlier network', 'More than 2.5 km')]


def who():
    t = read('who_gains')
    t = t[t.method == 'comparison']
    body = []
    for radius, title in ((1000, 'Panel A. Station within 1 km'), (1500, 'Panel B. Station within 1.5 km')):
        a = [one(t, radius=radius, part=p, split=' / '.join(q)) for q in PAIRS for p in q]
        d = [one(t, radius=radius, part='Difference', split=' / '.join(q)) for q in PAIRS]
        body += [rf'\multicolumn{{7}}{{l}}{{\textit{{{title}}}}} \\', line(r'\quad New station', *[est(q.estimate, q.se) for q in a]),
                 line('', *[err(q.se) for q in a]),
                 line(r'\quad Difference', *[rf'\multicolumn{{2}}{{c}}{{{est(q.estimate, q.se)}\hspace{{1.4em}}{err(q.se)}}}' for q in d]),
                 line(r'\quad Test before opening, $p$', *[pval(q.pre_p) for q in a]),
                 line(r'\quad Served cells', *[num(q.treated, 0) for q in a]) + ('[4pt]' if radius == 1000 else '')]
    write('tab4_who_gains', 'Which Businesses and Which Places', 'lcccccc',
          [line('', *[f'({k})' for k in range(1, 7)]),
           line('', r'\multicolumn{2}{c}{Registered for VAT}', r'\multicolumn{2}{c}{Part of the city}', r'\multicolumn{2}{c}{Earlier network}'),
           r'\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}', line('', 'No', 'Yes', 'Center', 'Periphery', 'Near', 'Far')], body,
          'Outcome and estimator as in Table~\\ref{tab:tab2_main}, column (1), run separately for each group with the never served cells of the same group as comparison. Columns (1) and (2) follow the individual businesses that did not sell, or sold, '
          'under the value added tax in the year before the opening, in cells with at least ten such businesses in 1392. The center is the area within 11 km of Imam Khomeini Square. '
          'Near means less than 2.5 km from a station that was open before 2015. The standard error of a difference treats the two groups as independent. ' + ERRORS + ' ' + STARS, size='footnotesize')


def groups():
    t = read('who_gains')
    names = [('Not registered for VAT', 'Not registered for VAT'), ('Registered for VAT', 'Registered for VAT'), ('Centre (within 11 km)', 'Center'), ('Periphery', 'Periphery'),
             ('1 to 2.5 km from the earlier network', 'Near the earlier network'), ('More than 2.5 km', 'Far from the earlier network'),
             ('Fewer businesses than the median cell', 'Fewer businesses in 1392'), ('More businesses', 'More businesses in 1392')]
    body = []
    for k, (key, name) in enumerate(names):
        q = [one(t, radius=r, part=key, method=m) for r in (1000, 1500) for m in ('comparison', 'instrument')]
        body.append(line(name, *[x for p in q for x in (est(p.estimate, p.se), err(p.se))]) + ('[3pt]' if k in (1, 3, 5) else ''))
    write('tabB10_groups', 'Groups of Businesses and Places, With and Without the Instrument', 'l' + PAIR * 4,
          [line('', r'\multicolumn{4}{c}{Station within 1 km}', r'\multicolumn{4}{c}{Station within 1.5 km}'), r'\cmidrule(lr){2-5}\cmidrule(lr){6-9}',
           line('', *[rf'\multicolumn{{2}}{{c}}{{{k}}}' for k in ('Comparison', 'Instrument') * 2]), r'\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-9}',
           line('', *['Effect', '(s.e.)'] * 4)], body,
          'The columns for the comparison follow Table~\\ref{tab:tab4_who_gains} and those for the instrument Table~\\ref{tab:tab3_instrument}, column (4), run separately for each group. The last two rows split the cells at the median number of individual filers in 1392. ' + STARS, size='footnotesize')


def firms():
    t = read('companies')
    who_ = ('individuals', 'companies', 'all businesses')
    c = {k: [one(t, radius=r, who=w, method=k, version='Same district and year') for r in (1000, 1500) for w in who_] for k in ('comparison', 'instrument')}
    a, b = c['comparison'], c['instrument']
    body = [line('Comparison', *[est(q.estimate, q.se) for q in a]), line('', *[err(q.se) for q in a]) + '[2pt]',
            line('Instrument', *[est(q.estimate, q.se) for q in b]), line('', *[err(q.se) for q in b]), r'\midrule',
            line('Test before opening, $p$', *[pval(q.pre_p) for q in a]), line('First stage $F$', *[num(q.F, 0) for q in b]),
            line('Served cells', *[num(q.treated, 0) for q in a]), line('Cells on a straight line', *[num(q.on_line, 0) for q in b])]
    write('tab5_companies', 'Individual Businesses and Companies, Openings From 2018', 'lcccccc',
          [line('', *[f'({k})' for k in range(1, 7)]), line('', r'\multicolumn{3}{c}{Station within 1 km}', r'\multicolumn{3}{c}{Station within 1.5 km}'),
           r'\cmidrule(lr){2-4}\cmidrule(lr){5-7}', line('', 'Individuals', 'Companies', 'Together', 'Individuals', 'Companies', 'Together')], body,
          OUTCOME + ', for businesses run by individuals, for registered companies and for the two together. Company returns are complete from 1396, so all columns use the stations opened from 2018 on and the years 1396 to 1403. '
          'Cells have at least ten filers of the kind in the column (individuals in 1392, the others in 1396). The first row is the estimator of Table~\\ref{tab:tab2_main}, column (1), and the second that of Table~\\ref{tab:tab3_instrument}, column (4). '
          + ERRORS + ' ' + STARS, size='footnotesize')


def lights():
    t, l = read('night_lights'), read('light_and_businesses')
    t = t[t.radius == 1000]
    def row(name, used, version, businesses):
        q = [one(t, cells_used=used, version=version, series=k) for k in ((['businesses'] if businesses else []) + ['noaa', 'nasa'])]
        gap = [] if businesses else ['']
        n = q[0].treated if not pd.isna(q[0].treated) else q[0].on_line
        return [line(rf'\quad {name}', *gap, *[est(x.estimate, x.se) for x in q], num(n, 0)), line('', *gap, *[err(x.se) for x in q], ''),
                line(r'\quad\quad Test before opening, $p$', *gap, *[pval(x.pre_p) for x in q], '')]
    wide = [one(t, cells_used='all, no station within 1.5 km', version='Same district, equally bright', series=k) for k in ('noaa', 'nasa')]
    body = [r'\multicolumn{5}{l}{\textit{Panel A. The cells of the tax sample}} \\', *row('Same district', 'tax sample', 'Same district', True),
            *row('Same district, equally bright before', 'tax sample', 'Same district, equally bright', True), r'\addlinespace[3pt]',
            r'\multicolumn{5}{l}{\textit{Panel B. All cells of the city}} \\', *row('Same district', 'all', 'Same district', False),
            *row('Same district, equally bright before', 'all', 'Same district, equally bright', False),
            *row('Same district, starting conditions', 'all', 'Same district, starting conditions as controls', False),
            *row('Straight line instrument', 'all', 'Straight line instrument', False), r'\addlinespace[3pt]',
            r'\multicolumn{5}{l}{\textit{Panel C. Light that goes with ten percent more businesses}} \\']
    for name, key in (('Between places', 'Between places'), ('Over time in one place', 'Over time in one place')):
        q = [one(l, series=k, version=key) for k in ('noaa', 'nasa')]
        b = [x.percent_light_per_10_percent_businesses for x in q]
        body += [line(rf'\quad {name}', '', *[est(x, y.se) for x, y in zip(b, q)], num(q[0].cells, 0)), line('', '', *[err(y.se) for y in q], '')]
    write('tab6_night_lights', 'Tax Records and Night Light', 'lcccc',
          [line('', '(1)', '(2)', '(3)', '(4)'), line('', 'Businesses', 'Light,', 'Light,', 'Served'), line('', 'still filing', 'NOAA', 'NASA', 'cells')], body,
          'Panels A and B show the effect of a new station within 1 km on the outcome of Table~\\ref{tab:tab2_main}, column (1), and on $100\\times\\log$ of the mean night light of the cell, years 0 to 5. NOAA is the yearly composite without outliers and background light, '
          'NASA the mean of the clear nights in the Black Marble series. Equally bright compares cells of the same district and the same fifth of light in 2013 and 2014. Starting conditions are light in 2013 and 2014, distance to the center, population and vegetation. '
          'Light is seen everywhere, so in panel B every cell of the city takes part and a never served cell is one with no station within 1 km. With the 1.5 km of the tax results the two estimates for equally bright places are '
          + ' and '.join(f'{num(x.estimate)} {err(x.se)}' for x in wide) + '. The test before opening is the joint test of the three yearly differences before the opening. Panel C gives the percent difference in light that goes with ten percent more individual filers, 2013 to 2024, within districts and years, in cells with at least ten filers in every year; column (4) then counts all cells. '
          + ERRORS.replace('Standard errors in parentheses come', 'Standard errors in parentheses are clustered by station catchment in panel C. In panels A and B they come').replace('4,999 draws', '4,999 draws (299 with starting conditions)') + ' ' + STARS)


# ---------------------------------------------------------------- tables of the appendix
def straight_lines():
    t = pd.read_csv(s.DATA / 'straight_lines.csv')
    body, last = [], None
    for q in t.itertuples():
        if last not in (None, q.line):
            body.append(r'\addlinespace[3pt]')
        body.append(line(str(q.line), q.start, q.end, str(q.year)))
        last = q.line
    write('tabA2_lines', 'The Straight Segments of the Instrument', 'cllc', [line('Line', 'From', 'To', 'Year')], body,
          "The fixed points are the ends of each line and the stations that it shares with another line. Ayatollah Kashani is where the extension of Line 4 that is under construction meets Line 6, and Meydan-e San'at was the northern end of Line 7 until 2023. "
          'The year is the calendar year in which the line opened along that stretch. On the parts of Line 3 in the first three rows trains had already run since 2012 or 2014, and the year is that of their first new station.', size='footnotesize')


def stations():
    t = pd.read_csv(s.DATA / 'stations.csv')
    t = t[(t.old == 0) & (t.year_in_operation <= 2024) & (t.in_city == 1)].sort_values(['line', 'in_operation_from'])
    cells = [[q.station.replace('&', r'\&').replace(' (Khanevadeh Hospital)', '').replace('Emam ', 'Imam ').replace('Airport Terminal ', 'Airport '), str(q.line), q.in_operation_from[:7], str(int(q.year_in_operation) - s.TO_CALENDAR)] for q in t.itertuples()]
    half = (len(cells) + 1) // 2
    body = [line(*a, '', *b) for a, b in zip(cells[:half], cells[half:] + [[''] * 4] * (2 * half - len(cells)))]
    twice = t[(t.first_opening != t.in_operation_from)]
    assert (t.source != 'urbanrail.net').all()                     # every date has a second source
    write('tabA1_stations', 'New Stations in the City, 2015 to 2024', '@{}lcccclccc@{}',
          [line(*['Station', 'Line', 'Opened', 'Tax year'], '', *['Station', 'Line', 'Opened', 'Tax year'])], body,
          f'An interchange station is counted once. Four stations that opened outside the city in these years are not listed: Shahr-e Aftab, Imam Khomeini Airport, Parand and Garmdareh. None of them is near a cell used in the tax results. Dates are from the chronology of UrbanRail.Net, and the year of each of the {len(t)} stations was checked against a second source, mostly press reports in Persian. '
          'The tax year is the Iranian year that begins in the calendar year of the opening. Line 7 opened in June 2017, closed on 30 October 2017 and came back in steps from July 2018, and its stations count from the date on which they were in lasting operation; '
          f'{["", "one", "two", "three", "four", "five", "six", "seven", "eight"][len(twice)]} of them ({", ".join(twice.station)}) had first opened between June and September 2017. Two more stations in the city opened in 2025, after the period of the tax data, and cells near them are not used for comparison.', size='footnotesize', gap='3pt')


def yearly():
    a, b = read('paths_individuals'), read('paths_companies')
    series = [(a, 'individuals 1000'), (a, 'individuals 1500'), (a, 'not closed for good 1000'), (b, 'companies 1000')]
    body = []
    for y in range(-5, 10):
        cells = []
        for t, name in series:
            q = t[(t.series == name) & (t.year == y)]
            cells += ['', '', ''] if q.empty else [est(q.estimate.iloc[0], q.se.iloc[0]), err(q.se.iloc[0]), num(q.cells.iloc[0], 0)]
        body.append(line(num(y, 0), *cells))
    body.insert(5, r'\midrule')
    write('tabB1_yearly', 'Effects by Year Since Opening', 'l' + (PAIR + 'r') * 4,
          [line('Year', *[rf'\multicolumn{{3}}{{c}}{{{n}}}' for n in ('Still filing, 1 km', 'Still filing, 1.5 km', 'Not closed, 1 km', 'Companies, 1 km')]),
           r'\cmidrule(lr){2-4}\cmidrule(lr){5-7}\cmidrule(lr){8-10}\cmidrule(lr){11-13}', line('', *['Effect', '(s.e.)', 'Cells'] * 4)], body,
          'Specification of Table~\\ref{tab:tab2_main}. Before the opening each coefficient is the change from the year before; from year 0 on it is the change since the year before the opening. Cells are the served cells observed at that distance from the opening. ' + STARS, size='footnotesize')


def versions():
    t = read('robustness')
    names = {'Same distance to the centre': 'Same distance to the center', 'Never served cells more than 2 km away': 'More than 2 km from any station',
             'Same tax office, served cells of the baseline': 'Same tax office, same served cells'}
    def rows(blocks):
        out = []
        for block, title in blocks:
            out.append(rf'\multicolumn{{9}}{{l}}{{\textit{{{title}}}}} \\')
            for v in t[(t.block == block) & (t.radius == 1000)].version:
                q = [one(t, radius=r, block=block, version=v) for r in (1000, 1500)]
                out.append(line(rf'\quad {names.get(v, v)}', *[x for p in q for x in (est(p.estimate, p.se), err(p.se), pval(p.pre_p), num(p.treated, 0))]))
        return out
    head = [line('', r'\multicolumn{4}{c}{Station within 1 km}', r'\multicolumn{4}{c}{Station within 1.5 km}'), r'\cmidrule(lr){2-5}\cmidrule(lr){6-9}',
            line('', *['Effect', '(s.e.)', 'Before, $p$', 'Served'] * 2)]
    write('tabB2_versions', 'Other Comparison Cells, Windows and Controls', 'l' + (PAIR + 'cc') * 2, head,
          rows((('baseline', 'Baseline'), ('window', 'Other windows'), ('comparison', 'Other comparison cells'), ('controls', 'Controls'))),
          'Each row changes one part of the specification of Table~\\ref{tab:tab2_main}, column (1). Equally bright refers to fifths of night light in 2013 and 2014, and the distance to the center to ten bands. The tax office is the one that handles most of the individual taxpayers of the cell. Most tax offices cover several districts, so more served cells find a comparison; the row below it keeps to the served cells of the baseline. With the nearest cells, each served cell is compared with the mean of its 10, 20 or 40 nearest never served cells '
          'and no test before opening is computed. Served gives the number of served cells. ' + STARS, size='footnotesize', gap='3.6pt')
    write('tabB3_leaving_out', 'Leaving Out Lines and Years of Opening', 'l' + (PAIR + 'cc') * 2, head,
          rows((('line', 'Leaving out one line'), ('line only', 'One line alone'), ('opening year', 'Leaving out one year of openings'))),
          'Specification of Table~\\ref{tab:tab2_main}, column (1). Only the four lines shown opened new stations in the city in these years. Line 3 opened its new stations mostly in 2015 and 2016 and is the line that we can follow for longest. Served gives the number of served cells. ' + STARS, size='footnotesize')


def early():
    t = read('early_openings')
    body = []
    for name, title in (('still filing', 'Still filing'), ('not closed for good', 'Not closed for good')):
        body.append(rf'\multicolumn{{8}}{{l}}{{\textit{{{title}}}}} \\')
        for r in (1000, 1500):
            for k in (2, 3):
                q = one(t, radius=r, outcome=name, shift=k)
                body.append(line(rf'\quad Within {r / 1000:g} km', str(k), est(q.early, q.early_se), err(q.early_se), est(q.real, q.real_se), err(q.real_se), est(q.gap, q.gap_se), err(q.gap_se)))
    write('tabB4_early', 'Openings Dated Too Early', 'lc' + PAIR * 3,
          [line('', 'Years', r'\multicolumn{2}{c}{Dated early}', r'\multicolumn{2}{c}{True date}', r'\multicolumn{2}{c}{Difference}'),
           r'\cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(lr){7-8}', line('', 'followed', 'Effect', '(s.e.)', 'Effect', '(s.e.)', 'Effect', '(s.e.)')], body,
          'For openings dated early, the group of businesses is fixed two or three years before the true base year and followed only until the year before the true opening. The next columns follow the true openings for the same number of years. '
          'Specification of Table~\\ref{tab:tab2_main}, column (1). ' + STARS)


def instrument_versions():
    t = read('instrument')
    basic = dict(outcome='still filing', years='all after', lines=None, comparison=None, drawn=None)
    rows = [('All lines, all years after opening', {}), ('All lines, years 0 to 5', dict(years='0 to 5')), ('Not closed for good', dict(outcome='not closed for good')),
            ('Same tax office', dict(comparison='Same tax office')), ('Same distance to the center', dict(comparison='Same distance to the centre')), None,
            ('Line 3 alone, all years', dict(lines='Line 3')), ('Line 3 alone, years 0 to 5', dict(lines='Line 3', years='0 to 5')),
            ('Line 3 alone, years 0 to 3', dict(lines='Line 3', years='0 to 3')),
            ('Lines 6 and 7 alone, all years', dict(lines='Lines 6 and 7')), ('Lines 6 and 7 alone, years 0 to 5', dict(lines='Lines 6 and 7', years='0 to 5')),
            ('Lines 6 and 7 alone, years 0 to 3', dict(lines='Lines 6 and 7', years='0 to 3')), None,
            ('Main railway station, not Mahdiyeh', dict(drawn='Main railway station in place of Mahdiyeh')),
            ('Older parts of Line 3 dated earlier', dict(drawn='Older parts of Line 3 dated by their first trains')),
            ('Without the older parts of Line 3', dict(drawn='Without the older parts of Line 3'))]
    body = []
    for row in rows:
        if row is None:
            body.append(r'\addlinespace[3pt]')
            continue
        name, where = row
        q = [one(t, radius=r, **{**basic, **where}) for r in (1000, 1500)]
        body.append(line(name, *[x for p in q for x in (est(p.estimate, p.se), err(p.se), num(p.F, 0), pval(p.pre_p), num(p.on_line, 0))]))
    write('tabB5_instrument', 'The Instrument in Other Versions', 'l' + (PAIR + 'ccc') * 2,
          [line('', r'\multicolumn{5}{c}{Station within 1 km}', r'\multicolumn{5}{c}{Station within 1.5 km}'), r'\cmidrule(lr){2-6}\cmidrule(lr){7-11}',
           line('', *['Effect', '(s.e.)', '$F$', 'Before, $p$', 'Cells'] * 2)], body,
          'Column (4) of Table~\\ref{tab:tab3_instrument}, changing one part at a time. Before gives the $p$ value of the joint test of the three yearly differences before the line opened between cells on a line and cells on no line. Cells is the number of cells on a line. '
          'In the rows by line, cells near the other lines are left out, and years 0 to 5 or 0 to 3 are the first six or four years after the opening. The last three rows concern the parts of Line 3 on which trains ran before 2015 and new stations opened in that year: '
          'the first takes the main railway station and not Mahdiyeh as the fixed point in the south, the second dates these parts by their first trains, in 2012 and 2014, and the third leaves out the cells near them. ' + STARS, size='footnotesize', gap='2.8pt')


def company_versions():
    t = read('companies')
    t = t[(t.who == 'companies') & (t.method == 'comparison')]
    names = [('Same district and year', 'Same district (Table~\\ref{tab:tab5_companies})'), ('Same district and size class', 'Same district and size class'), ('Same tax office', 'Same tax office'),
             ('Same distance to the centre', 'Same distance to the center'), ('10 nearest never served cells', '10 nearest never served cells'), ('20 nearest never served cells', '20 nearest never served cells'),
             ('40 nearest never served cells', '40 nearest never served cells'), ('Opening dated 1 years too early', 'Opening dated one year early'),
             ('Opening dated 2 years too early', 'Opening dated two years early'), ('Not closed for good', 'Not closed for good'), ('Number of companies', 'Number of companies filing')]
    body = []
    for key, name in names:
        q = [one(t, radius=r, version=key) for r in (1000, 1500)]
        body.append(line(name, *[x for p in q for x in (est(p.estimate, p.se), err(p.se), pval(p.pre_p), num(p.treated, 0))]))
        if key in ('40 nearest never served cells', 'Opening dated 2 years too early'):
            body.append(r'\addlinespace[3pt]')
    write('tabB6_companies', 'Registered Companies in Other Versions', 'l' + (PAIR + 'cc') * 2,
          [line('', r'\multicolumn{4}{c}{Station within 1 km}', r'\multicolumn{4}{c}{Station within 1.5 km}'), r'\cmidrule(lr){2-5}\cmidrule(lr){6-9}',
           line('', *['Effect', '(s.e.)', 'Before, $p$', 'Served'] * 2)], body,
          'Table~\\ref{tab:tab5_companies}, column (2), first row, changing one part at a time. The last two rows change the outcome. ' + STARS, size='footnotesize')


def others():
    t = read('other_outcomes')
    body = []
    short = {'VAT payers that stop selling within a year': 'VAT payers that stop selling', 'Businesses that stop filing in a year': 'Filers that stop', 'New filers in a year': 'New filers'}
    for name in t[t.radius == 1000].outcome:
        q = [one(t, radius=r, outcome=name) for r in (1000, 1500)]
        unit = '' if q[0].unit == 'percent' else ' (points a year)'
        body.append(line(short.get(name, name) + unit, q[0].data.replace('Tax returns, ', '').replace('Company returns, ', '').replace('Quarterly VAT returns, ', '').replace('Payroll lists, ', '').replace('openings from 2018', '1394 to 1403'),
                         *[x for p in q for x in (num(p.estimate, 1), err(p.se, 1), pval(p.p_holm))]))
    write('tabB7_other_outcomes', 'Numbers, Sales, Jobs and Turnover', 'llrrcrrc',
          [line('', '', r'\multicolumn{3}{c}{Station within 1 km}', r'\multicolumn{3}{c}{Station within 1.5 km}'), r'\cmidrule(lr){3-5}\cmidrule(lr){6-8}',
           line('Outcome', 'Years', 'Effect', '(s.e.)', '$p$, Holm', 'Effect', '(s.e.)', '$p$, Holm')], body,
          'Effects in percent, or in percentage points a year where stated. The first three rows use the estimator of Table~\\ref{tab:tab2_main}. The same business rows compare the change in the log amount of a business since the year before the opening (for VAT, since the same season of the last year before the quarter of the opening) '
          'with the change of businesses in never served cells of the same district. The payroll lists begin in 1400, so the rows built on them cover the stations opened from 2022 to 2024 and at most two years after the opening. The yearly rates use the imputation estimator of \\citet{borusyak2024}, with openings from 2018 for individual filers. Standard errors are clustered by station catchment. '
          'Holm $p$ values correct for the number of outcomes in the column.', size='footnotesize')


def per_hundred():
    t = read('main')
    body = []
    for key, name in (('stayers per 100', 'Established businesses still filing'), ('newcomers per 100', 'Businesses that filed for the first time later'), ('all per 100', 'All individual filers')):
        q = [one(t, radius=r, outcome=key) for r in (1000, 1500)]
        body.append(line(name, *[x for p in q for x in (est(p.estimate, p.se), err(p.se))]))
    write('tabB8_per_hundred', 'Per Hundred Businesses on File Before the Opening', 'l' + PAIR * 2,
          [line('', r'\multicolumn{2}{c}{Station within 1 km}', r'\multicolumn{2}{c}{Station within 1.5 km}'), r'\cmidrule(lr){2-3}\cmidrule(lr){4-5}', line('', 'Effect', '(s.e.)', 'Effect', '(s.e.)')], body,
          'The dependent variable is the number of businesses of each kind per hundred businesses on file in the cell in the year before the opening, average of years 0 to 5. The third row is the sum of the first two. Estimator of Table~\\ref{tab:tab2_main}. ' + STARS)


def rings():
    t = read('rings')
    body = [line(f'{q.inner / 1000:g} to {q.outer / 1000:g} km', est(q.estimate, q.se), err(q.se), pval(q.pre_p), num(q.treated, 0)) for q in t.itertuples()]
    write('tabB11_rings', 'The Effect by Distance to the Station', 'l' + PAIR + 'cc', [line('Nearest station', 'Effect', '(s.e.)', 'Before, $p$', 'Served')], body,
          'Each row takes the cells whose nearest station lies at the stated distance and opened between 2015 and 2024, and compares them with cells of the same district that have no station within 2 km. Cells near a station opened before 2015 are left out. '
          'Specification of Table~\\ref{tab:tab2_main}, column (1). ' + STARS)


def checks():
    t = read('further_checks')
    names = {'Line 7 dated by its first opening': 'Six stations of Line 7 dated 2017', 'Without the places near these stations': 'Without the places near these six',
             'Clustered by municipal district': 'Baseline, errors by district'}
    for k, word in ((3, 'three'), (5, 'five')):
        names[f'Yearly difference, last {k} years'] = f'Mean yearly difference, last {word} years'
        names[f'Effect if it runs on, last {k} years'] = 'Effect if it runs on after the opening'
    body = []
    for block, title in (('years and dates', 'Years and dates'), ('errors', 'Standard errors'), ('before', 'Differences before the opening')):
        body.append(rf'\multicolumn{{9}}{{l}}{{\textit{{{title}}}}} \\')
        for v in t[(t.block == block) & (t.radius == 1000)].version:
            q = [one(t, radius=r, block=block, version=v) for r in (1000, 1500)]
            body.append(line(rf'\quad {names.get(v, v)}', *[x for p in q for x in (est(p.estimate, p.se), err(p.se), pval(p.pre_p), num(p.treated, 0))]))
    write('tabB12_checks', 'Further Checks', 'l' + (PAIR + 'cc') * 2,
          [line('', r'\multicolumn{4}{c}{Station within 1 km}', r'\multicolumn{4}{c}{Station within 1.5 km}'), r'\cmidrule(lr){2-5}\cmidrule(lr){6-9}',
           line('', *['Effect', '(s.e.)', 'Before, $p$', 'Served'] * 2)], body,
          'Specification of Table~\\ref{tab:tab2_main}, column (1), changing one thing at a time. Returns up to 1399 end before the registration campaign, and returns up to 1398 come from one system. Six stations of Line 7 first opened in 2017, before the line closed for some months. '
          'The rows on differences before the opening give the mean of the last three or five yearly coefficients before the opening, and the effect that is left when this yearly difference is assumed to go on through years 0 to 5. Served gives the number of served cells. ' + STARS, size='footnotesize', gap='3.0pt')


def planned():
    t = read('planned_lines')
    names = [('Baseline', 'Baseline'), ('Compared with planned lines', 'Planned lines as comparison'), ('Planned lines as if opened', 'Planned lines, as if served')]
    body = []
    for item in names:
        q = [one(t, radius=r, version=item[0]) for r in (1000, 1500)]
        body.append(line(item[1], *[x for p in q for x in (est(p.estimate, p.se), err(p.se), pval(p.pre_p), num(p.treated, 0), num(p.cells, 0))]))
    write('tabB13_planned', 'Places on Planned Lines That Have Not Opened', 'l' + (PAIR + 'ccc') * 2,
          [line('', r'\multicolumn{5}{c}{Station within 1 km}', r'\multicolumn{5}{c}{Station within 1.5 km}'), r'\cmidrule(lr){2-6}\cmidrule(lr){7-11}',
           line('', *['Effect', '(s.e.)', 'Before, $p$', 'Served', 'Cells'] * 2)], body,
          'Places on planned lines are never served cells within 1 km (left) or 1.5 km (right) of the planned routes of Lines 8 to 11, read from a network map of the metro company and the list of planned stations (Figure~\\ref{fig:planned}). The second row follows Table~\\ref{tab:tab2_main}, column (1), with only these cells as comparison. '
          'The third row compares them with the other never served cells of their district, as if they had been served in the years in which the real stations opened. '
          'Served gives the number of served cells, and in the third row the number of cells on planned lines. ' + ERRORS + ' ' + STARS, size='footnotesize', gap='2.8pt')


def light_versions():
    t = read('night_lights')
    t = t[t.cells_used != 'tax sample']
    body = []
    for used, title in (('all', 'Whole city'), ('Centre (within 11 km)', 'Center (within 11 km)'), ('Periphery', 'Periphery')):
        body.append(rf'\multicolumn{{9}}{{l}}{{\textit{{{title}}}}} \\')
        for v in ('Same district', 'Same district, equally bright'):
            for r in (1000, 1500):
                q = [one(t, radius=r, cells_used=used, version=v, series=k) for k in ('noaa', 'nasa')]
                body.append(line(rf'\quad {v}', f'{r / 1000:g}', *[x for p in q for x in (est(p.estimate, p.se), err(p.se), pval(p.pre_p))], num(q[0].treated, 0)))
    write('tabB9_light', 'Night Light by Distance and Part of the City', 'lc' + (PAIR + 'c') * 2 + 'c',
          [line('', 'Within', r'\multicolumn{3}{c}{NOAA}', r'\multicolumn{3}{c}{NASA}', 'Served'), r'\cmidrule(lr){3-5}\cmidrule(lr){6-8}',
           line('Compared with', '(km)', 'Effect', '(s.e.)', 'Before, $p$', 'Effect', '(s.e.)', 'Before, $p$', 'cells')], body,
          'Panel B of Table~\\ref{tab:tab6_night_lights} for other distances and parts of the city. Each series is matched on its own brightness, so that the number of served cells in the rows for equally bright places, given here for NOAA, differs by a few cells for NASA. ' + STARS, size='footnotesize')


ALL = (balance, main, instrument, who, firms, lights, stations, straight_lines, yearly, versions, early, instrument_versions, company_versions, others, per_hundred, light_versions,
       groups, rings, checks, planned)

if __name__ == '__main__':
    for table in ALL:
        table()
