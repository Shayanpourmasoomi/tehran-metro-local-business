"""All figures, in one style, from the files in results/ and data/."""
import json

import geopandas as gpd
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

import settings as s
from inputs import City

BLUE, GREY, OCHRE, PLUM, LIGHT = '#1F4E79', '#6B6B6B', '#B9770E', '#7B3F6E', '#D9DEE4'
WIDTH = 6.5
mpl.rcParams.update({
    'font.family': 'serif', 'font.serif': ['Times New Roman', 'Liberation Serif', 'STIXGeneral', 'DejaVu Serif'],
    'mathtext.fontset': 'stix', 'font.size': 9, 'axes.titlesize': 9, 'axes.labelsize': 9, 'legend.fontsize': 8,
    'xtick.labelsize': 8, 'ytick.labelsize': 8, 'axes.linewidth': .6, 'axes.spines.top': False, 'axes.spines.right': False,
    'xtick.major.width': .6, 'ytick.major.width': .6, 'xtick.major.size': 3, 'ytick.major.size': 3, 'legend.frameon': False,
    'axes.titlelocation': 'left', 'axes.titlepad': 6, 'lines.linewidth': 1.3, 'pdf.fonttype': 42, 'savefig.dpi': 300,
    'figure.dpi': 110, 'savefig.bbox': 'tight', 'savefig.pad_inches': .03})


CLEAN = dict(frameon=True, facecolor='white', edgecolor='none', framealpha=1, borderpad=.15)     # legends that hide the lines behind them


def save(fig, name):
    for kind in ('pdf', 'png'):
        fig.savefig(s.FIGURES / f'{name}.{kind}')
    return fig


def read(name):
    return pd.read_csv(s.RESULTS / f'{name}.csv')


# ---------------------------------------------------------------- pieces shared by the figures
def coefficients(ax, path, color=BLUE, marker='o', label=None, shift=0.0, first=-5, last=9, line=True):
    """Yearly coefficients with 95 percent intervals: hollow before the opening, filled from it on."""
    q = path[path.year.between(first, last)]
    x = q.year.values + shift
    ax.vlines(x, q.estimate - 1.96 * q.se, q.estimate + 1.96 * q.se, color=color, lw=.9, zorder=2)
    after = q.year.values >= 0
    if line:
        ax.plot(np.r_[-1 + shift, x[after]], np.r_[0, q.estimate[after]], color=color, lw=1.1, zorder=2)
    ax.plot(x[after], q.estimate[after], ls='', marker=marker, ms=4.6, color=color, zorder=3, label=label)
    ax.plot(x[~after], q.estimate[~after], ls='', marker=marker, ms=4.6, mfc='white', mec=color, mew=1, zorder=3)


def years_axis(ax, first=-5, last=9, label=True):
    ax.axhline(0, color='black', lw=.6, zorder=1)
    ax.axvline(-.5, color=GREY, lw=.7, ls=(0, (4, 3)), zorder=1)
    ax.set_xticks(range(first, last + 1))
    ax.set_xlim(first - .6, last + .6)
    if label:
        ax.set_xlabel('Years since the station opened')


def letter(ax, text, title, x=0.0):
    ax.set_title(f'{text}. {title}', x=x)


def level_titles(fig, axes, texts, y):
    """Panel titles at one height, also when one panel is a map that does not fill its box."""
    for ax, text in zip(axes, texts):
        fig.text(ax.get_position(original=True).x0, y, text, ha='left', va='bottom', fontsize=9)


def base_map(ax, values, colours, edge='white'):
    """Cells as squares.  values: class of each cell (-1 = not drawn); colours: one per class."""
    grid = gpd.read_file(s.DATA / 'tehran_grid_with_metro_buffers_finall_1.gpkg').to_crs(32639)
    grid['grid_id'] = grid.grid_id.astype(int)
    grid = grid.sort_values('grid_id').reset_index(drop=True)
    for k, colour in enumerate(colours):
        part = grid[values == k]
        if len(part):
            part.plot(ax=ax, facecolor=colour, edgecolor=edge, linewidth=.12)
    ax.set_aspect('equal')
    ax.set_axis_off()
    return grid


def network(ax, old=GREY, new='black', lines=True):
    """Stations, and the track between neighbouring stations."""
    st = pd.read_csv(s.DATA / 'stations.csv')
    raw = {d['name']: d for d in json.load(open(s.DATA / 'tehran_metro_stations_v2.json', encoding='utf-8'))}
    at = st.set_index('station')[['x', 'y', 'old']]
    seen, pairs = set(), {0: [], 1: []}
    for name, d in raw.items():
        for other in d['rel']:
            key = tuple(sorted((name, other)))
            if key in seen or name not in at.index or other not in at.index:
                continue
            seen.add(key)
            a, b = at.loc[name], at.loc[other]
            pairs[int(bool(a.old) and bool(b.old))].append([(a.x, a.y), (b.x, b.y)])
    if lines:
        ax.add_collection(LineCollection(pairs[1], colors=old, linewidths=.8, zorder=4))
        ax.add_collection(LineCollection(pairs[0], colors=new, linewidths=1.0, zorder=4))
    inside = st[(st.x > 505000) & (st.y > 3935000)]
    o, n = inside[inside.old == 1], inside[(inside.old == 0) & (inside.year_in_operation <= 2024)]
    ax.plot(o.x, o.y, ls='', marker='o', ms=2.6, mfc='white', mec=old, mew=.7, zorder=5)
    ax.plot(n.x, n.y, ls='', marker='o', ms=3.0, mfc=new, mec='white', mew=.3, zorder=6)
    return st


def frame(ax, grid, scale_at=(0.03, 0.06)):
    x0, y0, x1, y1 = grid.total_bounds
    ax.set_xlim(x0 - 300, x1 + 300)
    ax.set_ylim(y0 - 300, y1 + 300)
    a, b = x0 + scale_at[0] * (x1 - x0), y0 + scale_at[1] * (y1 - y0)
    ax.plot([a, a + 5000], [b, b], color='black', lw=1.4, solid_capstyle='butt', zorder=7)
    ax.text(a + 2500, b + 350, '5 km', ha='center', va='bottom', fontsize=8)


# ---------------------------------------------------------------- figures of the text
def map_of_openings():
    from common import IN_SAMPLE, NEW, city
    g = NEW[s.R_MAIN]
    near_old = (city.to_station[:, city.old] <= s.R_MAIN).any(1)
    groups = [(2015, 2016), (2017, 2018), (2019, 2020), (2021, 2022), (2023, 2024)]
    ramp = [mpl.colormaps['YlGnBu'](v) for v in (.95, .78, .60, .42, .25)]
    value = np.full(city.n, 7)                                     # outside the comparison
    value[near_old] = 5
    value[np.isnan(g) & IN_SAMPLE] = 6
    for k, (a, b) in enumerate(groups):
        value[(g >= a) & (g <= b) & IN_SAMPLE] = k
    fig, ax = plt.subplots(figsize=(WIDTH, 4.5))
    grid = base_map(ax, value, ramp + ['#BDBDBD', '#F3E3C3', '#F4F4F4'])
    network(ax)
    frame(ax, grid)
    keys = [Patch(fc=c, ec='none', label=f'{a} and {b}') for c, (a, b) in zip(ramp, groups)]
    fig.legend(handles=keys, title='First new station within 1 km', loc='upper left', bbox_to_anchor=(.14, .115), alignment='left',
               title_fontsize=8, handlelength=1.2)
    keys = [Patch(fc='#F3E3C3', ec='none', label='Never served, used for comparison'),
            Patch(fc='#BDBDBD', ec='none', label='Within 1 km of a station opened before 2015'),
            Patch(fc='#F4F4F4', ec='#CFCFCF', lw=.4, label='Not used'),
            Line2D([], [], marker='o', ms=4, mfc='white', mec=GREY, color=GREY, lw=.8, label='Stations and lines before 2015'),
            Line2D([], [], marker='o', ms=4, mfc='black', mec='white', color='black', lw=1, label='New stations, 2015 to 2024')]
    fig.legend(handles=keys, loc='upper left', bbox_to_anchor=(.48, .115), alignment='left', handlelength=1.6)
    return save(fig, 'fig1_map')


def raw_shares():
    q = read('raw_share_still_filing')
    q = q[q.radius == s.R_MAIN]
    fig, ax = plt.subplots(figsize=(WIDTH * .78, 3.1))
    for column, colour, marker, text, dash in (('served', BLUE, 'o', 'Within 1 km of a new station', '-'),
                                               ('never', GREY, 's', 'Never served', (0, (4, 2)))):
        ax.plot(np.r_[-1, q.year], np.r_[100, q[column]], color=colour, ls=dash, marker=marker, ms=4.2)
        ax.annotate(text, (q.year.iloc[-1], q[column].iloc[-1]), xytext=(6, 5 if column == 'served' else -5), textcoords='offset points',
                    color=colour, va='center', fontsize=9)
    ax.axvline(-.5, color=GREY, lw=.7, ls=(0, (4, 3)))
    ax.set_xticks(range(-1, 10))
    ax.set_xlim(-1.4, 13)
    ax.spines['bottom'].set_bounds(-1, 9)
    ax.set_ylim(30, 103)
    ax.set_xlabel('Years since the station opened', x=.36)
    ax.set_ylabel('Businesses still filing (percent)')
    return save(fig, 'fig2_raw_shares')


def main_path():
    q = read('paths_individuals')
    q = q[q.series == 'individuals 1000']
    fig, ax = plt.subplots(figsize=(WIDTH * .88, 3.5))
    q = q[q.year <= 8]
    coefficients(ax, q, last=8)
    years_axis(ax, last=8)
    ax.set_ylabel('Established businesses still filing\n(difference, percent)')
    ax.set_ylim(-7.6, 15)
    ax.set_yticks([-5, 0, 5, 10, 15])
    for year, n in zip(q.year, q.cells):
        ax.text(year, -7.4, f'{n}', ha='center', va='bottom', fontsize=8, color=GREY)
    ax.text(-5.5, -6.2, 'Served cells', fontsize=8, color=GREY, va='bottom')
    ax.legend(handles=[Line2D([], [], ls='', marker='o', ms=4.6, mfc='white', mec=BLUE, label='Change from the year before'),
                       Line2D([], [], color=BLUE, marker='o', ms=4.6, label='Change since the year before opening')],
              loc='upper left', **CLEAN)
    return save(fig, 'fig3_main_path')


ROBUST = [('Baseline', [('baseline', 'Same district and year', 'Same district and year')]),
          ('Other comparison cells', [('comparison', 'Same district and size class', 'Same district and size class'),
                                      ('comparison', 'Same district, equally bright before', 'Same district, equally bright in 2013 and 2014'),
                                      ('comparison', 'Same tax office', 'Same tax office'),
                                      ('comparison', 'Same distance to the centre', 'Same distance to the center'),
                                      ('comparison', '10 nearest never served cells', '10 nearest never served cells'),
                                      ('comparison', '40 nearest never served cells', '40 nearest never served cells'),
                                      ('comparison', 'Never served cells more than 2 km away', 'More than 2 km from any station')]),
          ('Controls', [('controls', 'Starting conditions as controls', 'Starting conditions as controls')]),
          ('Leaving out one line', [('line', f'Without Line {k}', f'Without Line {k}') for k in (3, 4, 6, 7)]),
          ('Leaving out one year of openings', [('opening year', f'Without stations opened in {y}', f'Without {y}') for y in (2015, 2016, 2019, 2021, 2023)])]


def robustness():
    t = read('robustness')
    fig, ax = plt.subplots(figsize=(WIDTH, 5.3))
    y, ticks, names = 0, [], []
    base = t[(t.radius == s.R_MAIN) & (t.block == 'baseline')].estimate.iloc[0]
    for title, rows in ROBUST:
        ax.text(-.505, y, title, transform=ax.get_yaxis_transform(), fontsize=9, style='italic', va='center')
        y += 1
        for block, version, name in rows:
            for radius, marker, colour, shift in ((s.R_MAIN, 'o', BLUE, -.15), (s.R_WIDE, 'D', OCHRE, .2)):
                q = t[(t.radius == radius) & (t.block == block) & (t.version == version)].iloc[0]
                ax.hlines(y + shift, q.estimate - 1.96 * q.se, q.estimate + 1.96 * q.se, color=colour, lw=.9)
                ax.plot(q.estimate, y + shift, marker=marker, ms=4.6 if marker == 'o' else 3.8, color=colour, mfc=colour if marker == 'o' else 'white')
            ticks.append(y)
            names.append(name)
            y += 1
        y += .35
    ax.set_yticks(ticks, names)
    ax.tick_params(axis='y', length=0)
    ax.spines['left'].set_visible(False)
    ax.axvline(0, color='black', lw=.6)
    ax.axvline(base, color=BLUE, lw=.6, ls=(0, (4, 3)), zorder=0)
    ax.set_ylim(y - .3, -.7)
    ax.set_xlim(-1.5, 11)
    ax.set_xlabel('Established businesses still filing (difference, percent)')
    ax.legend(handles=[Line2D([], [], color=BLUE, marker='o', ms=4.6, lw=.9, label='Station within 1 km'),
                       Line2D([], [], color=OCHRE, marker='D', ms=3.8, mfc='white', lw=.9, label='Station within 1.5 km')],
              loc='lower center', bbox_to_anchor=(.35, 1.0), ncol=2)
    fig.subplots_adjust(left=.36)
    return save(fig, 'fig4_robustness')


def instrument():
    city = City()
    lines, moved, t = pd.read_csv(s.DATA / 'straight_lines.csv'), read('instrument_shifted_lines'), read('instrument')
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.0), gridspec_kw=dict(width_ratios=[1.35, 1], wspace=.26))
    ax = axes[0]
    grid = base_map(ax, np.zeros(city.n, int), ['#F1F1F1'])
    network(ax, old='#A8A8A8', new=BLUE)
    ax.add_collection(LineCollection([[(r.x0, r.y0), (r.x1, r.y1)] for r in lines.itertuples()], colors=OCHRE, linewidths=1.6,
                                     linestyles=(0, (3, 1.2)), zorder=6))
    frame(ax, grid)
    ax.legend(handles=[Line2D([], [], color=OCHRE, lw=1.6, ls=(0, (3, 1.2)), label='Straight lines'),
                       Line2D([], [], color=BLUE, marker='o', ms=3.5, label='New stations'),
                       Line2D([], [], color='#A8A8A8', marker='o', ms=3.5, mfc='white', label='Before 2015')],
              loc='upper center', bbox_to_anchor=(.5, .02), ncol=3, columnspacing=1.0, handlelength=1.8)
    ax.set_anchor('N')
    ax = axes[1]
    v = moved[moved.radius == s.R_MAIN].reduced
    real = t[(t.radius == s.R_MAIN) & (t.outcome == 'still filing') & (t.years == 'all after') & t.lines.isna() & t.comparison.isna() & t.drawn.isna()].iloc[0]
    ax.hist(v, bins=np.arange(-4, 4.4, .4), color='#C9CED6', edgecolor='white', lw=.5)
    ax.axvline(real.reduced, color=OCHRE, lw=1.6)
    ax.annotate(f'True lines:\n{real.reduced:.1f}', (real.reduced, ax.get_ylim()[1] * .93), xytext=(-5, 0), textcoords='offset points',
                ha='right', va='top', color='#8A5A0B', fontsize=8)
    ax.set_xlabel('Effect of lying on a line (percent)')
    ax.set_ylabel('Shifted sets of lines')
    level_titles(fig, axes, ('a. Real route and straight lines', 'b. 500 sets of lines moved sideways'), .9)
    return save(fig, 'fig5_instrument')


def night_lights():
    city = City()
    light = pd.read_csv(s.DATA / 'night_lights.csv')
    start = light[light.year.isin([2013, 2014])].groupby('grid_id').light_noaa.mean().reindex(city.id).values
    q = read('paths_night_lights')
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.1), gridspec_kw=dict(width_ratios=[1.2, 1.15], wspace=.24))
    ax = axes[0]
    edges = [0, 20, 30, 40, 50, 60, 1000]
    ramp = [mpl.colormaps['cividis'](x) for x in np.linspace(.05, 1, 6)]
    grid = base_map(ax, np.digitize(start, edges) - 1, ramp, edge='none')
    st = city.stations[(city.stations.old == 0) & (city.stations.year_in_operation <= 2024) & (city.stations.x > 505000) & (city.stations.y > 3935000)]
    ax.plot(st.x, st.y, ls='', marker='o', ms=2.6, mfc='white', mec='black', mew=.6, zorder=6)
    frame(ax, grid)
    names = ['under 20', '20 to 30', '30 to 40', '40 to 50', '50 to 60', 'over 60']
    ax.legend(handles=[Patch(fc=c, label=n) for c, n in zip(ramp, names)] + [Line2D([], [], ls='', marker='o', ms=3.5, mfc='white', mec='black', label='New stations')],
              loc='upper center', bbox_to_anchor=(.45, .02), ncol=3, columnspacing=1.2, handlelength=1.2)
    ax.set_anchor('N')
    ax = axes[1]
    for series, colour, marker, shift, name in (('businesses', BLUE, 'o', 0, 'Businesses'), ('noaa', PLUM, '^', .18, 'Light, NOAA'),
                                                ('nasa', OCHRE, 's', -.18, 'Light, NASA')):
        p = q[q.series == f'same cells {series} Same district, equally bright {s.R_MAIN}']
        coefficients(ax, p, color=colour, marker=marker, label=name, shift=shift, first=-3, last=5)
    years_axis(ax, -3, 5)
    ax.set_ylabel('Difference (percent)')
    ax.legend(loc='upper left', handletextpad=.3, **CLEAN)
    ax.set_ylim(-11, 15)
    level_titles(fig, axes, ('a. Night light, 2013 and 2014 (nW/cm$^2$/sr)', 'b. Businesses and light in the same cells'), .9)
    return save(fig, 'fig6_night_lights')


# ---------------------------------------------------------------- figures of the appendix
def filers():
    a, b = read('filers_by_year'), read('registration_campaign').sort_values('growth')
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.5), gridspec_kw=dict(width_ratios=[1.15, 1], wspace=.3))
    ax = axes[0]
    ax.axvspan(1399.5, 1400.5, color=LIGHT, lw=0)
    ax.plot(a.tax_year, a.individuals / 1000, color=BLUE, marker='o', ms=4)
    ax.plot(a.tax_year, a.companies / 1000, color=OCHRE, marker='D', ms=3.6, mfc='white')
    ax.text(1392, 385, 'Individual businesses', color=BLUE)
    ax.text(1396, 122, 'Companies', color='#8A5A0B')
    ax.text(1400, 612, 'Campaign', ha='center', color=GREY, fontsize=8)
    ax.set_ylim(0, 640)
    ax.set_xticks([1392, 1394, 1396, 1398, 1400, 1402])
    ax.set_xlabel('Iranian tax year')
    ax.set_ylabel('Taxpayers filing in the grid (thousand)')
    letter(ax, 'a', 'Taxpayers filing, 1392 to 1403')
    ax = axes[1]
    y = np.arange(len(b))
    ax.hlines(y, 0, b.growth, color=LIGHT, lw=2)
    ax.plot(b.growth, y, ls='', marker='o', ms=4, color=BLUE)
    ax.set_yticks(y, b.district.astype(int))
    ax.tick_params(axis='y', length=0, labelsize=7)
    ax.set_ylim(-.8, len(b) - .2)
    ax.set_xlim(0, 70)
    ax.set_ylabel('Municipal district')
    ax.set_xlabel('Growth of filers, 1399 to 1400 (percent)')
    letter(ax, 'b', 'The campaign by district')
    return save(fig, 'figA1_filers')


def other_paths():
    ind, com, part = read('paths_individuals'), read('paths_companies'), read('paths_parts')
    panels = [('Station within 1.5 km', [(ind, 'individuals 1500', BLUE, 'o', None)]),
              ('Not closed for good', [(ind, 'not closed for good 1000', BLUE, 'o', None)]),
              ('All individual filers', [(ind, 'all filers 1000', BLUE, 'o', None)]),
              ('Center and periphery', [(part, 'Centre (within 11 km) 1000', BLUE, 'o', 'Center'), (part, 'Periphery 1000', OCHRE, 'D', 'Periphery')]),
              ('By registration for VAT', [(part, 'Not registered for VAT 1000', BLUE, 'o', 'Not registered'), (part, 'Registered for VAT 1000', OCHRE, 'D', 'Registered')]),
              ('Companies, openings from 2018', [(com, 'companies 1000', OCHRE, 'D', None)])]
    fig, axes = plt.subplots(2, 3, figsize=(WIDTH, 4.4), sharex=True, sharey=True, gridspec_kw=dict(wspace=.08, hspace=.28))
    for ax, k, (title, series) in zip(axes.flat, 'abcdef', panels):
        for j, (table, name, colour, marker, label) in enumerate(series):
            coefficients(ax, table[table.series == name], color=colour, marker=marker, label=label, first=-3, last=5,
                         shift=0 if len(series) == 1 else (-.13, .13)[j])
        years_axis(ax, -3, 5, label=False)
        ax.set_ylim(-14, 18)
        letter(ax, k, title)
        if len(series) > 1:
            ax.legend(loc='upper left', handletextpad=.3, borderaxespad=.1, **CLEAN)
    fig.supxlabel('Years since the station opened', fontsize=9, y=.0)
    fig.supylabel('Difference (percent)', fontsize=9, x=.05)
    return save(fig, 'figA2_other_paths')


def planned_lines():
    from common import IN_SAMPLE, NEW, city
    from inputs import distance_to_segments
    routes = pd.read_csv(s.DATA / 'planned_lines.csv')
    pieces = routes[['x0', 'y0', 'x1', 'y1']].values.astype(float)
    g, on = NEW[s.R_MAIN], distance_to_segments(city.xy, pieces).min(1) <= s.R_MAIN
    value = np.full(city.n, 3)
    value[(g > 0) & IN_SAMPLE] = 0
    value[np.isnan(g) & on & IN_SAMPLE] = 1
    value[np.isnan(g) & ~on & IN_SAMPLE] = 2
    colours = ['#9DB7D1', '#E3B566', '#F6EBD3', '#F4F4F4']
    fig, ax = plt.subplots(figsize=(WIDTH, 4.3))
    grid = base_map(ax, value, colours)
    network(ax, old='#8C8C8C', new=BLUE)
    ax.add_collection(LineCollection([[(a, b), (c, d)] for a, b, c, d in pieces], colors=PLUM, linewidths=1.3, zorder=7))
    frame(ax, grid)
    for number, (x, y) in {8: (538950, 3943950), 9: (544950, 3948400), 10: (520700, 3957850), 11: (522250, 3946850)}.items():
        ax.text(x, y, str(number), ha='center', va='center', fontsize=8, color=PLUM, fontweight='bold', zorder=9,
                bbox=dict(boxstyle='circle,pad=.22', fc='white', ec=PLUM, lw=.7))
    keys = [Patch(fc=colours[0], ec='none', label='Served by a new station'), Patch(fc=colours[1], ec='none', label='Never served, on a planned line'),
            Patch(fc=colours[2], ec='none', label='Never served, elsewhere')]
    fig.legend(handles=keys, loc='upper left', bbox_to_anchor=(.14, .115), alignment='left', handlelength=1.2)
    keys = [Line2D([], [], color=PLUM, lw=1.3, label='Planned Lines 8 to 11'),
            Line2D([], [], marker='o', ms=4, mfc=BLUE, mec='white', color=BLUE, lw=1, label='New stations, 2015 to 2024'),
            Line2D([], [], marker='o', ms=4, mfc='white', mec='#8C8C8C', color='#8C8C8C', lw=.8, label='Stations and lines before 2015')]
    fig.legend(handles=keys, loc='upper left', bbox_to_anchor=(.52, .115), alignment='left', handlelength=1.6)
    return save(fig, 'figA4_planned_lines')


def moved_networks():
    t, q = read('moved_networks'), read('moved_networks_summary')
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.6), sharey=True, gridspec_kw=dict(wspace=.08))
    for ax, k, radius in zip(axes, 'ab', (s.R_MAIN, s.R_WIDE)):
        v = t[(t.radius == radius) & (t.outcome == 'still filing')]
        real = q[(q.radius == radius) & (q.outcome == 'still filing')].iloc[0]
        ax.hist(v.estimate / v.se, bins=np.arange(-5, 5.3, .3), color='#C9CED6', edgecolor='white', lw=.4)
        ax.axvline(real.t, color=BLUE, lw=1.6)
        ax.text(real.t + .12, .95, f'Real\nnetwork\n{real.t:.1f}', transform=ax.get_xaxis_transform(), color=BLUE, va='top', fontsize=8)
        ax.set_xlim(-5, 5.6)
        ax.set_xlabel('Estimate divided by its standard error')
        letter(ax, k, f'Station within {radius / 1000:g} km')
    axes[0].set_ylabel('Moved networks')
    return save(fig, 'figA3_moved_networks')


ALL = (map_of_openings, raw_shares, main_path, robustness, instrument, night_lights, filers, other_paths, moved_networks, planned_lines)

if __name__ == '__main__':
    for draw in ALL:
        try:
            plt.close(draw())
        except FileNotFoundError as missing:                       # the map of the sample needs the confidential panels
            print(f'{draw.__name__} left out, {missing.filename} is not here')
