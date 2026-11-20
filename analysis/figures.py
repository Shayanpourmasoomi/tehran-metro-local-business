"""Publication figures (maps and charts) for the thesis / paper. Every figure is saved as PNG (300 dpi) and PDF in figures/.
Reads only the inputs and the result files produced by the earlier sections of the notebook."""
import os, json, warnings
import numpy as np, pandas as pd, geopandas as gpd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Circle
from shapely.geometry import LineString, Point
warnings.filterwarnings('ignore')
from cut import CUT
from segments import SEG, PL

OUT = 'figures'; os.makedirs(OUT, exist_ok=True)
# ---- style: recessive chrome, thin marks, validated categorical slots (blue, orange, aqua), one-hue sequential ramp
INK, INK2, MUTED, GRID, AXIS, SURF = '#0b0b0b', '#52514e', '#898781', '#e1e0d9', '#c3c2b7', '#ffffff'
BLUE, ORANGE, AQUA = '#2a78d6', '#eb6834', '#1baf7a'
SEQ = LinearSegmentedColormap.from_list('seq', ['#eef4fc', '#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#256abf', '#184f95', '#0d366b'])
SEQ_O = LinearSegmentedColormap.from_list('seq_o', ['#fdf1ea', '#f9d3bf', '#f4ac8a', '#eb6834', '#c44d1d', '#8f3510'])
DIV = LinearSegmentedColormap.from_list('div', ['#104281', '#3987e5', '#9ec5f4', '#f0efec', '#f4a3a2', '#e34948', '#9e1f1f'])
LINEC = {1: '#E0001F', 2: '#2F4389', 3: '#5BB8E8', 4: '#E9C400', 5: '#007E46', 6: '#EF639F', 7: '#7F0B74'}   # official line colours
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.edgecolor': AXIS, 'axes.labelcolor': INK2,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.titlesize': 10, 'axes.titleweight': 'bold',
                     'axes.titlecolor': INK, 'axes.titlelocation': 'left', 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6, 'axes.axisbelow': True,
                     'legend.frameon': False, 'legend.fontsize': 8, 'figure.dpi': 110, 'savefig.dpi': 300,
                     'savefig.bbox': 'tight', 'savefig.facecolor': SURF})
def save(fig, name):
    for ext in ('png', 'pdf'): fig.savefig(f'{OUT}/{name}.{ext}')
    plt.close(fig); print('saved', name)
def note(fig, text, y=-0.02, ax=None, width=150):
    import textwrap
    text = textwrap.fill(text, width)
    if ax is not None: ax.text(0, -0.02, text, transform=ax.transAxes, ha='left', va='top', fontsize=7.2, color=INK2)
    else: fig.text(0.01, y, text, ha='left', va='top', fontsize=7.2, color=INK2)

# ---- data
g = gpd.read_file('../data/tehran_grid_with_metro_buffers_finall_1.gpkg'); g['grid_id'] = g.grid_id.astype(int)
geo = pd.read_csv('cell_geo_imam.csv'); T = pd.read_csv('treatment_cells_user.csv'); Z = pd.read_csv('iv_straight_cells.csv')
districts = g.dissolve('area').reset_index()
S = pd.read_pickle('../ext/stations_graph.pkl'); SV = pd.read_pickle('stations_v2.pkl').set_index('name')
PS = gpd.GeoSeries(gpd.points_from_xy(S.lon, S.lat), index=S.name, crs=4326).to_crs(g.crs)
m = pd.read_csv('../panel/metro_clean_fixed.csv')
MU = gpd.GeoDataFrame(m, geometry=gpd.points_from_xy(m.lon, m.lat), crs=4326).to_crs(g.crs)
CBD = gpd.GeoSeries([Point(51.419611, 35.685667)], crs=4326).to_crs(g.crs).iloc[0]
ntl = pd.read_csv('../data/tehran_ntl_panel_2013_2025_VCMCFG.csv')[['grid_id', 'year', 'mean']]
tax = pd.read_csv('../panel/tax_cell_year.csv')
xmin, ymin, xmax, ymax = g.total_bounds

def network(ax, lines=None, lw=1.6, alpha=1.0, only_open=True):
    """metro network drawn from the station graph: one segment per adjacent pair on a shared line"""
    done = set()
    for _, r in S.iterrows():
        for nb in r.rel:
            if nb not in PS.index: continue
            key = tuple(sorted((r['name'], nb)))
            if key in done: continue
            done.add(key)
            shared = set(r.lines) & set(S.set_index('name').loc[nb, 'lines'])
            for L in shared:
                if lines is not None and L not in lines: continue
                if only_open and (pd.isna(SV.loc[r['name'], 'open_year']) or pd.isna(SV.loc[nb, 'open_year'])): continue
                a, b = PS[r['name']], PS[nb]
                ax.plot([a.x, b.x], [a.y, b.y], color=LINEC.get(L, MUTED), lw=lw, alpha=alpha, solid_capstyle='round', zorder=4)
def basemap(ax, fill='#f3f3f1'):
    g.plot(ax=ax, color=fill, lw=0, zorder=0)
    districts.boundary.plot(ax=ax, color=AXIS, lw=0.5, zorder=3)
def scalebar(ax, km=5):
    x0, y0 = xmin + 1500, ymin + 1500
    ax.plot([x0, x0 + km * 1000], [y0, y0], color=INK, lw=2, solid_capstyle='butt', zorder=9)
    ax.text(x0 + km * 500, y0 + 500, f'{km} km', ha='center', va='bottom', fontsize=7.5, color=INK, zorder=9)
def mapax(ax, title=None):
    ax.set_xlim(xmin - 500, xmax + 500); ax.set_ylim(ymin - 500, ymax + 500); ax.set_aspect('equal', adjustable='box'); ax.axis('off')
    if title: ax.set_title(title, loc='left')
def cellmap(ax, values, cmap, norm=None, vmin=None, vmax=None):
    d = g.merge(values.rename('v'), left_on='grid_id', right_index=True, how='left')
    if norm is None: norm = plt.Normalize(d.v.min() if vmin is None else vmin, d.v.max() if vmax is None else vmax)
    d[d.v.notna()].plot(ax=ax, column='v', cmap=cmap, norm=norm, lw=0, zorder=1)
    return d

# =========================================================== MAPS
# M1 study area
fig, ax = plt.subplots(figsize=(9.5, 5.2)); basemap(ax)
network(ax)
old = MU[MU.is_old == 1]; new = MU[MU.is_old == 0]
ax.scatter(old.geometry.x, old.geometry.y, s=14, facecolor='white', edgecolor=INK2, lw=0.8, zorder=6)
ax.scatter(new.geometry.x, new.geometry.y, s=22, facecolor=INK, edgecolor='white', lw=0.6, zorder=7)
ax.add_patch(Circle((CBD.x, CBD.y), CUT[1500] * 1000, fill=False, ec=INK2, lw=1, ls=(0, (4, 3)), zorder=5))
ax.scatter([CBD.x], [CBD.y], marker='*', s=140, color=ORANGE, edgecolor='white', lw=0.6, zorder=8)
ax.annotate('Imam Khomeini Sq.', (CBD.x, CBD.y), xytext=(8, -12), textcoords='offset points', fontsize=7.5, color=INK)
ax.annotate(f'{CUT[1500]:.0f} km from the centre:\ncentre | periphery', (CBD.x + CUT[1500] * 1000 * 0.71, CBD.y + CUT[1500] * 1000 * 0.71),
            xytext=(6, 4), textcoords='offset points', fontsize=7, color=INK2)
H = [Line2D([], [], color=LINEC[L], lw=2, label=f'Line {L}') for L in sorted(LINEC)] + \
    [Line2D([], [], marker='o', ls='', mfc='white', mec=INK2, ms=5, label='Station opened before 2015 (77)'),
     Line2D([], [], marker='o', ls='', mfc=INK, mec='white', ms=6, label='New station 2015-2025 (49)'),
     Line2D([], [], marker='*', ls='', color=ORANGE, ms=10, label='City centre')]
ax.legend(handles=H, loc='upper left', bbox_to_anchor=(1.0, 1.0), fontsize=7.5)
scalebar(ax); mapax(ax, 'Tehran metro network and the study grid')
note(fig, 'Grey area: the 2,720 cells of the 500 m grid; thin lines: municipal districts. Dashed circle: 11 km from Imam Khomeini Sq., '
          'the cut between the centre and the periphery used in the heterogeneity results.', ax=ax, width=120)
save(fig, 'map01_study_area')

# M2 treatment cohorts (R = 1,500 m)
t = T[T.R == 1500].set_index('grid_id')
fig, ax = plt.subplots(figsize=(8.5, 5.2)); basemap(ax, fill='#fafaf8')
g[g.grid_id.isin(t.index[t.old_exposed == 1])].plot(ax=ax, color='#d9d8d2', lw=0, zorder=1)
coh = t.g_first.where(t.old_exposed == 0)
years = list(range(2015, 2026)); cm = ListedColormap(SEQ(np.linspace(0.2, 1, len(years)))); nm = BoundaryNorm(np.arange(2014.5, 2026.5), cm.N)
cellmap(ax, coh.dropna(), cm, norm=nm)
network(ax, lw=1.0, alpha=0.9)
sm = plt.cm.ScalarMappable(cmap=cm, norm=nm); cb = fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.01, ticks=years[::2])
cb.set_label('Year the first new station within 1.5 km opened', color=INK2); cb.outline.set_visible(False)
ax.legend(handles=[Patch(fc='#d9d8d2', label='Excluded: old station within 1.5 km'), Patch(fc='#fafaf8', ec=AXIS, label='Control: never treated')],
          loc='upper left', bbox_to_anchor=(0.0, 0.0), ncol=2, fontsize=7.5)
scalebar(ax); mapax(ax, 'Treatment timing of grid cells (R = 1,500 m)')
save(fig, 'map02_treatment_cohorts')

# M3 night lights: level and change
v = ntl.pivot(index='grid_id', columns='year', values='mean').clip(lower=0)
lvl = np.log1p(v[[2013, 2014, 2015]].mean(1)); chg = np.log1p(v[[2023, 2024, 2025]].mean(1)) - lvl
fig, axs = plt.subplots(1, 2, figsize=(11, 3.9))
for ax, val, cmap, lab, ttl, lim in ((axs[0], lvl, SEQ, 'log(1 + radiance), 2013-15', 'a. Night lights, 2013-2015', None),
                                     (axs[1], chg, DIV, 'change in log radiance', 'b. Change, 2013-15 to 2023-25', np.nanpercentile(np.abs(chg), 98))):
    basemap(ax, fill='#fafaf8')
    if lim is None:
        lo_, hi_ = np.nanpercentile(val, [2, 98]); d = cellmap(ax, val, cmap, vmin=lo_, vmax=hi_); sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(lo_, hi_))
    else: d = cellmap(ax, val, cmap, vmin=-lim, vmax=lim); sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(-lim, lim))
    network(ax, lw=0.7, alpha=0.6); cb = fig.colorbar(sm, ax=ax, fraction=0.035, pad=0.01); cb.set_label(lab, color=INK2); cb.outline.set_visible(False)
    mapax(ax, ttl)
scalebar(axs[0]); note(fig, 'VIIRS VCMCFG annual composites, mean radiance per 500 m cell (colour scale clipped at the 2nd and 98th percentiles in panel a). Metro lines shown for reference.', y=0.06, width=190); fig.subplots_adjust(bottom=0.12)
save(fig, 'map03_night_lights')

# M4 tax filers: level and pre-period change
tv = tax.pivot(index='grid_id', columns='year', values='n_filers').fillna(0)
lvl = np.log1p(tv[1392]); chg = (np.log1p(tv[1398]) - np.log1p(tv[1392]))[tv[1392] >= 10]; chg = chg - chg.median()
fig, axs = plt.subplots(1, 2, figsize=(11, 3.9))
basemap(axs[0], fill='#fafaf8'); cellmap(axs[0], lvl[lvl > 0], SEQ)
sm = plt.cm.ScalarMappable(cmap=SEQ, norm=plt.Normalize(0, lvl.max())); cb = fig.colorbar(sm, ax=axs[0], fraction=0.035, pad=0.01)
cb.set_label('log(1 + business filers), 1392 (2013)', color=INK2); cb.outline.set_visible(False)
lim = np.nanpercentile(np.abs(chg), 98); basemap(axs[1], fill='#fafaf8'); cellmap(axs[1], chg, DIV, vmin=-lim, vmax=lim)
sm = plt.cm.ScalarMappable(cmap=DIV, norm=plt.Normalize(-lim, lim)); cb = fig.colorbar(sm, ax=axs[1], fraction=0.035, pad=0.01)
cb.set_label('change in log filers 1392-1398,\nrelative to the city median', color=INK2); cb.outline.set_visible(False)
for ax, ttl in zip(axs, ['a. Business tax filers, 1392', 'b. Relative change before the 1400 wave']):
    network(ax, lw=0.7, alpha=0.6); mapax(ax, ttl)
scalebar(axs[0]); note(fig, 'Counts of business (mashaghel) tax returns geocoded to 500 m cells by 6-digit postcode. Panel b: cells with at least 10 filers in 1392 (estimation sample); red = grew faster than the median cell.', y=0.06, width=190); fig.subplots_adjust(bottom=0.12)
save(fig, 'map04_tax_filers')

# M5 1400 registration jump by municipal district
j = tax.merge(geo[['grid_id', 'area']], on='grid_id').query('year in [1399, 1400]').pivot_table(index='area', columns='year', values='n_filers', aggfunc='sum')
districts['jump'] = districts['area'].map((j[1400] / j[1399] - 1) * 100)
fig, ax = plt.subplots(figsize=(8.5, 5.2))
districts.plot(ax=ax, column='jump', cmap=SEQ_O, edgecolor='white', lw=0.8, zorder=1)
for _, r in districts.iterrows():
    p = r.geometry.representative_point(); ax.text(p.x, p.y, f'{r.jump:.0f}%', ha='center', va='center', fontsize=7,
                                                    color='white' if r.jump > 40 else INK, zorder=3)
sm = plt.cm.ScalarMappable(cmap=SEQ_O, norm=plt.Normalize(districts.jump.min(), districts.jump.max()))
cb = fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.01); cb.set_label('Growth in filers, 1399 to 1400 (%)', color=INK2); cb.outline.set_visible(False)
scalebar(ax); mapax(ax, 'The 1400 administrative registration wave, by municipal district')
note(fig, 'The jump is administrative and uneven across districts, which is why tax outcomes are adjusted by district x year means of control cells.', ax=ax, width=120)
save(fig, 'map05_registration_wave')

# M6 straight-line instrument
P = gpd.GeoSeries(gpd.points_from_xy(SV.lon, SV.lat), index=SV.index, crs=4326).to_crs(g.crs)
fig, ax = plt.subplots(figsize=(9.5, 5.2)); basemap(ax, fill='#fafaf8')
on = Z[(Z.R == 1500) & Z.gZ.notna() & (Z.dist_anchor > 1000)].grid_id
g[g.grid_id.isin(on)].plot(ax=ax, color='#cde2fb', lw=0, zorder=1)
network(ax, lines={3, 6, 7}, lw=1.4, alpha=0.9)
for _, a, b, _ in SEG: ax.plot([P[a].x, P[b].x], [P[a].y, P[b].y], color=INK, lw=1.1, ls=(0, (4, 2)), zorder=6)
for _, a, b, _ in PL: ax.plot([P[a].x, P[b].x], [P[a].y, P[b].y], color=MUTED, lw=1.1, ls=(0, (1, 1.5)), zorder=6)
anc = sorted({a for _, a, _, _ in SEG} | {b for _, _, b, _ in SEG})
for a in anc: ax.add_patch(Circle((P[a].x, P[a].y), 1000, fill=False, ec=INK2, lw=0.6, zorder=6))
ax.scatter([P[a].x for a in anc], [P[a].y for a in anc], marker='s', s=14, color=INK, zorder=7)
H = [Line2D([], [], color=INK, lw=1.2, ls=(0, (4, 2)), label='Straight line between anchors (19 segments)'),
     Line2D([], [], color=MUTED, lw=1.2, ls=(0, (1, 1.5)), label='Planned but unbuilt segments (placebo)'),
     Line2D([], [], marker='s', ls='', color=INK, ms=4, label='Anchor: terminal or interchange (1 km donut)'),
     Patch(fc='#cde2fb', label='Cell within 1.5 km of a straight segment'),
     Line2D([], [], color=LINEC[3], lw=2, label='Actual Lines 3, 6, 7')]
ax.legend(handles=H, loc='upper left', bbox_to_anchor=(1.0, 1.0), fontsize=7.5)
scalebar(ax); mapax(ax, 'The straight-line anchor instrument')
save(fig, 'map06_instrument')

# M7 one segment in detail: Line 3, Shahid Beheshti to Qa'em
from collections import deque
def path(a, b, L):
    q = deque([[a]]); seen = {a}; Sx = S.set_index('name')
    while q:
        p = q.popleft()
        if p[-1] == b: return p
        for n in Sx.loc[p[-1], 'rel']:
            if n in Sx.index and n not in seen and L in Sx.loc[n, 'lines']: seen.add(n); q.append(p + [n])
a, b = 'Shahid Beheshti', "Qa'em"; route = path(a, b, 3); seg = LineString([P[a], P[b]])
dx, dy = P[b].x - P[a].x, P[b].y - P[a].y; L_ = np.hypot(dx, dy); sh = 4000
fake = LineString([(P[a].x - dy / L_ * sh, P[a].y + dx / L_ * sh), (P[b].x - dy / L_ * sh, P[b].y + dx / L_ * sh)])
c = g.geometry.centroid; Dn = np.stack([c.distance(p).values for p in MU[MU.is_old == 0].geometry], 1).min(1)
Do = np.stack([c.distance(p).values for p in MU[MU.is_old == 1].geometry], 1).min(1)
donut = (c.distance(P[a]).values <= 1000) | (c.distance(P[b]).values <= 1000)
treated, excl, onp, fk = (Dn <= 1500) & (Do > 1500), (Do <= 1500) | donut, c.distance(seg).values <= 1500, c.distance(fake).values <= 1500
fig, ax = plt.subplots(figsize=(6.4, 5.6))
g.boundary.plot(ax=ax, color='#ececea', lw=0.3)
g[treated & ~excl].plot(ax=ax, color='#f9d3bf', lw=0); g[excl].plot(ax=ax, color='#ececea', lw=0)
g[onp & ~excl].boundary.plot(ax=ax, color=BLUE, lw=0.8); g[fk & ~excl].boundary.plot(ax=ax, color=MUTED, lw=0.5, ls=':')
for A in (a, b): ax.add_patch(Circle((P[A].x, P[A].y), 1000, fill=False, ec=INK2, lw=0.9, ls='--'))
ax.plot([P[s].x for s in route], [P[s].y for s in route], '-o', color='#c0392b', lw=2, ms=3.5, zorder=5)
ax.plot(*seg.xy, color=BLUE, lw=1.8, ls='--', zorder=6); ax.plot(*fake.xy, color=INK2, lw=1.3, ls=':', zorder=6)
for A, lab, off in ((a, 'Shahid Beheshti (anchor)', (-2600, -1500)), (b, "Qa'em (anchor)", (-3600, 600))):
    ax.plot(P[A].x, P[A].y, 's', color=INK, ms=6, zorder=8); ax.text(P[A].x + off[0], P[A].y + off[1], lab, fontsize=8)
md_ = fake.interpolate(0.5, normalized=True); ax.text(md_.x - 5200, md_.y + 600, 'shifted (placebo) line', fontsize=7.5, color=INK2)
bx0, by0, bx1, by1 = seg.union(fake).buffer(2500).bounds; ax.set_xlim(bx0, bx1); ax.set_ylim(by0, by1); ax.set_aspect('equal', adjustable='box'); ax.axis('off')
H = [Line2D([], [], color='#c0392b', lw=2, marker='o', ms=3.5, label='Actual Line 3 (12 stations)'),
     Line2D([], [], color=BLUE, lw=1.8, ls='--', label=f'Straight line between anchors ({seg.length / 1000:.1f} km)'),
     Patch(fc='white', ec=BLUE, label='Cell on the straight path (within 1.5 km)'),
     Patch(fc='#f9d3bf', label='Cell that received a new station'), Patch(fc='#ececea', label='Excluded: donut or old station')]
ax.legend(handles=H, loc='upper left', bbox_to_anchor=(1.0, 1.0), fontsize=7.5)
ax.set_title('One instrument segment in detail: Line 3, Shahid Beheshti to Qa\'em', loc='left')
note(fig, f'The actual route deviates up to {max(seg.distance(P[s]) for s in route) / 1000:.1f} km from the straight line. '
          'Being on the straight path predicts treatment but is not determined by local growth.', ax=ax, width=110)
save(fig, 'map07_instrument_line3')

# =========================================================== CHARTS
def evplot(ax, df, color, label, off=0.0, band=False):
    df = df.sort_values('e')
    if band:
        ax.fill_between(df.e, df.att - 1.96 * df.se, df.att + 1.96 * df.se, color=color, alpha=0.15, lw=0)
        ax.plot(df.e, df.att, '-o', color=color, lw=2, ms=4.5, label=label, zorder=3)
    else:
        ax.errorbar(df.e + off, df.att, yerr=1.96 * df.se, fmt='o', color=color, ms=4.5, lw=1.2, capsize=0, label=label, zorder=3)
        ax.plot(df.e + off, df.att, '-', color=color, lw=1, alpha=0.6)
def evframe(ax, ylab='Effect (%, log points x 100)'):
    ax.axhline(0, color=AXIS, lw=1); ax.axvline(-0.5, color=MUTED, lw=0.8, ls='--')
    ax.set_xlabel('Years relative to station opening'); ax.set_ylabel(ylab)

# C1 definition (b): firms present before opening
ev = pd.read_csv('nb06_cohort_specific_event.csv'); ev = ev[ev.term.str.startswith('e=')].assign(e=lambda x: x.term.str[2:].astype(int))
pa = pd.read_csv('nb06_cohort_specific_event.csv').set_index(['zone', 'term'])
fig, axs = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
evplot(axs[0], ev[ev.zone == 'all'], BLUE, 'Whole city', band=True); evframe(axs[0])
axs[0].set_title('a. Whole city')
axs[0].text(0.02, 0.96, f"pre-opening avg {pa.loc[('all', 'pre_avg'), 'att']:+.1f} ({pa.loc[('all', 'pre_avg'), 'se']:.1f})\n"
            f"post-opening avg {pa.loc[('all', 'post_avg'), 'att']:+.1f} ({pa.loc[('all', 'post_avg'), 'se']:.1f})",
            transform=axs[0].transAxes, va='top', fontsize=8, color=INK)
evplot(axs[1], ev[ev.zone == 'inner'], BLUE, 'Centre (< 11 km)', off=-0.12); evplot(axs[1], ev[ev.zone == 'outer'], ORANGE, 'Periphery (≥ 11 km)', off=0.12)
evframe(axs[1]); axs[1].set_ylabel(''); axs[1].set_title('b. Centre vs periphery'); axs[1].legend(loc='upper left')
fig.suptitle('Metro stations keep pre-existing businesses filing', x=0.01, ha='left', fontsize=11, fontweight='bold', y=1.03)
note(fig, 'Outcome: log number of firms in the cell that had filed a tax return by the year before the nearest station opened, district x year adjusted, '
          'R = 1,500 m. Callaway-Sant\'Anna with never-treated controls, stacked by cohort; 95% CIs from a multiplier bootstrap clustered by cell.')
save(fig, 'fig01_event_study_present_before_opening')

# C2 event study: night lights, centre vs periphery
es = pd.read_csv('event_studies.csv'); es = es[es.e.between(-6, 8)]
fig, ax = plt.subplots(figsize=(6.2, 3.8))
evplot(ax, es[es.spec == 'NTL_center_R1000'], BLUE, 'Centre (< 11 km)', off=-0.12); evplot(ax, es[es.spec == 'NTL_periphery_R1000'], ORANGE, 'Periphery (≥ 11 km)', off=0.12)
evframe(ax); ax.set_title('Night lights around new stations (R = 1,000 m)'); ax.legend(loc='upper left')
note(fig, 'Callaway-Sant\'Anna event study with never-treated controls (varying base period before opening), log(1 + radiance), unadjusted. '
          'The joint pre-trend test rejects in both zones. 95% CIs.', y=-0.02, width=110)
save(fig, 'fig02_event_study_night_lights')

# C3 centre vs periphery: firms present before opening and night lights, DiD and IV
cs = pd.read_csv('cutoff_sensitivity.csv'); cs = cs[cs.cut == CUT[1500]]
h = pd.read_csv('hetero_center_periphery_10km.csv'); iv = pd.read_csv('iv_cohort_specific_all.csv'); m35 = iv[iv.ri == 'shift 3-5 km (main)'].set_index('zone')
ZN = [('all', 'Whole city', INK2), ('centre', 'Centre (< 11 km)', BLUE), ('periphery', 'Periphery (≥ 11 km)', ORANGE)]
fig, axs = plt.subplots(1, 2, figsize=(11, 3.3), sharey=False)
DES_B = [('DiD post_avg', 'DiD, average of years 0-8'), ('DiD simple', 'DiD, simple ATT'), ('IV simple', 'IV, straight-line anchors')]
for k, (z, lab, colr) in enumerate(ZN):
    for i, (mth, _) in enumerate(DES_B):
        r = cs[(cs.outcome == 'def_b') & (cs.method == mth) & (cs.zone == z)].iloc[0]
        axs[0].errorbar(r.att, -i + 0.22 - 0.22 * k, xerr=1.96 * r.se, fmt='o', color=colr, ms=4.5, lw=1.2, label=lab if i == 0 else None)
axs[0].set_yticks([0, -1, -2]); axs[0].set_yticklabels([d for _, d in DES_B]); axs[0].set_title('a. Firms present before opening (R = 1,500 m)')
DES_N = [('DiD', 'DiD, never-treated control'), ('IV', 'IV, straight-line anchors')]
for k, (z, lab, colr) in enumerate(ZN):
    for i, (mth, _) in enumerate(DES_N):
        r = cs[(cs.outcome == 'NTL') & (cs.method == mth) & (cs.zone == z)].iloc[0]
        if mth == 'IV' and r.fs < 0.35: axs[1].text(-15, -i + 0.22 - 0.22 * k, f'{lab}: weak first stage ({r.fs:.2f}), not shown', fontsize=6.5, color=MUTED, va='center'); continue
        axs[1].errorbar(r.att, -i + 0.22 - 0.22 * k, xerr=1.96 * r.se, fmt='o', color=colr, ms=4.5, lw=1.2)
axs[1].set_yticks([0, -1]); axs[1].set_yticklabels([d for _, d in DES_N]); axs[1].set_ylim(-1.45, 0.45); axs[1].set_title('b. Night lights (R = 1,000 m)')
for ax in axs: ax.axvline(0, color=AXIS, lw=1); ax.grid(axis='y', visible=False); ax.set_xlabel('Effect (%)')
axs[0].legend(loc='lower left', bbox_to_anchor=(0, 1.1), ncol=3); fig.subplots_adjust(wspace=0.75)
note(fig, 'Points: estimates with 95% CIs. Tax outcome district x year adjusted, stacked by cohort. The simple ATT and the IV weight early post-opening years more '
          'than the event-time average, because late cohorts are only observed for 0-2 years.', y=-0.05)
save(fig, 'fig03_centre_periphery')

# C4 robustness: firms present before opening (city, periphery) and night lights (centre, periphery)
rbb = pd.read_csv('robustness_def_b.csv'); rb = pd.read_csv('robustness_10km.csv')
TB = [('baseline', 'Baseline'), ('base_period_g-2', 'Base period g-2'), ('first_full_year', 'First full operating year'), ('half_year_rule', 'Half-year rule'),
      ('donut_R_to_R+1km', 'Donut: drop R to R+1 km'), ('overlap_trim_0.1_0.9', 'Overlap trim [0.1, 0.9]'), ('doubly_robust_covariates', 'Doubly robust, covariates'),
      ('cluster_catchment', 'Cluster: station catchment'), ('cluster_line', 'Cluster: metro line')]
fig, axs = plt.subplots(1, 4, figsize=(13, 3.8), sharey=True)
for ax, (src, key, ttl) in zip(axs, (('b', 'all', 'a. Firms present before\nopening, whole city'), ('b', 'periphery', 'b. Firms present before\nopening, periphery'),
                                      ('n', 'NTL_center_R1000', 'c. Night lights, centre'), ('n', 'NTL_periphery_R1000', 'd. Night lights, periphery'))):
    get = (lambda t: rbb[(rbb.test == t) & (rbb.zone == key)].iloc[0]) if src == 'b' else (lambda t: rb[(rb.test == t) & (rb.spec == key)].iloc[0])
    val = (lambda r: (r.post, r.post_se)) if src == 'b' else (lambda r: (r.att, r.se))
    b0 = val(get('baseline')); ax.axvspan(b0[0] - 1.96 * b0[1], b0[0] + 1.96 * b0[1], color=BLUE, alpha=0.08, lw=0)
    for i, (tst, _) in enumerate(TB):
        a, s = val(get(tst)); ax.errorbar(a, -i, xerr=1.96 * s, fmt='o', color=INK if i == 0 else BLUE, ms=4.5, lw=1.2)
    ax.axvline(0, color=AXIS, lw=1); ax.set_title(ttl, fontsize=9); ax.grid(axis='y', visible=False); ax.set_xlabel('Effect (%)')
axs[0].set_yticks(-np.arange(len(TB))); axs[0].set_yticklabels([l for _, l in TB])
note(fig, 'Panels a-b: average of post-opening event-time effects (e = 0..8), stacked by cohort; panels c-d: simple ATT. Shaded band: baseline 95% CI. '
          'Clustered SEs: wild cluster bootstrap with Webb weights. Doubly robust: Sant\'Anna-Zhao with baseline night lights, distance to centre, population, NDVI and filers in 1392.', y=-0.05)
save(fig, 'fig04_robustness')

# C5 IV: reduced form, first stage, IV; randomisation inference
dr = pd.read_csv('iv_cohort_ri_draws.csv')
fig, axs = plt.subplots(1, 3, figsize=(11, 3.4), gridspec_kw={'width_ratios': [1.1, 1, 1]})
for i, (z, lab) in enumerate((('all', 'Whole city'), ('inner', 'Centre (< 11 km)'), ('outer', 'Periphery (≥ 11 km)'))):
    r = m35.loc[z]
    axs[0].errorbar(r.rf, -i + 0.15, xerr=1.96 * r.rf_se, fmt='o', color=MUTED, ms=4.5, lw=1.2, label='Reduced form' if i == 0 else None)
    axs[0].errorbar(r.wald, -i - 0.15, xerr=1.96 * r.wald_se, fmt='o', color=BLUE, ms=5, lw=1.4, label='IV (Wald-DiD)' if i == 0 else None)
axs[0].set_yticks([0, -1, -2]); axs[0].set_yticklabels([f'{n}\n(first stage {m35.loc[z].fs:.2f})' for z, n in (('all', 'Whole city'), ('inner', 'Centre (< 11 km)'), ('outer', 'Periphery (≥ 11 km)'))], fontsize=8); axs[0].axvline(0, color=AXIS, lw=1)
axs[0].grid(axis='y', visible=False); axs[0].set_xlabel('Effect (%)'); axs[0].set_title('a. IV estimates'); axs[0].legend(loc='lower left', bbox_to_anchor=(0, 1.08), ncol=2)
for ax, (lab, ttl) in zip(axs[1:], (('shift 3-5 km (main)', 'b. Lines shifted 3-5 km'), ('shift 1.5-3 km', 'c. Lines shifted 1.5-3 km'))):
    a = dr[(dr.ri == lab) & (dr.zone == 'all')].rf; act = iv[(iv.ri == lab) & (iv.zone == 'all')].iloc[0]
    ax.hist(a, bins=24, color='#9ec5f4', edgecolor='white', lw=0.6); ax.axvline(act.rf, color=ORANGE, lw=2)
    ax.text(act.rf - 0.1, ax.get_ylim()[1] * 0.97, f'actual {act.rf:+.1f}\np = {act.ri_p:.2f}', color=INK, fontsize=7.5, va='top', ha='right')
    ax.set_title(ttl); ax.set_xlabel('Reduced form with placebo lines (%)'); ax.set_ylabel('Draws' if ax is axs[1] else '')
note(fig, 'Outcome: firms present before each opening, R = 1,500 m. Panels b-c: 200 draws in which every straight segment is shifted '
          'perpendicularly by a random distance (whole city); 39% of cells on 1.5-3 km placebo lines actually received a station (79% on real lines), so panel b is the clean test.', y=-0.05)
save(fig, 'fig05_iv_randomisation_inference')

# C6 distance rings
fig, axs = plt.subplots(1, 3, figsize=(11, 3.2), sharey=False)
labs = ['0-500', '500-1000', '1000-1500', '1500-2000']
for ax, (src, key, ttl, colr) in zip(axs, (('b', 'all', 'a. Firms present, whole city', INK2), ('b', 'periphery', 'b. Firms present, periphery', ORANGE),
                                            ('n', 'n_ntl_center', 'c. Night lights, centre', BLUE))):
    if src == 'b':
        d = pd.concat([rbb[(rbb.test == f'ring_{l}_ctrl>2000') & (rbb.zone == key)] for l in labs]); y, s = d.post, d.post_se
    else:
        d = pd.concat([rb[(rb.test == f'ring_{l}_ctrl>2000') & (rb.spec == key)] for l in labs]); y, s = d.att, d.se
    ax.errorbar(range(4), y, yerr=1.96 * s, fmt='o-', color=colr, ms=5, lw=1.4)
    ax.axhline(0, color=AXIS, lw=1); ax.set_xticks(range(4)); ax.set_xticklabels([l.replace('-', '–') + ' m' for l in labs], fontsize=7.5)
    ax.set_title(ttl, fontsize=9); ax.set_xlabel('Distance from the new station'); ax.set_ylabel('Effect (%)' if ax is axs[0] else '')
note(fig, 'Separate treatment for each distance ring around the first new station; controls are cells farther than 2 km from any new station. '
          'Panels a-b: average of post-opening event-time effects; panel c: simple ATT. 95% CIs.', y=-0.06)
save(fig, 'fig06_distance_rings')

# C8 leave-one-out: firms present before opening
fig, axs = plt.subplots(1, 2, figsize=(10, 4.0), sharey=False)
for ax, (z, ttl) in zip(axs, (('all', 'a. Whole city'), ('periphery', 'b. Periphery (≥ 11 km)'))):
    d = rbb[(rbb.zone == z) & rbb.test.str.startswith('leave_')].copy()
    d['lab'] = d.test.str.replace('leave_line_out_L', 'drop Line ').str.replace('leave_cohort_out_', 'drop cohort ')
    b0 = rbb[(rbb.test == 'baseline') & (rbb.zone == z)].iloc[0]
    ax.axvspan(b0.post - 1.96 * b0.post_se, b0.post + 1.96 * b0.post_se, color=BLUE, alpha=0.08, lw=0); ax.axvline(b0.post, color=BLUE, lw=1)
    ax.errorbar(d.post, -np.arange(len(d)), xerr=1.96 * d.post_se, fmt='o', color=INK2, ms=4, lw=1.1)
    ax.set_yticks(-np.arange(len(d))); ax.set_yticklabels(d.lab, fontsize=7.5); ax.axvline(0, color=AXIS, lw=1)
    ax.grid(axis='y', visible=False); ax.set_title(ttl, fontsize=9); ax.set_xlabel('Effect (%), average of years 0-8')
note(fig, 'Firms present before each opening. Each row drops the cells first treated by one metro line or one opening cohort (controls kept; cohorts with fewer than 5 cells not shown). '
          'Blue line and band: baseline estimate and 95% CI.', y=-0.03)
save(fig, 'fig08_leave_one_out')

# C9 descriptives: filers by year and raw trends
yr = tax.groupby('year').n_filers.sum(); rt = pd.read_csv('raw_trends.csv')
fig, axs = plt.subplots(1, 2, figsize=(10, 3.4))
axs[0].bar(yr.index, yr.values / 1000, color=[ORANGE if y >= 1400 else '#9ec5f4' for y in yr.index], width=0.75)
axs[0].set_xticks(yr.index); axs[0].set_xticklabels(yr.index, rotation=90, fontsize=7.5); axs[0].set_ylabel('Business filers (thousands)')
axs[0].set_title('a. Filers in the grid by year'); axs[0].grid(axis='x', visible=False)
axs[0].legend(handles=[Patch(fc=ORANGE, label='Administrative registration wave (1400+)')], loc='upper left')
GRP = [('never treated', MUTED), ('opened 2015-16', BLUE), ('opened 2017-19', AQUA), ('opened 2020-25', ORANGE)]
for grp, colr in GRP:
    d = rt[(rt.outcome == 'n_ntl') & (rt.group == grp)]; axs[1].plot(d.yg, d['mean'], '-o', color=colr, lw=1.6, ms=3.5, label=grp.capitalize())
axs[1].set_xlabel('Year'); axs[1].set_ylabel('Mean log(1 + radiance)'); axs[1].set_title('b. Night lights by treatment cohort (R = 1,000 m)'); axs[1].legend(loc='lower right')
save(fig, 'fig09_descriptives')

# C10 HonestDiD (official R package results for the whole city)
if not os.path.exists('honestdid_results.csv'): print('honestdid_results.csv not found: run the R cell of section 14 first; fig10 skipped')
else:
  B_ = pd.read_csv('honest_beta_all.csv'); hd = pd.read_csv('honestdid_results.csv'); hd = hd[(hd.zone == 'all') & (hd.target == 'avg_0_6')]
  fig, axs = plt.subplots(1, 3, figsize=(13, 3.6))
  d = pd.concat([B_, pd.DataFrame({'e': [-1], 'beta': [0.0], 'se': [0.0]})]).sort_values('e')
  axs[0].errorbar(d.e, d.beta, yerr=1.96 * d.se, fmt='o', color=BLUE, ms=4.5, lw=1.2); axs[0].plot(d.e, d.beta, color=BLUE, lw=1, alpha=0.6)
  evframe(axs[0]); axs[0].set_title('a. Event study, fixed base year (e = -1)')
  def sens(ax, dd, o, xlab, ttl):
      dd = dd.sort_values('param')
      ax.fill_between(dd.param, dd.lb, dd.ub, color=BLUE, alpha=0.18, lw=0, label='Robust 95% CI')
      ax.plot(dd.param, dd.lb, color=BLUE, lw=1.2); ax.plot(dd.param, dd.ub, color=BLUE, lw=1.2)
      ax.errorbar([dd.param.min() - 0.04 * (dd.param.max() - dd.param.min())], [(o.lb + o.ub) / 2], yerr=[[(o.ub - o.lb) / 2]], fmt='o', color=INK, ms=4, lw=1.4, label='Original 95% CI')
      bd = dd[dd.lb > 0].param.max()
      if bd == bd: ax.axvline(bd, color=ORANGE, lw=1, ls='--'); ax.text(bd, ax.get_ylim()[1], f' breakdown {bd:.1f}', color=INK, fontsize=7.5, va='top')
      ax.axhline(0, color=AXIS, lw=1); ax.set_xlabel(xlab); ax.set_ylabel('Average effect, years 0-6 (%)'); ax.set_title(ttl); ax.legend(loc='lower left')
  o = hd[hd.restriction == 'original'].iloc[0]
  sens(axs[1], hd[hd.restriction == 'relative_magnitudes'], o, 'M-bar (relative magnitudes)', 'b. HonestDiD: relative magnitudes')
  sens(axs[2], hd[hd.restriction == 'smoothness'], o, 'M (smoothness, % per year)', 'c. HonestDiD: smoothness')
  note(fig, 'Firms present before each opening, whole city, R = 1,500 m. HonestDiD R package (Rambachan & Roth 2023). Relative magnitudes: post-opening deviations from '
            'parallel trends may be up to M-bar times the largest pre-opening deviation. Smoothness: the deviation may change slope by up to M per year. '
            'Breakdown: largest value at which the 95% CI excludes zero.', y=-0.05)
  save(fig, 'fig10_honestdid')
print('all figures in', os.path.abspath(OUT))
