"""The main estimate with other comparison cells, other stations and other controls."""
import numpy as np
import pandas as pd

import settings as s
from common import IN_SAMPLE, NEW, YEARS, city, individuals, save
from estimators import doubly_robust, event_study, nearest
from inputs import bands, served

staying, rows = individuals.log(), []
filers = individuals.filers[:, 0]
light = pd.read_csv(s.DATA / 'night_lights.csv')
start = np.log(light[light.year.isin([2013, 2014])].groupby('grid_id').light_noaa.mean().reindex(city.id).values)
office = pd.read_csv(s.PANELS / 'tax_office.csv').set_index('grid_id').office.reindex(city.id).fillna(-1).astype(int).values
c = city.cells
controls = np.c_[start, city.km, np.log1p(c.people_landscan_2015.values), c.ndvi_2013_14.values, np.log1p(filers)]


def add(r, block, name, o):
    rows.append(o.row(radius=r, block=block, version=name))


for r, g in NEW.items():
    run = lambda g_=g, **k: event_study(staying, g_, city, IN_SAMPLE, YEARS, **k)
    add(r, 'baseline', 'Same district and year', run())
    for years in ((3, 'Average of years 0 to 3'), (8, 'Average of years 0 to 8')):
        add(r, 'window', years[1], run(after=years[0]))
    # other comparison cells
    size = np.digitize(filers, [20, 50, 100])
    in_treated = IN_SAMPLE & (g > 0)
    cut = np.quantile(start[IN_SAMPLE & ~(g == -1)], [.2, .4, .6, .8])
    add(r, 'comparison', 'Same district and size class', run(group=city.district * 10 + size))
    add(r, 'comparison', 'Same district, equally bright before', run(group=city.district * 10 + np.digitize(start, cut)))
    add(r, 'comparison', 'Same tax office', run(group=office))
    # the same comparison for the served cells of the main estimate only
    enough = np.bincount(city.district[IN_SAMPLE & np.isnan(g)], minlength=city.district.max() + 1) >= s.MIN_CONTROLS
    add(r, 'comparison', 'Same tax office, served cells of the baseline', run(np.where((g > 0) & ~enough[city.district], -1.0, g), group=office))
    add(r, 'comparison', 'Same distance to the centre', run(group=bands(city.km, 10)))
    for k in (10, 20, 40):
        add(r, 'comparison', f'{k} nearest never served cells', nearest(staying, g, city, IN_SAMPLE, YEARS, k))
    add(r, 'comparison', 'Never served cells more than 2 km away', run(served(city, r, clear=2000)))
    add(r, 'controls', 'Starting conditions as controls', doubly_robust(staying, g, city, IN_SAMPLE, YEARS, controls))
    # leaving out stations
    for line in (3, 4, 6, 7):                # the lines with new stations in the city
        add(r, 'line', f'Without Line {line}', run(served(city, r, drop=[line])))
    for line in (3, 6, 7):
        add(r, 'line only', f'Line {line} only', run(served(city, r, only=[line])))
    for year in range(2015, 2025):
        add(r, 'opening year', f'Without stations opened in {year}', run(np.where(g == year, -1.0, g)))
print(save(rows, 'robustness')[['radius', 'block', 'version', 'estimate', 'se', 'pre_p', 'treated']].round(2).to_string())
