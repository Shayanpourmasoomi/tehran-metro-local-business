"""Night light around the same stations, from two satellite products."""
import numpy as np
import pandas as pd

import settings as s
from common import IN_SAMPLE, LINE, NEW, REAL, YEARS, city, individuals, path_rows, save
from estimators import doubly_robust, draw_weights, event_study, straight_line_iv
from inputs import LEFT_OUT, fixed, served

light = pd.read_csv(s.DATA / 'night_lights.csv')
light = light[light.year <= 2024]
table = {k: light.pivot(index='grid_id', columns='year', values=f'light_{k}').reindex(city.id) for k in ('noaa', 'nasa')}
LOG = {k: fixed(100 * np.log(v.values), 1392) for k, v in table.items()}            # 2013 = tax year 1392
START = {k: np.log(v[[2013, 2014]].mean(axis=1).values) for k, v in table.items()}
EVERY = np.ones(city.n, bool)
c = city.cells


def equally_bright(start, sample, g):
    """District x fifth of the light in 2013 and 2014, with the fifths taken over the cells compared."""
    cut = np.quantile(start[sample & (g != LEFT_OUT)], [.2, .4, .6, .8])
    return city.district * 10 + np.digitize(start, cut)


rows, paths = [], []
for r in NEW:
    # light is seen everywhere, so all cells enter; never served = no station within r metres
    g = served(city, r, clear=None)
    for product in ('noaa', 'nasa'):
        y, x = LOG[product], START[product]
        fifths = equally_bright(x, EVERY, g)
        controls = np.c_[x, city.km, np.log1p(c.people_landscan_2015.values), c.ndvi_2013_14.values]
        for name, group in (('Same district', None), ('Same district, equally bright', fifths)):
            o = event_study(y, g, city, EVERY, YEARS, group=group)
            rows.append(o.row(radius=r, cells_used='all', series=product, version=name))
            paths += path_rows(o, f'{product} {name} {r}')
        rows.append(doubly_robust(y, g, city, EVERY, YEARS, controls).row(
            radius=r, cells_used='all', series=product, version='Same district, starting conditions as controls'))
        on = np.where((REAL[r] != LEFT_OUT) & (city.to_anchor > 1000), LINE[r], LEFT_OUT)
        rows.append(straight_line_iv(y, REAL[r], LINE[r], city, EVERY, YEARS).row(
            radius=r, cells_used='all', series=product, version='Straight line instrument',
            pre_p=event_study(y, on, city, EVERY, YEARS).info['pre_p']))
        for name, part in (('Centre (within 11 km)', city.km <= 11), ('Periphery', city.km > 11)):
            for label, group in (('Same district', None), ('Same district, equally bright', fifths)):
                rows.append(event_study(y, g, city, part, YEARS, group=group).row(
                    radius=r, cells_used=name, series=product, version=label))
    # never served cells as in the tax results, without a station within 1.5 km
    g = served(city, r)
    for product in ('noaa', 'nasa'):
        for name, group in (('Same district', None), ('Same district, equally bright', equally_bright(START[product], EVERY, g))):
            rows.append(event_study(LOG[product], g, city, EVERY, YEARS, group=group).row(
                radius=r, cells_used='all, no station within 1.5 km', series=product, version=name))
    # businesses and light on the same cells with the same comparison
    g = NEW[r]
    for name, group in (('Same district', None), ('Same district, equally bright', equally_bright(START['noaa'], IN_SAMPLE, g))):
        for product, y in (('businesses', individuals.log()), ('noaa', LOG['noaa']), ('nasa', LOG['nasa'])):
            o = event_study(y, g, city, IN_SAMPLE, YEARS, group=group)
            rows.append(o.row(radius=r, cells_used='tax sample', series=product, version=name))
            paths += path_rows(o, f'same cells {product} {name} {r}')
print(save(rows, 'night_lights')[['radius', 'cells_used', 'series', 'version', 'estimate', 'se', 'p', 'pre_p', 'treated']].round(3).to_string())
save(paths, 'paths_night_lights')

# does light move with the number of businesses inside the city?
steady = (individuals.filers >= s.MIN_BUSINESSES).all(1)
n = np.log(individuals.filers[steady])
district, station = city.district[steady], city.catchment[steady]


def net(m):
    """Minus the mean of the district in the same year."""
    out = np.empty_like(m)
    for k in np.unique(district):
        out[district == k] = m[district == k] - m[district == k].mean(0)
    return out


def slope(x, y):
    x, y = net(x), net(y)
    b = (x * y).sum() / (x * x).sum()
    score = (x * (y - b * x)).sum(1)
    sums = np.array([score[station == k].sum() for k in np.unique(station)])
    return b, np.sqrt((sums ** 2).sum() * len(sums) / (len(sums) - 1)) / (x * x).sum()


rows = []
for product, v in table.items():
    y = np.log(v.values[steady])
    for name, a, b in (('Between places', n, y), ('Over time in one place', n - n.mean(1, keepdims=True), y - y.mean(1, keepdims=True)),
                       ('Change over three years', n[:, 3:] - n[:, :-3], y[:, 3:] - y[:, :-3])):
        k, error = slope(a, b)
        rows.append(dict(series=product, version=name, percent_light_per_10_percent_businesses=100 * (1.1 ** k - 1),
                         se=100 * np.log(1.1) * error, cells=int(steady.sum())))
print(save(rows, 'light_and_businesses').round(3).to_string())
