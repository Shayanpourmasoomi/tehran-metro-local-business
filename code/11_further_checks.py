"""Further checks: distance in rings, other years and dates, errors by municipal district, and
what is left of the effect when the differences before the opening run on after it."""
import numpy as np
import pandas as pd

import settings as s
from common import IN_SAMPLE, NEW, YEARS, city, individuals, save
from estimators import BOTH, Draws, event_study
from inputs import LEFT_OUT, served

staying = individuals.log()
FAR = 2000                                    # comparison cells of the rings have no station within 2 km


def ring(inner, outer):
    """Opening year for cells whose nearest station lies between `inner` and `outer` metres away."""
    d = city.to_station
    first = np.where((d > inner) & (d <= outer) & ~city.old, city.year, np.inf).min(1)
    g = np.where(np.isinf(first), np.nan, first)
    g[np.isnan(g) & (d.min(1) <= FAR)] = LEFT_OUT
    g[(d <= inner).any(1) | ((d <= max(outer, s.R_MAIN)) & city.old).any(1) | (g > 2024)] = LEFT_OUT
    return g


print(save([event_study(staying, ring(a, b), city, IN_SAMPLE, YEARS).row(inner=a, outer=b)
            for a, b in ((0, 500), (500, 1000), (1000, 1500), (1500, 2000))], 'rings')[
    ['inner', 'outer', 'estimate', 'se', 'p', 'pre_p', 'treated', 'cells']].round(3).to_string())

# stations of Line 7 that ran for a few months in 2017 before the line closed
opened = pd.to_datetime(city.stations.first_opening)
twice = (city.stations.first_opening.notna() & (city.stations.first_opening != city.stations.in_operation_from)).values
first_year = np.where(twice, opened.dt.year, city.year)

rows = []
for r, g in NEW.items():
    add = lambda block, name, o: rows.append(o.row(radius=r, block=block, version=name))
    main = event_study(staying, g, city, IN_SAMPLE, YEARS)
    add('years and dates', 'Baseline', main)
    for last in (1399, 1398):                 # before the campaign of 1400, and within one system of returns
        add('years and dates', f'Returns up to {last}', event_study(staying, g, city, IN_SAMPLE, (s.FIRST, last)))
    add('years and dates', 'Line 7 dated by its first opening', event_study(staying, served(city, r, years=first_year), city, IN_SAMPLE, YEARS))
    near = (city.to_station[:, twice] <= r).any(1)
    add('years and dates', 'Without the places near these stations', event_study(staying, np.where(near, LEFT_OUT, g), city, IN_SAMPLE, YEARS))
    add('errors', 'Clustered by municipal district', event_study(staying, g, city, IN_SAMPLE, YEARS, catchment=city.district, clusters=('station',)))
    # the mean yearly difference of the last years before the opening, carried on through years 0 to 5
    for k in (3, 5):
        yearly = Draws({h: np.mean([main.paths[h][-j] for j in range(1, k + 1)], 0) for h in BOTH})
        reach = np.mean([e + 1 for e in range(s.AFTER + 1)])
        rest = Draws({h: main.d[h] - reach * yearly.d[h] for h in BOTH})
        add('before', f'Yearly difference, last {k} years', yearly)
        add('before', f'Effect if it runs on, last {k} years', rest)
print(int(twice.sum()), list(city.stations.station[twice]))
print(save(rows, 'further_checks')[['radius', 'block', 'version', 'estimate', 'se', 'p', 'pre_p', 'treated']].round(3).to_string())
