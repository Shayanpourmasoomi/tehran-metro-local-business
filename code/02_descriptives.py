"""Starting conditions, the network, the number of filers and the raw share still filing."""
import numpy as np
import pandas as pd

import settings as s
from common import IN_SAMPLE, NEW, city, companies, individuals, save
from inputs import LEFT_OUT

light = pd.read_csv(s.DATA / 'night_lights.csv')
start = light[light.year.isin([2013, 2014])].groupby('grid_id').light_noaa.mean().reindex(city.id).values
c = city.cells
filers = individuals.filers[:, 0]
variables = [('Individual businesses on file, 1392', filers),
             ('Log individual businesses, 1392', np.log(np.maximum(filers, 1))),
             ('Companies on file, 1396', companies.filers[:, 0]),
             ('Night light, 2013 to 2014', start),
             ('Population of the cell, 2015', c.people_landscan_2015.values),
             ('Built up share of the cell, 2015', c.built_share_2015.values),
             ('Vegetation index, 2013 to 2014', c.ndvi_2013_14.values),
             ('Distance to Imam Khomeini Square (km)', city.km),
             ('Distance to the nearest station before 2015 (km)', city.to_old / 1000)]


def within_district(x, treated, never):
    """Served minus never served, comparing cells of the same district; errors by station catchment."""
    use = np.where(treated | never)[0]
    d = pd.get_dummies(city.district[use]).values.astype(float)
    design = np.c_[treated[use].astype(float), d]
    inverse = np.linalg.pinv(design.T @ design)
    b = inverse @ design.T @ x[use]
    score = design * (x[use] - design @ b)[:, None]
    sums = np.stack([score[city.catchment[use] == k].sum(0) for k in np.unique(city.catchment[use])])
    n = len(sums)
    v = inverse @ (sums.T @ sums) @ inverse * n / (n - 1)
    return b[0], np.sqrt(v[0, 0])


rows = []
for r, g in NEW.items():
    treated = IN_SAMPLE & (g > 0)
    never = IN_SAMPLE & np.isnan(g)
    for name, x in variables:
        a, b = x[treated], x[never]
        gap, error = within_district(x, treated, never)
        rows.append(dict(radius=r, variable=name, served=a.mean(), never=b.mean(),
                         standardised=(a.mean() - b.mean()) / np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2),
                         within=gap, within_se=error, n_served=len(a), n_never=len(b)))
save(rows, 'balance')

# the network and the number of filers
st = city.stations[city.stations.in_city == 1]            # stations outside the city are not counted
save([dict(year=y, before_2015=int(st.old.sum()), new=int(((st.old == 0) & (st.year_in_operation <= y)).sum()))
      for y in range(2014, 2026)], 'network')
save([dict(tax_year=int(y), individuals=int(individuals.filers[:, j].sum()),
           companies=int(companies.filers[:, y - s.FIRST_COMPANY].sum()) if y >= s.FIRST_COMPANY else np.nan)
      for j, y in enumerate(individuals.years)], 'filers_by_year')
# share of the filers of one year that file again in the next; the returns of 1399 come from a new system
save([dict(tax_year=int(y), file_again=100 * individuals.number(int(y), 'filing')[:, j + 1].sum() / individuals.number(int(y), 'filing')[:, j].sum())
      for j, y in enumerate(individuals.years[:-1])], 'filing_again')
j = 1399 - s.FIRST
save([dict(district=k, growth=100 * (individuals.filers[city.district == k, j + 1].sum()
                                     / individuals.filers[city.district == k, j].sum() - 1)) for k in range(1, 23)],
     'registration_campaign')

# raw share of the businesses on file before the opening that still file
rows = []
for r, g in NEW.items():
    treated, never = IN_SAMPLE & (g > 0), IN_SAMPLE & np.isnan(g)
    for e in range(0, 10):
        top, n = np.zeros(2), 0
        cells = 0
        for year in np.unique(g[treated]).astype(int):
            b = year - s.TO_CALENDAR - 1
            if b < s.FIRST or b + 1 + e > s.LAST:
                continue
            here = treated & (g == year)
            still = individuals.number(b)
            share = [still[w, b + 1 + e - s.FIRST].sum() / still[w, b - s.FIRST].sum() for w in (here, never)]
            top += np.array(share) * here.sum()
            cells += here.sum()
        rows.append(dict(radius=r, year=e, served=100 * top[0] / cells, never=100 * top[1] / cells, cells=int(cells)))
save(rows, 'raw_share_still_filing')

# businesses on file per served cell in the year before opening
rows = []
for r, g in NEW.items():
    treated = np.where(IN_SAMPLE & (g > 0) & (g - s.TO_CALENDAR <= s.LAST))[0]
    n = np.array([individuals.filers[i, int(g[i]) - s.TO_CALENDAR - 1 - s.FIRST] for i in treated])
    rows.append(dict(radius=r, served_cells=len(treated), mean=n.mean(), median=np.median(n), total=n.sum(),
                     cells_total=city.n, in_sample=int(IN_SAMPLE.sum()), left_out=int((IN_SAMPLE & (g == LEFT_OUT)).sum()),
                     never=int((IN_SAMPLE & np.isnan(g)).sum())))
print(save(rows, 'served_cells').to_string())
