"""Small and larger businesses, and different parts of the city."""
import numpy as np

import settings as s
from common import IN_SAMPLE, LINE, NEW, REAL, YEARS, city, individuals, path_rows, save
from estimators import event_study, straight_line_iv
from inputs import LEFT_OUT

rows, paths, both = [], [], []
small, large = individuals.log('small'), individuals.log('vat')
enough = {k: individuals.counts[k][0][:, 0] >= s.MIN_BUSINESSES for k in ('small', 'vat')}
median = np.median(individuals.filers[IN_SAMPLE & (NEW[s.R_MAIN] != LEFT_OUT), 0])
SPLITS = (('Not registered for VAT', 'Registered for VAT', None),
          ('Centre (within 11 km)', 'Periphery', city.km <= 11),
          ('1 to 2.5 km from the earlier network', 'More than 2.5 km', city.to_old <= 2500),
          ('Fewer businesses than the median cell', 'More businesses', individuals.filers[:, 0] <= median))
for r, g in NEW.items():
    # how the split by distance to the earlier network overlaps with center and periphery, all served cells
    for near in (True, False):
        for middle in (True, False):
            both.append(dict(radius=r, near_earlier_network=near, centre=middle, served=int((
                IN_SAMPLE & (g > 0) & ((city.to_old <= 2500) == near) & ((city.km <= 11) == middle)).sum())))
    for a, b, part in SPLITS:
        if part is None:
            pair = [(a, small, IN_SAMPLE & enough['small']), (b, large, IN_SAMPLE & enough['vat'])]
        else:
            pair = [(a, individuals.log(), IN_SAMPLE & part), (b, individuals.log(), IN_SAMPLE & ~part)]
        did = [event_study(y, g, city, keep, YEARS, seed=33) for _, y, keep in pair]
        for (name, _, _), o in zip(pair, did):
            rows.append(o.row(radius=r, split=f'{a} / {b}', part=name, method='comparison'))
            paths += path_rows(o, f'{name} {r}')
        # the difference treats the two parts as independent
        gap = did[0].est - did[1].est
        error = np.sqrt(did[0].se ** 2 + did[1].se ** 2)
        rows.append(dict(radius=r, split=f'{a} / {b}', part='Difference', method='comparison', estimate=gap, se=error))
        for name, y, keep in pair:
            try:
                rows.append(straight_line_iv(y, REAL[r], LINE[r], city, keep, YEARS).row(
                    radius=r, split=f'{a} / {b}', part=name, method='instrument'))
            except (IndexError, ValueError):
                pass
print(save(rows, 'who_gains')[['radius', 'part', 'method', 'estimate', 'se', 'pre_p', 'treated', 'on_line']].round(2).to_string())
save(paths, 'paths_parts')
print(save(both, 'near_and_centre').to_string())
