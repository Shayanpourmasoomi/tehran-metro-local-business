"""Registered companies, and all businesses together.  Openings from 2018 on."""
import numpy as np
import pandas as pd

import settings as s
from common import (IN_SAMPLE, IN_SAMPLE_ALL, IN_SAMPLE_COMPANY, LINE, NEW, REAL, YEARS_COMPANY, city, companies, everyone,
                    individuals, path_rows, save)
from estimators import early_openings, event_study, nearest, straight_line_iv
from inputs import bands, on_line, shift_segments

office = pd.read_csv(s.PANELS / 'tax_office.csv').set_index('grid_id').office_companies.reindex(city.id).fillna(-1).astype(int).values
late = individuals.log()
groups = (('individuals', late, IN_SAMPLE), ('companies', companies.log(), IN_SAMPLE_COMPANY),
          ('all businesses', everyone.log(), IN_SAMPLE_ALL))
rows, paths = [], []
for r, g in NEW.items():
    for name, y, keep in groups:
        o = event_study(y, g, city, keep, YEARS_COMPANY)
        rows.append(o.row(radius=r, who=name, method='comparison', version='Same district and year'))
        paths += path_rows(o, f'{name} {r}')
        iv = straight_line_iv(y, REAL[r], LINE[r], city, keep, YEARS_COMPANY)
        rng = np.random.default_rng(2027)
        moved = np.array([straight_line_iv(y, REAL[r], on_line(city, r, segments=shift_segments(city, rng)), city, keep,
                                           YEARS_COMPANY, draws=1, only_reduced_form=True).est for _ in range(500)])
        chance = (np.sum(np.abs(moved - moved.mean()) >= abs(iv.info['reduced'] - moved.mean())) + 1) / (len(moved) + 1)
        rows.append(iv.row(radius=r, who=name, method='instrument', version='Same district and year', shifted_p=chance))
    y, keep = companies.log(), IN_SAMPLE_COMPANY
    more = [('Not closed for good', event_study(companies.log('open'), g, city, keep, YEARS_COMPANY)),
            ('Number of companies', event_study(companies.total(), g, city, keep, YEARS_COMPANY)),
            ('Same tax office', event_study(y, g, city, keep, YEARS_COMPANY, group=office)),
            ('Same distance to the centre', event_study(y, g, city, keep, YEARS_COMPANY, group=bands(city.km, 10))),
            ('Same district and size class', event_study(y, g, city, keep, YEARS_COMPANY, group=city.district * 10 + np.digitize(
                companies.filers[:, 0], [20, 50, 100])))]
    more += [(f'{k} nearest never served cells', nearest(y, g, city, keep, YEARS_COMPANY, k)) for k in (10, 20, 40)]
    rows += [o.row(radius=r, who='companies', method='comparison', version=name) for name, o in more]
    for shift in (1, 2):
        early, real = early_openings(y, g, city, keep, YEARS_COMPANY, shift)
        rows.append(early.row(radius=r, who='companies', method='comparison', version=f'Opening dated {shift} years too early'))
print(save(rows, 'companies')[['radius', 'who', 'method', 'version', 'estimate', 'se', 'p', 'pre_p', 'treated', 'on_line', 'F',
                               'shifted_p']].round(3).to_string())
save(paths, 'paths_companies')
