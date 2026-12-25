"""Do businesses that were there before the opening still file afterwards?"""
import numpy as np

import settings as s
from common import (IN_SAMPLE, NEW, YEARS, city, individuals, path_rows, save)
from estimators import early_openings, event_study

staying, rows, paths = individuals.log(), [], []
for r, g in NEW.items():
    main = event_study(staying, g, city, IN_SAMPLE, YEARS)
    rows.append(main.row(radius=r, outcome='still filing', years='0 to 5'))
    paths += path_rows(main, f'individuals {r}')
    rows.append(event_study(staying, g, city, IN_SAMPLE, YEARS, after=8).row(radius=r, outcome='still filing', years='0 to 8'))
    for name, y in (('not closed for good', individuals.log('open')), ('all filers', individuals.total())):
        o = event_study(y, g, city, IN_SAMPLE, YEARS)
        rows.append(o.row(radius=r, outcome=name, years='0 to 5'))
        paths += path_rows(o, f'{name} {r}')
    for name in ('stayers', 'newcomers', 'all'):
        o = event_study(individuals.per_hundred(name), g, city, IN_SAMPLE, YEARS)
        rows.append(o.row(radius=r, outcome=f'{name} per 100', years='0 to 5'))
print(save(rows, 'main')[['radius', 'outcome', 'years', 'estimate', 'se', 'p', 'pre_p', 'treated', 'cells']].round(3).to_string())
save(paths, 'paths_individuals')

rows = []
for r, g in NEW.items():
    for name, y in (('still filing', staying), ('not closed for good', individuals.log('open'))):
        for shift in (2, 3):
            early, real = early_openings(y, g, city, IN_SAMPLE, YEARS, shift)
            gap = real - early
            rows.append(dict(radius=r, outcome=name, shift=shift, early=early.est, early_se=early.se, real=real.est,
                             real_se=real.se, gap=gap.est, gap_se=gap.se))
print(save(rows, 'early_openings').round(2).to_string())
