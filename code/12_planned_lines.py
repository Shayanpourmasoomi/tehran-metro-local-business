"""Places on lines that are planned but have not opened (Lines 8 to 11) as the comparison group.

The main estimate with only these places as comparison, and these places treated as if their stations
had opened in the same years as the real ones."""
import numpy as np
import pandas as pd

import settings as s
from common import IN_SAMPLE, NEW, YEARS, city, individuals, save
from estimators import BOTH, Draws, _compared, event_study, joint_test
from inputs import LEFT_OUT, distance_to_segments

staying = individuals.log()
routes = pd.read_csv(s.DATA / 'planned_lines.csv')
to_plan = distance_to_segments(city.xy, routes[['x0', 'y0', 'x1', 'y1']].values.astype(float)).min(1)

rows = []
for r, g in NEW.items():
    planned, never = to_plan <= r, np.isnan(g)
    add = lambda name, o: rows.append(o.row(radius=r, version=name))
    add('Baseline', event_study(staying, g, city, IN_SAMPLE, YEARS))
    add('Compared with planned lines', event_study(staying, np.where(never & ~planned, LEFT_OUT, g), city, IN_SAMPLE, YEARS))
    # planned places as if served in each real opening year, weighted by the real number of served cells
    years, size = np.unique(g[_compared(city, g, IN_SAMPLE, None)[1]], return_counts=True)
    fake = [event_study(staying, np.where(never & planned, year, np.where(never, np.nan, LEFT_OUT)), city, IN_SAMPLE, YEARS) for year in years]
    path = {h: {e: sum(n * o.paths[h][e] for n, o in zip(size, fake) if e in o.paths[h])
                / sum(n for n, o in zip(size, fake) if e in o.paths[h]) for e in range(-3, s.AFTER + 1)} for h in BOTH}
    add('Planned lines as if opened', Draws({h: np.mean([path[h][e] for e in range(s.AFTER + 1)], 0) for h in BOTH},
                                            pre_p=joint_test(path['station'], (-3, -2, -1)), treated=fake[0].info['treated'], cells=fake[0].info['cells']))
print(save(rows, 'planned_lines')[['radius', 'version', 'estimate', 'se', 'p', 'pre_p', 'treated', 'cells']].round(3).to_string())
