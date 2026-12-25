"""Straight lines between terminals and interchange stations as an instrument for the real route."""
import numpy as np
import pandas as pd

import settings as s
from common import IN_SAMPLE, LINE, NEW, REAL, YEARS, city, individuals, save
from estimators import distance_iv, event_study, straight_line_iv
from inputs import LEFT_OUT, bands, on_line, shift_segments

staying = individuals.log()
office = pd.read_csv(s.PANELS / 'tax_office.csv').set_index('grid_id').office.reindex(city.id).fillna(-1).astype(int).values
rows, lines = [], []
for r in (s.R_MAIN, s.R_WIDE):
    g, z = REAL[r], LINE[r]
    for name, y in (('still filing', staying), ('not closed for good', individuals.log('open'))):
        iv = straight_line_iv(y, g, z, city, IN_SAMPLE, YEARS)
        on = np.where(IN_SAMPLE & (g != LEFT_OUT) & (city.to_anchor > 1000), z, LEFT_OUT)
        path = event_study(y, on, city, IN_SAMPLE, YEARS)
        rng = np.random.default_rng(2027)
        moved = np.array([straight_line_iv(y, g, on_line(city, r, segments=shift_segments(city, rng)), city, IN_SAMPLE,
                                           YEARS, draws=1, only_reduced_form=True).est for _ in range(500)])
        chance = (np.sum(np.abs(moved - moved.mean()) >= abs(iv.info['reduced'] - moved.mean())) + 1) / (len(moved) + 1)
        rows.append(iv.row(radius=r, outcome=name, years='all after', pre_p=path.info['pre_p'], shifted_mean=moved.mean(),
                           shifted_sd=moved.std(), shifted_p=chance))
        rows[-1]['pre_path'] = '; '.join(f"{q['year']}: {q['estimate']:.2f} ({q['se']:.2f})" for q in path.path if q['year'] < 0)
        if name == 'still filing':
            lines += [dict(radius=r, reduced=v) for v in moved]
    iv = straight_line_iv(staying, g, z, city, IN_SAMPLE, YEARS, after=5)
    rows.append(iv.row(radius=r, outcome='still filing', years='0 to 5'))
    for name, k in (('Line 3', [3]), ('Lines 6 and 7', [6, 7])):
        rows.append(straight_line_iv(staying, g, on_line(city, r, keep=k), city, IN_SAMPLE, YEARS).row(
            radius=r, outcome='still filing', years='all after', lines=name))
    for name, group in (('Same tax office', office), ('Same distance to the centre', bands(city.km, 10))):
        rows.append(straight_line_iv(staying, g, z, city, IN_SAMPLE, YEARS, group=group).row(
            radius=r, outcome='still filing', years='all after', comparison=name))
print(save(rows, 'instrument')[['radius', 'outcome', 'years', 'lines', 'comparison', 'estimate', 'se', 'p', 'reduced', 'reduced_se',
                                'first_stage', 'F', 'on_line', 'cells', 'pre_p', 'shifted_p']].round(3).to_string())
print([r['pre_path'] for r in rows if 'pre_path' in r])
save(lines, 'instrument_shifted_lines')

rows = []
for name, kind, weight in (('still filing', 'filing', 'cell'), ('still filing', 'filing', 'business'),
                           ('not closed for good', 'open', 'cell')):
    iv, plain, reduced = distance_iv(individuals, city, kind=kind, weight=weight)
    rng = np.random.default_rng(2032)
    moved = np.array([distance_iv(individuals, city, segments=shift_segments(city, rng), kind=kind, weight=weight, draws=1)[2].est
                      for _ in range(500)])
    chance = (np.sum(np.abs(moved - moved.mean()) >= abs(reduced.est - moved.mean())) + 1) / (len(moved) + 1)
    rows.append(iv.row(outcome=name, weight=weight, plain=plain.est, plain_se=plain.se, reduced=reduced.est,
                       reduced_se=reduced.se, shifted_p=chance))
print(save(rows, 'instrument_distance').round(3).to_string())
