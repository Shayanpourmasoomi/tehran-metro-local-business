"""How often would new stations put somewhere else give a result like ours?

The whole new network is moved 2.5 to 6 km in a random direction, turned and possibly mirrored,
and keeps its real opening years.  Cells within 1.5 km of any real station are left out.  For every
network, the estimate is divided by its own standard error (clusters: the catchments of that network).
"""
import numpy as np

import settings as s
from common import IN_SAMPLE, NEW, YEARS, city, individuals, save
from estimators import event_study
from inputs import served

NETWORKS = 1000
staying, closed = individuals.log(), individuals.log('open')
new = ~city.old & (city.year <= 2024)
points, years = city.sxy[new], city.year[new]
centre = points.mean(0)
clear_of_real = city.to_any > s.CLEAR
to_old = city.to_station[:, city.old]
rng = np.random.default_rng(777)
rows = []
for network in range(NETWORKS):
    angle, length = rng.uniform(0, 2 * np.pi), rng.uniform(2500, 6000)
    turn, mirror = rng.uniform(-np.pi, np.pi), rng.choice([-1, 1])
    rotation = np.array([[np.cos(turn), -np.sin(turn)], [np.sin(turn), np.cos(turn)]])
    moved = ((points - centre) * [mirror, 1]) @ rotation.T + centre + length * np.array([np.cos(angle), np.sin(angle)])
    d = np.sqrt(((city.xy[:, None, :] - moved[None]) ** 2).sum(2))
    catchment = np.c_[to_old, d].argmin(1)
    for r in (s.R_MAIN, s.R_WIDE):
        g = served(city, r, stations=d, years=years, old=np.zeros(len(years), bool))
        for name, y in (('still filing', staying), ('not closed for good', closed)):
            try:
                o = event_study(y, g, city, IN_SAMPLE & clear_of_real, YEARS, draws=199, catchment=catchment)
            except (ValueError, IndexError):
                continue
            if o.info['treated'] >= 40:
                rows.append(dict(network=network, radius=r, outcome=name, estimate=o.est, se=o.se, treated=o.info['treated']))
fake = save(rows, 'moved_networks')
summary = []
for r in (s.R_MAIN, s.R_WIDE):
    for name, y in (('still filing', staying), ('not closed for good', closed)):
        real = event_study(y, NEW[r], city, IN_SAMPLE, YEARS)
        q = fake[(fake.radius == r) & (fake.outcome == name)]
        t, z = real.est / real.se, q.estimate / q.se
        summary.append(dict(radius=r, outcome=name, estimate=real.est, t=t, networks=len(q), mean=q.estimate.mean(), sd=q.estimate.std(),
                            p_either=(np.sum(np.abs(z) >= abs(t)) + 1) / (len(z) + 1), p_positive=(np.sum(z >= t) + 1) / (len(z) + 1),
                            p_estimate=(np.sum(np.abs(q.estimate) >= abs(real.est)) + 1) / (len(z) + 1)))
print(save(summary, 'moved_networks_summary').round(3).to_string())
