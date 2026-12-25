"""Objects that several programs use."""
import numpy as np
import pandas as pd

import settings as s
from inputs import City, Panel, on_line, served

city = City()
individuals = Panel('individuals')
companies = Panel('companies')
everyone = Panel('all')

YEARS = (s.FIRST, s.LAST)
YEARS_COMPANY = (s.FIRST_COMPANY, s.LAST)
IN_SAMPLE = individuals.sample()                       # at least ten individual filers in 1392
IN_SAMPLE_COMPANY = companies.sample()                 # at least ten companies in 1396
IN_SAMPLE_ALL = everyone.sample()

NEW = {r: served(city, r) for r in (s.R_MAIN, s.R_WIDE)}                         # comparison of served and never served
REAL = {r: served(city, r, clear=None, last=9999) for r in (s.R_MAIN, s.R_WIDE)}  # any new station, for the instrument
LINE = {r: on_line(city, r) for r in (s.R_MAIN, s.R_WIDE)}                       # straight lines


def save(rows, name):
    table = pd.DataFrame(rows)
    table.to_csv(s.RESULTS / f'{name}.csv', index=False, float_format='%.6g')
    return table


def path_rows(estimate, name):
    return [dict(series=name, **p) for p in estimate.path]
