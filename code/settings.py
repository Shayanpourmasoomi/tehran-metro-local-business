"""Paths and constants shared by all programs.

The tax records are confidential.  They are read from the folder named in the
environment variable TAX_RECORDS, and the cell panels built from them are kept in the
folder named in TAX_PANELS.  Neither folder is part of this repository.
"""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
RESULTS = ROOT / 'results'
FIGURES = ROOT / 'figures'
TABLES = ROOT / 'tables'
RECORDS = Path(os.environ.get('TAX_RECORDS', ROOT / 'private' / 'records'))
PANELS = Path(os.environ.get('TAX_PANELS', ROOT / 'private' / 'panels'))

R_MAIN, R_WIDE = 1000, 1500      # distance to a station that counts as served, metres
CLEAR = 1500                     # never served cells have no station within this distance
MIN_BUSINESSES = 10              # businesses on file in the first year for a cell to enter
MIN_CONTROLS = 5                 # never served cells a district needs
AFTER = 5                        # the average effect covers years 0 to AFTER
DRAWS = 4999                     # bootstrap draws
FIRST, LAST = 1392, 1403         # tax years of the individual returns (1392 = March 2013 to March 2014)
FIRST_COMPANY = 1396             # first complete year of the company returns
TO_CALENDAR = 621                # tax year + 621 = calendar year in which the tax year begins

for folder in (RESULTS, FIGURES, TABLES, PANELS):
    folder.mkdir(parents=True, exist_ok=True)
