"""Shared setup for all estimations: data (common.py), cell geography, treatment, instrument, centre cut,
and the district x year adjustment."""
from common import *
from cut import CUT
geo = pd.read_csv('cell_geo_imam.csv')            # grid_id, d_cbd (km to Imam Khomeini Sq), area (municipal district)
Z = pd.read_csv('iv_straight_cells.csv')          # instrument: year the straight anchor segment within R opened (gZ)
T = pd.read_csv('treatment_cells_user.csv')       # treatment: year first new station within R opened (g_first)
def adj(P, col, never_ids):
    """log(1+outcome) minus the mean of never-treated cells in the same municipal district and year (>=5 controls)."""
    P = P.copy(); P['ly'] = np.log1p(P[col])
    m = P[P.grid_id.isin(never_ids)].groupby(['area', 'yg']).ly.agg(dmean='mean', dcount='count').reset_index()
    P = P.merge(m, on=['area', 'yg'], how='left'); P = P[P.dcount >= 5]; P['yadj'] = P.ly - P.dmean; return P
