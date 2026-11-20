"""Descriptives used in the report: filers per year in the grid and the 1400 registration jump by municipal district."""
from base import *
tax0=pd.read_csv('../panel/tax_cell_year.csv')
y=tax0.groupby('year').n_filers.sum(); print('filers in the grid by year:'); print(y.to_string())
d=tax0.merge(geo[['grid_id','area','d_cbd']],on='grid_id')
j=d[d.year.isin([1399,1400])].pivot_table(index='area',columns='year',values='n_filers',aggfunc='sum')
j['jump_1400_pct']=(j[1400]/j[1399]-1)*100
print('1399 -> 1400 jump by district (%):'); print(j.round(1).to_string())
y.to_csv('desc_filers_by_year.csv'); j.to_csv('desc_jump_1400_by_district.csv')
