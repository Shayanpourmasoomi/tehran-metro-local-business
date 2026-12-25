"""From the confidential tax records to counts by cell.  Run once, by whoever holds the records.

Reads (folder TAX_RECORDS)
  individual_returns_1392_1398.parquet, individual_returns_1399_1403.parquet   id, y (tax year)
  registry.parquet          id, grid_id (cell of the current address), office, enable (active or inactive), company
  company_returns_1396_1403.parquet   code, year, grid_id, office, filed
  company_registry.parquet  code, enable
  vat_quarterly_1388_1403.parquet     id, y, q, sale
Writes (folder TAX_PANELS)  individuals.npz, companies.npz, all.npz, tax_office.csv

For a group of businesses fixed in tax year b (the year before a station opens):
  on_file     first return in b or earlier, and a return in year t
  filing      a return in b and a return in t
  open        a return in b, and not closed for good by t (closed for good = marked inactive
              in the registry and no return in t or later)
  small, vat  as `filing`, for businesses that were not (were) selling under VAT in b
"""
import numpy as np
import pandas as pd
import polars as pl

import settings as s
from inputs import City

INACTIVE = 'غیرفعال'


def build(ids, years, cell, inactive, first, last, n_cells, vat=None):
    """Arrays [base, cell, year] from one row per business and year of filing."""
    u, i = np.unique(ids, return_inverse=True)
    span = np.arange(first, last + 1)
    filed = np.zeros((len(u), len(span)), bool)
    filed[i, years - first] = True
    where = np.zeros(len(u), int)
    where[i] = cell
    closed = np.zeros(len(u), bool)
    closed[i] = inactive
    start = filed.argmax(1)
    end = len(span) - 1 - filed[:, ::-1].argmax(1)
    count = lambda mask: np.bincount(where[mask], minlength=n_cells)
    names = ['on_file', 'filing', 'open'] + ([] if vat is None else ['small', 'vat'])
    out = {k: np.zeros((len(span), n_cells, len(span)), np.int32) for k in names}
    for b in range(len(span)):
        known, now = start <= b, filed[:, b]
        for t in range(len(span)):
            out['on_file'][b, :, t] = count(known & filed[:, t])
            seen = start <= t if t < b else None       # before the base year: already on file by t
            out['filing'][b, :, t] = count(now & (seen if t < b else filed[:, t]))
            out['open'][b, :, t] = count(now & (seen if t < b else ~(closed & (end < t))))
            if vat is not None:
                large = np.isin(u, vat.get(int(span[b]), np.array([], dtype=u.dtype)))
                out['small'][b, :, t] = count(now & ~large & (seen if t < b else filed[:, t]))
                out['vat'][b, :, t] = count(now & large & (seen if t < b else filed[:, t]))
    filers = np.stack([count(filed[:, t]) for t in range(len(span))], 1)
    share = {}
    stopped, still = end <= 1401 - first, end == 1403 - first
    share.update(stopped=int(stopped.sum()), stopped_inactive=float(closed[stopped].mean()),
                 still=int(still.sum()), still_inactive=float(closed[still].mean()))
    return dict(years=span, filers=filers, **out), share


def main_office(rows):
    """The tax office that handles most of the taxpayers of each cell."""
    n = rows.drop_nulls().group_by('grid_id', 'office').len().sort(['len', 'office'], descending=[True, False])
    n = n.unique('grid_id', keep='first', maintain_order=True).to_pandas().set_index('grid_id').office
    return pd.Series(pd.factorize(n)[0], index=n.index)


def main():
    city = City()
    cells = list(city.id)
    registry = pl.read_parquet(s.RECORDS / 'registry.parquet', columns=['id', 'grid_id', 'enable'])
    registry = registry.with_columns(pl.col('id').cast(pl.Int64), pl.col('grid_id').cast(pl.Int64))

    returns = pl.concat([
        pl.read_parquet(s.RECORDS / f'individual_returns_{a}.parquet', columns=['id', 'y'])
        .select(pl.col('id').cast(pl.Int64), pl.col('y').cast(pl.Int32)).filter(pl.col('y').is_between(*r))
        for a, r in (('1392_1398', (1392, 1398)), ('1399_1403', (1399, 1403)))]).unique()
    returns = returns.join(registry.select('id', 'grid_id', 'enable'), on='id').filter(pl.col('grid_id').is_in(cells))
    selling = pl.read_parquet(s.RECORDS / 'vat_quarterly_1388_1403.parquet', columns=['id', 'y', 'sale'])
    selling = selling.filter(pl.col('sale') > 0).select(pl.col('id').cast(pl.Int64), pl.col('y').cast(pl.Int32)).unique()
    vat = {int(y): np.unique(q['id'].to_numpy()) for (y,), q in selling.group_by('y')}
    individuals, share_i = build(
        returns['id'].to_numpy(), returns['y'].to_numpy(), city.position(returns['grid_id'].to_numpy()).astype(int),
        (returns['enable'] == INACTIVE).fill_null(False).to_numpy(), s.FIRST, s.LAST, city.n, vat)
    np.savez_compressed(s.PANELS / 'individuals.npz', **individuals)

    company = pl.read_parquet(s.RECORDS / 'company_returns_1396_1403.parquet', columns=['code', 'year', 'grid_id', 'office', 'filed'])
    company = company.filter(pl.col('filed') & pl.col('year').is_between(s.FIRST_COMPANY, s.LAST)).unique(['code', 'year'])
    marks = pl.read_parquet(s.RECORDS / 'company_registry.parquet', columns=['code', 'enable'])
    marks = marks.with_columns(pl.col('code').str.strip_chars()).unique('code')
    company = company.join(marks, on='code', how='left')
    company = company.filter(pl.col('grid_id').is_in(cells))
    companies, share_c = build(
        company['code'].cast(pl.Categorical).to_physical().to_numpy().astype(np.int64), company['year'].to_numpy(),
        city.position(company['grid_id'].to_numpy()).astype(int),
        (company['enable'] == INACTIVE).fill_null(False).to_numpy(), s.FIRST_COMPANY, s.LAST, city.n)
    np.savez_compressed(s.PANELS / 'companies.npz', **companies)

    persons = pl.read_parquet(s.RECORDS / 'registry.parquet', columns=['grid_id', 'office', 'company'])
    persons = persons.filter(~pl.col('company')).select(pl.col('grid_id').cast(pl.Int64), 'office')
    pd.DataFrame(dict(office=main_office(persons),
                      office_companies=main_office(company.select(pl.col('grid_id').cast(pl.Int64), 'office')))
                 ).rename_axis('grid_id').to_csv(s.PANELS / 'tax_office.csv')

    k = s.FIRST_COMPANY - s.FIRST
    both = dict(years=companies['years'], filers=individuals['filers'][:, k:] + companies['filers'],
                on_file=individuals['on_file'][k:, :, k:] + companies['on_file'])
    np.savez_compressed(s.PANELS / 'all.npz', **both)

    pd.DataFrame([dict(who='individuals', **share_i), dict(who='companies', **share_c)]).to_csv(
        s.RESULTS / 'registry_mark.csv', index=False)


if __name__ == '__main__':
    main()
