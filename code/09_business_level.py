"""Sales, payroll and yearly turnover, followed business by business.

Reads the confidential records themselves (folder TAX_RECORDS):
  individual_returns_1392_1398.parquet, individual_returns_1399_1403.parquet, registry.parquet,
  vat_quarterly_1388_1403.parquet, payroll_1400_1403.parquet
All errors are clustered by station catchment.
"""
import datetime as dt

import numpy as np
import pandas as pd
import polars as pl
from scipy import stats

import settings as s
from common import IN_SAMPLE, NEW, YEARS, city, companies, individuals, save
from estimators import event_study
from inputs import LEFT_OUT, fixed

R = s.RECORDS
place = pl.read_parquet(R / 'registry.parquet', columns=['id', 'grid_id', 'company'])
place = place.filter(pl.col('grid_id').is_in(list(city.id)))
OLD_RETURNS = 'individual_returns_1392_1398.parquet'
NEW_RETURNS = 'individual_returns_1399_1403.parquet'


def enough_controls(g):
    """Districts with at least five never served cells that lie in at least three station catchments."""
    never = np.where(np.isnan(g) & IN_SAMPLE)[0]
    t = pd.DataFrame(dict(d=city.district[never], c=city.catchment[never])).groupby('d').c.agg(['size', 'nunique'])
    return np.isin(city.district, t.index[(t['size'] >= 5) & (t['nunique'] >= 3)])


def p_of(b, se):
    return 2 * stats.norm.sf(abs(b / se))


# ---------------------------------------------------------------- amounts of the same business, yearly
def same_business(frame, g, last=2024, before=3, after=8):
    """Change in the log amount of the same business since the base year, against businesses in
    never served cells of the same district.  frame: id, grid_id, y, value (log)."""
    g = np.where(g > last, LEFT_OUT, g)
    g = np.where(enough_controls(g), g, LEFT_OUT)
    ids, i = np.unique(frame.id.values, return_inverse=True)
    years = np.sort(frame.y.unique())
    y = np.full((len(ids), len(years)), np.nan)
    y[i, np.searchsorted(years, frame.y.values)] = frame.value.values
    cell = np.zeros(len(ids), int)
    cell[i] = city.position(frame.grid_id.values)
    gi, district = g[cell], city.district[cell]
    clusters, ci = np.unique(city.catchment[cell], return_inverse=True)
    never = np.isnan(gi)
    k, events = district.max() + 1, {}
    col = {t: j for j, t in enumerate(years)}
    for z in np.unique(gi[(gi > 0)]):
        base = int(z) - s.TO_CALENDAR - 1
        for t in years:
            e, ref = t - base - 1, base if t > base else t - 1
            if ref not in col or not -before <= e <= after:
                continue
            d = y[:, col[t]] - y[:, col[ref]]
            ok = np.isfinite(d)
            a, c = (gi == z) & ok, never & ok
            n1, n0 = np.bincount(district[a], minlength=k).astype(float), np.bincount(district[c], minlength=k).astype(float)
            good = (n1 > 0) & (n0 >= 5)
            a, c = a & good[district], c & good[district]
            n = a.sum()
            if n < 20:
                continue
            m0 = np.bincount(district[c], d[c], k) / np.maximum(n0, 1)
            effect = (d[a] - m0[district[a]]).mean()
            score = np.zeros(len(clusters))
            np.add.at(score, ci[a], (d[a] - m0[district[a]] - effect) / n)
            np.add.at(score, ci[c], -(n1 / np.maximum(n0, 1) / n)[district[c]] * (d[c] - m0[district[c]]))
            events.setdefault(e, []).append((n, effect, score))
    scale = len(clusters) / (len(clusters) - 1)
    pool = lambda q: (sum(n * b for n, b, _ in q) / sum(n for n, *_ in q), sum(n * v for n, _, v in q) / sum(n for n, *_ in q))
    b, v = pool([x for e, q in events.items() if e >= 0 for x in q])
    pre = [pool(events[e]) for e in (-3, -2, -1) if e in events]
    w, m = np.array([x[0] for x in pre]), np.stack([x[1] for x in pre], 1)
    test = stats.chi2.sf(w @ np.linalg.pinv(m.T @ m * scale) @ w, len(pre))
    se = np.sqrt((v ** 2).sum() * scale)
    return dict(estimate=100 * b, se=100 * se, p=p_of(b, se), pre_p=test)


# ---------------------------------------------------------------- quarterly VAT returns, exact opening quarter
NEW_YEAR = {y: dt.date(y + s.TO_CALENDAR, 3, 21) for y in range(1388, 1406)}


def quarter_of(date):
    y = max(k for k, v in NEW_YEAR.items() if v <= date)
    n = (date - NEW_YEAR[y]).days
    return 4 * y + (0 if n < 93 else 1 if n < 186 else 2 if n < 276 else 3)


def opening_quarter(radius):
    st = city.stations
    q = np.array([np.nan if o else quarter_of(dt.date.fromisoformat(d)) for o, d in zip(st.old, st.in_operation_from)])
    near = city.to_station <= radius
    z = np.where(near & ~city.old, np.nan_to_num(q, nan=9e9), 9e9).min(1)
    z = np.where(z > 1e8, np.nan, z)
    z[np.isnan(z) & (city.to_any <= s.CLEAR)] = LEFT_OUT
    z[(near & city.old).any(1) | (z > 4 * s.LAST + 3)] = LEFT_OUT
    return z


class Quarters:
    """Log sales of every business in every quarter with positive sales, 1388 to 1403."""

    def __init__(self):
        q = pl.read_parquet(R / 'vat_quarterly_1388_1403.parquet', columns=['id', 'y', 'q', 'sale'])
        q = q.filter(pl.col('y').is_between(1388, 1403) & (pl.col('sale') > 0)).join(place, on='id')
        q = q.with_columns((pl.col('y').cast(pl.Int32) * 4 + pl.col('q').cast(pl.Int32) - 1).alias('t'),
                           pl.col('sale').cast(pl.Float64).log().alias('v'))
        edge = q.group_by('t').agg(pl.col('v').quantile(.01).alias('lo'), pl.col('v').quantile(.99).alias('hi'))
        q = q.join(edge, on='t').with_columns(pl.col('v').clip(pl.col('lo'), pl.col('hi'))).select('id', 't', 'v', 'grid_id', 'company').to_pandas()
        self.t = np.arange(4 * 1388, 4 * 1403 + 4)
        ids, i = np.unique(q.id.values, return_inverse=True)
        self.y = np.full((len(ids), len(self.t)), np.nan, np.float32)
        self.y[i, q.t.values - self.t[0]] = q.v.values
        self.cell, self.company = np.zeros(len(ids), int), np.zeros(len(ids), int)
        self.cell[i], self.company[i] = city.position(q.grid_id.values), q.company.values.astype(int)
        self.district = city.district[self.cell]
        self.clusters, self.ci = np.unique(city.catchment[self.cell], return_inverse=True)

    def sales(self, radius):
        """Each quarter against the same season of the last year before the opening."""
        z = opening_quarter(radius)
        never = np.where(np.isnan(z))[0]
        t = pd.DataFrame(dict(d=city.district[never], c=city.catchment[never])).groupby('d').c.agg(['size', 'nunique'])
        kept = np.isin(self.district, t.index[(t['size'] >= 5) & (t['nunique'] >= 3)])
        zi, group = np.where(kept, z[self.cell], LEFT_OUT), self.district * 2 + self.company
        k, found, scale = group.max() + 1, [], len(self.clusters) / (len(self.clusters) - 1)
        for start in np.unique(zi[zi > 0]).astype(int):
            for t in self.t:
                e = t - start
                ref = t - 4 * int(np.ceil((e + 1) / 4)) if e >= 0 else t - 4
                if e > 23 or e < -8 or ref < self.t[0]:
                    continue
                d = self.y[:, t - self.t[0]] - self.y[:, ref - self.t[0]]
                ok = np.isfinite(d)
                a, c = (zi == start) & ok, np.isnan(zi) & ok
                n1, n0 = np.bincount(group[a], minlength=k).astype(float), np.bincount(group[c], minlength=k).astype(float)
                good = (n1 > 0) & (n0 >= 5)
                a, c = a & good[group], c & good[group]
                n = int(a.sum())
                if n < 5:
                    continue
                m0 = np.bincount(group[c], d[c], k) / np.maximum(n0, 1)
                effect, score = (d[a] - m0[group[a]]).mean(), np.zeros(len(self.clusters))
                np.add.at(score, self.ci[a], (d[a] - m0[group[a]] - effect) / n)
                np.add.at(score, self.ci[c], -(n1 / np.maximum(n0, 1) / n)[group[c]] * (d[c] - m0[group[c]]))
                found.append((e, n, effect, score))
        def pool(low, high):
            q = [x for x in found if low <= x[0] <= high]
            w = sum(x[1] for x in q)
            return sum(x[1] * x[2] for x in q) / w, sum(x[1] * x[3] for x in q) / w
        b, v = pool(0, 23)
        pre = [pool(-4, -1), pool(-8, -5)]
        w, m = np.array([x[0] for x in pre]), np.stack([x[1] for x in pre], 1)
        se = np.sqrt((v ** 2).sum() * scale)
        return dict(estimate=100 * b, se=100 * se, p=p_of(b, se), pre_p=stats.chi2.sf(w @ np.linalg.pinv(m.T @ m * scale) @ w, 2))


# ---------------------------------------------------------------- yearly rates: cell and district by year effects
def residuals(m, group, fit):
    """Residuals of the columns m [unit, time, k] from unit and group by time effects fitted with weights `fit`."""
    out = np.full(m.shape, np.nan)
    for z in np.unique(group):
        i = np.where(group == z)[0]
        u = fit[i]
        i, u = i[u.sum(1) > 0], u[u.sum(1) > 0]
        if len(i) < 2:
            continue
        total, seen = u.sum(1), u.sum(0) > 0
        inverse = np.linalg.pinv(np.diag(u.sum(0)) - u.T @ (u / total[:, None]))
        for k in range(m.shape[2]):
            y = np.nan_to_num(m[i, :, k])
            mean = (u * y).sum(1) / total
            by_time = inverse @ (u * (y - mean[:, None])).sum(0)
            r = m[i, :, k] - (mean - (u @ by_time) / total)[:, None] - by_time[None, :]
            r[:, ~seen] = np.nan
            out[i, :, k] = r
    return out


def yearly_rate(rate, weight, group, cluster, event, leads, draws=499, seed=5, after=5):
    """Effects fitted on never served units and on the years before opening only (the imputation
    estimator of Borusyak, Jaravel and Spiess); weighted mean residual after the opening."""
    never = np.isnan(event).all(1)
    e = np.where(np.isnan(event), -10 ** 6, event)
    weight = np.where(np.isfinite(rate) & (weight > 0), weight, 0.0)
    before = never[:, None] | (e < 0)
    post = ~never[:, None] & (e >= 0) & (e <= after) & ((weight * before).sum(1) > 0)[:, None]
    dummies = np.stack([(e >= a) & (e <= b) & ~never[:, None] for a, b in leads], 2).astype(float)
    clusters, ci = np.unique(cluster, return_inverse=True)

    def once(omega):
        w = weight * omega[ci][:, None]
        r = residuals(rate[:, :, None], group, w * before)[:, :, 0]
        m = post & np.isfinite(r) & (w > 0)
        x = residuals(np.concatenate([rate[:, :, None], dummies], 2), group, w * before)
        q = before & (w > 0) & np.isfinite(x).all(2)
        xx, ww = x[:, :, 1:][q], w[q]
        return (w[m] * r[m]).sum() / w[m].sum(), np.linalg.pinv(xx.T @ (xx * ww[:, None])) @ (xx.T @ (ww * x[:, :, 0][q]))

    b, lead = once(np.ones(len(clusters)))
    rng = np.random.default_rng(seed)
    d = [once(rng.exponential(size=len(clusters))) for _ in range(draws)]
    se = np.std([x[0] for x in d], ddof=1)
    v = np.cov(np.array([x[1] for x in d]), rowvar=False)
    return dict(estimate=100 * b, se=100 * se, p=p_of(b, se), pre_p=stats.chi2.sf(lead @ np.linalg.pinv(v) @ lead, len(leads)))


def individual_rates(g):
    """Share of last year's filers that do not file this year, and new filers per filer of last year."""
    returns = pl.concat([pl.read_parquet(R / f, columns=['id', 'y']).with_columns(pl.col('id').cast(pl.Int64), pl.col('y').cast(pl.Int32))
                         for f in (OLD_RETURNS, NEW_RETURNS)]).filter(pl.col('y').is_between(1392, 1403)).unique()
    returns = returns.join(place.with_columns(pl.col('id').cast(pl.Int64)), on='id')
    ids, i = np.unique(returns['id'].to_numpy(), return_inverse=True)
    filed = np.zeros((len(ids), 12), bool)
    filed[i, returns['y'].to_numpy() - 1392] = True
    cell = np.zeros(len(ids), int)
    cell[i] = city.position(returns['grid_id'].to_numpy())
    count = lambda m: np.stack([np.bincount(cell[m[:, j]], minlength=city.n) for j in range(m.shape[1])], 1).astype(float)
    risk = count(filed[:, :-1])
    with np.errstate(divide='ignore', invalid='ignore'):
        closed, opened = count(filed[:, :-1] & ~filed[:, 1:]) / risk, count(~filed[:, :-1] & filed[:, 1:]) / risk
    g = np.where(g < 2018, np.where(np.isnan(g), np.nan, LEFT_OUT), g)          # openings with years before them
    never = np.isnan(g) & IN_SAMPLE
    enough = np.bincount(city.district[never], minlength=23) >= s.MIN_CONTROLS
    u = np.where(IN_SAMPLE & (g != LEFT_OUT) & enough[city.district])[0]
    span = np.arange(1394, 1404)
    event = np.where(np.isnan(g[u]), np.nan, 0)[:, None] + span[None, :] - (np.nan_to_num(g[u]) - s.TO_CALENDAR)[:, None]
    for name, rate in (('closed', closed), ('opened', opened)):
        yield name, yearly_rate(rate[u][:, span - 1393], risk[u][:, span - 1393], city.district[u], city.catchment[u], event,
                                [(-k, -k) for k in (1, 2, 3)])


def vat_exit(q, radius):
    """Share of the businesses selling in a quarter that do not sell in the same quarter one year later."""
    z = opening_quarter(radius)
    sells = np.isfinite(q.y)
    unit, ui = np.unique(q.cell * 2 + q.company, return_inverse=True)
    risk, gone = np.zeros((len(unit), len(q.t) - 4)), np.zeros((len(unit), len(q.t) - 4))
    for j in range(4, len(q.t)):
        a = sells[:, j - 4]
        risk[:, j - 4] = np.bincount(ui[a], minlength=len(unit))
        gone[:, j - 4] = np.bincount(ui[a], (~sells[a, j]).astype(float), len(unit))
    cell, kind = unit // 2, unit % 2
    never = np.where(np.isnan(z))[0]
    t = pd.DataFrame(dict(d=city.district[never], c=city.catchment[never])).groupby('d').c.agg(['size', 'nunique'])
    u = np.where((z[cell] != LEFT_OUT) & np.isin(city.district[cell], t.index[(t['size'] >= 5) & (t['nunique'] >= 3)]))[0]
    start = z[cell[u]]
    event = np.where(np.isnan(start), np.nan, 0)[:, None] + q.t[4:][None, :] - np.nan_to_num(start)[:, None]
    weight = np.where(~np.isnan(event) & ((event < -16) | (event > 23)), 0, risk[u])
    with np.errstate(divide='ignore', invalid='ignore'):
        rate = gone[u] / risk[u]
    return yearly_rate(rate, weight, city.district[cell[u]] * 2 + kind[u], city.catchment[cell[u]], event,
                       [(-4, -1), (-8, -5), (-12, -9)], draws=199, after=23)


def main():
    x = pl.read_parquet(R / OLD_RETURNS).filter(pl.col('y') <= 1398)
    zero = lambda c: pl.col(c).fill_null(0)
    x = x.with_columns(pl.max_horizontal(zero('ICJSaleGoodsAndServices'), pl.max_horizontal(zero('ICBIncomeSum'), zero('ICBSaleGoods') + zero('ICBServices')),
                                         zero('SoodZianForooshKhales') + zero('SoodZianDaramadNPeimankari')).cast(pl.Float64).alias('sale'),
                       pl.max_horizontal('ICBRent', 'SoodZianHazineEjareMahal').cast(pl.Float64).alias('rent'))
    x = x.group_by('id', 'y').agg(pl.col('sale').max(), pl.col('rent').max()).join(place, on='id').with_columns(pl.col('y').cast(pl.Int32))
    amount = lambda t, c: t.filter(pl.col(c) > 0).select('id', 'grid_id', 'y', pl.col(c).cast(pl.Float64).log().alias('value')).to_pandas()
    in_sample = lambda t: t[IN_SAMPLE[city.position(t.grid_id.values)]]
    sales, rent = in_sample(amount(x, 'sale')), amount(x, 'rent')
    later = pl.read_parquet(R / NEW_RETURNS, columns=['id', 'y', 'rentalcost']).filter(pl.col('y').is_between(1399, 1403)).join(place, on='id')
    rent = pd.concat([rent, amount(later.with_columns(pl.col('y').cast(pl.Int32)), 'rentalcost')])
    cap = x.filter(pl.col('sale') > 0).group_by('y').agg(pl.col('sale').quantile(.99).alias('cap'))
    area = x.filter(pl.col('sale') > 0).join(cap, on='y').group_by('grid_id', 'y').agg(pl.min_horizontal('sale', 'cap').sum().alias('total')).to_pandas()
    total = np.full((city.n, 7), np.nan)
    total[city.position(area.grid_id.values), area.y.values - 1392] = 100 * np.log(area.total.values)
    pay = pl.read_parquet(R / 'payroll_1400_1403.parquet').filter(pl.col('y').is_between(1400, 1403) & (pl.col('n_emp') > 0)).join(place, on='id')
    pay = pay.with_columns(pl.col('y').cast(pl.Int32))
    quarters = Quarters()
    rows = []
    for r, g in NEW.items():
        add = lambda outcome, unit, data, q: rows.append(dict(radius=r, outcome=outcome, unit=unit, data=data, **{
            k: q[k] for k in ('estimate', 'se', 'p', 'pre_p')}))
        add('Number of individual businesses', 'percent', 'Tax returns, 1392 to 1403', event_study(individuals.total(), g, city, IN_SAMPLE, YEARS).row())
        add('Number of companies', 'percent', 'Company returns, 1396 to 1403', event_study(companies.total(), g, city, companies.sample(), (1396, 1403)).row())
        add('Total declared sales of the cell', 'percent', 'Tax returns, 1392 to 1398', event_study(fixed(total, 1392), np.where(g > 2019, LEFT_OUT, g), city, IN_SAMPLE, (1392, 1398)).row())
        add('Declared sales, same business', 'percent', 'Tax returns, 1392 to 1398', same_business(sales, g, last=2019))
        add('Sales under VAT, same business', 'percent', 'Quarterly VAT returns, 1388 to 1403', quarters.sales(r))
        add('Rent paid, same business', 'percent', 'Tax returns, 1392 to 1398', same_business(rent, g, last=2019))
        for name, c in (('Employees, same employer', 'n_emp'), ('Wage bill, same employer', 'wage_sum'), ('Median pay, same employer', 'wage_med')):
            add(name, 'percent', 'Payroll lists, 1400 to 1403', same_business(amount(pay, c), g))
        for name, q in individual_rates(g):
            add({'closed': 'Businesses that stop filing in a year', 'opened': 'New filers in a year'}[name], 'points a year', 'Tax returns, openings from 2018', q)
        add('VAT payers that stop selling within a year', 'points a year', 'Quarterly VAT returns, 1388 to 1403', vat_exit(quarters, r))
    table = pd.DataFrame(rows)
    for r, part in table.groupby('radius'):                      # Holm's correction for the number of outcomes
        order, worst = part.p.sort_values().index, 0.0
        for i, j in enumerate(order):
            worst = max(worst, min(1, (len(order) - i) * part.p[j]))
            table.loc[j, 'p_holm'] = worst
    table['smallest_detectable'] = 2.8 * table.se
    print(save(table, 'other_outcomes').round(3).to_string())


if __name__ == '__main__':
    main()
