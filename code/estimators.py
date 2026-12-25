"""Estimators.

Every standard error comes from a cluster bootstrap with exponential weights.  The averages of
the never served cells are estimated again in every draw.  Each estimate is drawn twice, with the
station catchment (cells that share their nearest station) and with the single cell as cluster,
and the larger of the two standard errors is reported.

An outcome is a function: outcome(b) gives the array [cell, tax year] that belongs to the openings
whose base year (the tax year before opening) is b.  Its first column is the tax year outcome.first.
"""
import numpy as np
from scipy import sparse, stats
from scipy.spatial import cKDTree

import settings as s
from inputs import LEFT_OUT, distance_to_segments

BOTH = ('station', 'cell')


# ---------------------------------------------------------------- draws, errors and tests
def draw_weights(labels, draws, seed):
    """Exponential cluster weights, one row per draw; row 0 is the sample itself."""
    unique, position = np.unique(labels, return_inverse=True)
    w = np.random.default_rng(seed).exponential(size=(draws + 1, len(unique)))
    w[0] = 1.0
    return w[:, position]


class Draws:
    """An estimate with its bootstrap draws under both kinds of clusters."""

    def __init__(self, by_cluster, **info):
        self.d, self.info = by_cluster, info
        self.est = float(next(iter(by_cluster.values()))[0])
        self.errors = {k: float(np.nanstd(v[1:])) for k, v in by_cluster.items()}
        self.cluster = max(self.errors, key=self.errors.get)
        self.se = self.errors[self.cluster]
        self.p = float(2 * stats.norm.sf(abs(self.est / self.se))) if self.se > 0 else np.nan

    def __sub__(self, other):
        return Draws({k: self.d[k] - other.d[k] for k in self.d})

    def row(self, **extra):
        low, high = np.nanquantile(self.d[self.cluster][1:], [.025, .975])
        return dict(extra, estimate=self.est, se=self.se, p=self.p, low=low, high=high,
                    se_station=self.errors.get('station'), se_cell=self.errors.get('cell'), **self.info)


def joint_test(paths, events):
    """p-value of the test that all these coefficients are zero, with the bootstrap covariance."""
    events = [e for e in events if e in paths]
    if not events:
        return np.nan
    x = np.stack([paths[e] for e in events], 1)
    v = np.atleast_2d(np.cov(x[1:], rowvar=False))
    return float(stats.chi2.sf(x[0] @ np.linalg.pinv(v) @ x[0], len(events)))


def _labels(city, who, how, catchment):
    return (city.catchment if catchment is None else catchment)[who] if how == 'station' else who


def _compared(city, g, sample, group):
    """Treated and never served cells of the groups (districts) with enough never served cells."""
    group = city.district if group is None else np.asarray(group)
    keep = sample & (group >= 0) & ~(g == LEFT_OUT)
    never = np.where(keep & np.isnan(g))[0]
    size = np.bincount(group[never], minlength=group.max() + 1)
    enough = size[np.maximum(group, 0)] >= s.MIN_CONTROLS
    never = never[enough[never]]
    treated = np.where(keep & ~np.isnan(g) & enough)[0]
    into = sparse.csr_matrix((np.ones(len(never)), (np.arange(len(never)), group[never])),
                             shape=(len(never), group.max() + 1))
    return group, treated, never, into


# ---------------------------------------------------------------- new stations against never served cells
def _collect(changes, group, treated, never, into, city, draws, seed, clusters, catchment):
    """Weighted mean over treated cells of (own change - mean change of never served cells of the
    same district and years), by label.  changes = (label, rows of `treated`, d treated, d never)."""
    who, out = np.r_[treated, never], {}
    for how in clusters:
        w = draw_weights(_labels(city, who, how, catchment), draws, seed)
        wt, wn = w[:, :len(treated)], w[:, len(treated):]
        top, bottom, size = {}, {}, {}
        for label, rows, dt, dn in changes:
            ok, use = np.isfinite(dn), np.isfinite(dt)
            key = ok.tobytes()
            if key not in size:
                size[key] = (wn * ok) @ into
            with np.errstate(invalid='ignore', divide='ignore'):
                mean = ((wn * np.where(ok, dn, 0)) @ into) / size[key]
            d = np.where(use, dt, 0)[None, :] - mean[:, group[treated[rows]]]
            ww = wt[:, rows] * use
            top[label] = top.get(label, 0) + (ww * d).sum(1)
            bottom[label] = bottom.get(label, 0) + ww.sum(1)
        out[how] = {k: top[k] / bottom[k] for k in top}
    return out


def event_study(outcome, g, city, sample, years, after=s.AFTER, before=5, group=None, draws=s.DRAWS,
                seed=21, clusters=BOTH, catchment=None, tested=(-3, -2, -1)):
    """Callaway and Sant'Anna (2021) by opening year, net of the never served cells of the district.

    From year 0 on, changes are taken from the base year; before the opening, from one year to the
    next.  Returns the average of years 0 to `after`; .path holds the yearly coefficients.
    """
    y0, y1 = years
    group, treated, never, into = _compared(city, g, sample, group)
    base = np.nan_to_num(g, nan=0) - s.TO_CALENDAR - 1
    treated = treated[(base[treated] >= y0) & (base[treated] + 1 <= y1)]
    changes = []
    for b in np.unique(base[treated]).astype(int):
        y, rows = outcome(b), np.where(base[treated] == b)[0]
        for t in range(y0, y1 + 1):
            e, ref = t - b - 1, b if t > b else t - 1
            if ref >= y0 and e >= -before:
                d = y[:, t - outcome.first] - y[:, ref - outcome.first]
                changes.append((e, rows, d[treated[rows]], d[never]))
    paths = _collect(changes, group, treated, never, into, city, draws, seed, clusters, catchment)
    events = sorted({c[0] for c in changes})
    post = [e for e in events if 0 <= e <= after]
    result = Draws({h: np.mean([paths[h][e] for e in post], 0) for h in clusters},
                   treated=len(treated), cells=len(treated) + len(never))
    for h, name in (('station', 'pre_p'), ('cell', 'pre_p_cell')):
        if h in clusters:
            result.info[name] = joint_test(paths[h], tested)
    result.paths = paths
    result.path = []
    for e in events:
        n = int(sum(np.isfinite(c[2]).sum() for c in changes if c[0] == e))
        q = Draws({h: paths[h][e] for h in clusters})
        result.path.append(dict(year=e, cells=n, estimate=q.est, se=q.se))
    return result


def early_openings(outcome, g, city, sample, years, shift, draws=s.DRAWS, seed=21):
    """Openings dated `shift` years too early and followed only until the real opening, next to the
    real openings followed for the same number of years."""
    y0, y1 = years
    group, treated, never, into = _compared(city, g, sample, None)
    base = np.nan_to_num(g, nan=0) - s.TO_CALENDAR - 1
    treated = treated[(base[treated] - shift >= y0)]
    changes = []
    for b in np.unique(base[treated]).astype(int):
        rows = np.where(base[treated] == b)[0]
        for kind, start in (('early', b - shift), ('real', b)):
            if start + shift > y1:
                continue
            y = outcome(start)
            for k in range(1, shift + 1):
                d = y[:, start + k - outcome.first] - y[:, start - outcome.first]
                changes.append(((kind, k), rows, d[treated[rows]], d[never]))
    paths = _collect(changes, group, treated, never, into, city, draws, seed, BOTH, None)
    mean = lambda kind: Draws({h: np.mean([v for (a, _), v in paths[h].items() if a == kind], 0) for h in BOTH})
    return mean('early'), mean('real')


def nearest(outcome, g, city, sample, years, k, after=s.AFTER, draws=999, seed=5):
    """Each served cell against the mean of its k nearest never served cells."""
    y0, y1 = years
    keep = sample & ~(g == LEFT_OUT)
    never = np.where(keep & np.isnan(g))[0]
    base = np.nan_to_num(g, nan=0) - s.TO_CALENDAR - 1
    treated = np.where(keep & ~np.isnan(g) & (base >= y0) & (base + 1 <= y1))[0]
    close = cKDTree(city.xy[never]).query(city.xy[treated], k=k)[1]
    who, by = np.r_[treated, never], {}
    for how in BOTH:
        w = draw_weights(_labels(city, who, how, None), draws, seed)
        wt, wn = w[:, :len(treated)], w[:, len(treated):]
        top, bottom = {}, {}
        for b in np.unique(base[treated]).astype(int):
            y, rows = outcome(b), np.where(base[treated] == b)[0]
            pick = close[rows]
            size = np.stack([wn[:, pick[:, j]] for j in range(k)]).sum(0)
            for t in range(b + 1, min(y1, b + 1 + after) + 1):
                d = y[:, t - outcome.first] - y[:, b - outcome.first]
                near = sum(wn[:, pick[:, j]] * d[never[pick[:, j]]][None, :] for j in range(k)) / size
                e = t - b - 1
                top[e] = top.get(e, 0) + (wt[:, rows] * (d[treated[rows]][None, :] - near)).sum(1)
                bottom[e] = bottom.get(e, 0) + wt[:, rows].sum(1)
        by[how] = np.mean([top[e] / bottom[e] for e in top], 0)
    return Draws(by, treated=len(treated), cells=len(treated) + len(never))


# ---------------------------------------------------------------- doubly robust version
def _logit(x, d, w, steps=25):
    b = np.zeros(x.shape[1])
    for _ in range(steps):
        p = 1 / (1 + np.exp(-np.clip(x @ b, -30, 30)))
        h = (x * (w * p * (1 - p))[:, None]).T @ x + 1e-8 * np.eye(x.shape[1])
        move = np.linalg.solve(h, x.T @ (w * (d - p)))
        b += move
        if np.abs(move).max() < 1e-8:
            break
    return np.clip(1 / (1 + np.exp(-np.clip(x @ b, -30, 30))), 1e-4, 1 - 1e-4)


def doubly_robust(outcome, g, city, sample, years, controls, after=s.AFTER, draws=299, seed=5):
    """Sant'Anna and Zhao (2020) by opening year, on changes net of the district average of the
    never served cells, with starting conditions as controls."""
    y0, y1 = years
    group, treated, never, _ = _compared(city, g, sample, None)
    base = np.nan_to_num(g, nan=0) - s.TO_CALENDAR - 1
    treated = treated[(base[treated] >= y0) & (base[treated] + 1 <= y1)]
    who = np.r_[treated, never]
    x = (controls[who] - controls[who].mean(0)) / controls[who].std(0, ddof=1)
    x = np.c_[np.ones(len(who)), x]
    nt, jobs = len(treated), []
    for b in np.unique(base[treated]).astype(int):
        y, rows = outcome(b), np.where(base[treated] == b)[0]
        index = np.r_[rows, np.arange(nt, len(who))]
        d = (index < nt).astype(float)
        steps = []
        for t in range(y0, y1 + 1):
            e, ref = t - b - 1, b if t > b else t - 1
            if ref >= y0 and -3 <= e <= after:
                steps.append((e, (y[:, t - outcome.first] - y[:, ref - outcome.first])[who[index]]))
        jobs.append((index, d, group[who[index]], steps))

    def once(w):
        top, bottom = {}, {}
        for index, d, district, steps in jobs:
            wi, xi, c = w[index], x[index], d == 0
            p = _logit(xi, d, wi)
            odds = p * (1 - d) / (1 - p) * wi
            xc = xi[c] * wi[c][:, None]
            inverse = np.linalg.inv(xc.T @ xi[c] + 1e-8 * np.eye(xi.shape[1]))
            size = np.maximum(np.bincount(district[c], wi[c], group.max() + 1), 1e-9)
            for e, dy in steps:
                r = dy - (np.bincount(district[c], wi[c] * dy[c], group.max() + 1) / size)[district]
                r = r - xi @ (inverse @ (xc.T @ r[c]))
                n = (d * wi).sum()
                effect = (r * d * wi).sum() / n - (r * odds).sum() / odds.sum()
                top[e] = top.get(e, 0) + effect * n
                bottom[e] = bottom.get(e, 0) + n
        return {e: top[e] / bottom[e] for e in top}

    by, tests = {}, []
    for how in BOTH:
        w = draw_weights(_labels(city, who, how, None), draws, seed)
        runs = [once(row) for row in w]
        by[how] = np.array([np.mean([r[e] for e in r if e >= 0]) for r in runs])
        tests.append(joint_test({e: np.array([r[e] for r in runs]) for e in runs[0]}, (-3, -2, -1)))
    return Draws(by, treated=nt, cells=len(who), pre_p=tests[0], pre_p_cell=tests[1])


# ---------------------------------------------------------------- the straight line instrument
def straight_line_iv(outcome, g, z, city, sample, years, after=None, group=None, draws=s.DRAWS,
                     seed=21, clusters=BOTH, only_reduced_form=False):
    """Wald ratio by opening year of the lines.  g = year of the first real station (nan = none),
    z = year in which a straight line near the cell opened (nan = on no line).

    Cells on a line are compared with cells of the same district on no line.  Outcome and treatment
    are averages over all years after the line opened, minus the base year."""
    y0, y1 = years
    use = sample & ~(g == LEFT_OUT) & (city.to_anchor > 1000)
    path = np.where(use, z, LEFT_OUT)
    group, on, off, into = _compared(city, path, use, group)
    base = np.nan_to_num(path, nan=0) - s.TO_CALENDAR - 1
    on = on[(base[on] >= y0) & (base[on] + 1 <= y1)]
    opened = np.where(np.isnan(g), 9999, g) - s.TO_CALENDAR
    changes = []
    for b in np.unique(base[on]).astype(int):
        y, rows = outcome(b), np.where(base[on] == b)[0]
        span = np.arange(b + 1, (y1 if after is None else min(y1, b + 1 + after)) + 1)
        dy = y[:, span - outcome.first].mean(1) - y[:, b - outcome.first]
        dd = (opened[:, None] <= span[None, :]).mean(1) - (opened <= b)
        changes += [('y', rows, dy[on[rows]], dy[off]), ('d', rows, dd[on[rows]], dd[off])]
    parts = _collect(changes, group, on, off, into, city, draws, seed, clusters, None)
    reduced = Draws({h: parts[h]['y'] for h in clusters}, on_line=len(on), cells=len(on) + len(off))
    if only_reduced_form:
        return reduced
    first = Draws({h: parts[h]['d'] for h in clusters})
    ratio = Draws({h: parts[h]['y'] / parts[h]['d'] for h in clusters}, on_line=len(on),
                  cells=len(on) + len(off), first_stage=first.est, first_stage_se=first.se,
                  F=(first.est / first.se) ** 2 if first.se > 0 else np.nan, reduced=reduced.est, reduced_se=reduced.se)
    ratio.path_years = path
    return ratio


def distance_iv(panel, city, segments=None, kind='filing', weight='cell', sample=None, draws=999, seed=23):
    """Share of the businesses of 1392 still filing in each later year on the log distance to the
    nearest station, instrumented by the log distance to the nearest open straight line.

    District by year averages are removed.  Effects: percent change in the share when the distance
    is halved.  Distances below 250 m are set to 250 m."""
    b = panel.first
    count = panel.number(b, kind)
    n = count[:, 0]
    use = (n >= s.MIN_BUSINESSES) & (city.to_anchor > 1000) & (True if sample is None else sample)
    i = np.where(use)[0]
    lines = distance_to_segments(city.xy, city.segments if segments is None else segments)
    _, district = np.unique(city.district[i], return_inverse=True)
    into = sparse.csr_matrix((np.ones(len(i)), (np.arange(len(i)), district)))
    size = np.ones(len(i)) if weight == 'cell' else n[i]

    def station(t):
        return np.maximum(city.to_station[:, city.old | (city.year <= t + s.TO_CALENDAR)].min(1), 250)

    def line(t):
        open_ = city.line_year <= t + s.TO_CALENDAR
        return np.maximum(np.minimum(city.to_old, lines[:, open_].min(1) if open_.any() else np.inf), 250)

    steps = []
    for t in panel.years[1:]:
        x = -(np.log(station(t)) - np.log(station(b)))[i] / np.log(2)
        q = -(np.log(line(t)) - np.log(line(b)))[i] / np.log(2)
        if np.ptp(x) or np.ptp(q):
            steps.append((count[i, t - b] / n[i], x, q))
    out = {}
    for how in BOTH:
        o = draw_weights(_labels(city, i, how, None), draws, seed) * size
        total = o @ into
        net = lambda v: v[None, :] - ((o * v) @ into / total)[:, district]
        zy = zx = zz = xy = xx = level = 0
        for y, x, q in steps:
            dy, dx, dq = net(y), net(x), net(q)
            zy, zx, zz = zy + (o * dq * dy).sum(1), zx + (o * dq * dx).sum(1), zz + (o * dq * dq).sum(1)
            xy, xx = xy + (o * dx * dy).sum(1), xx + (o * dx * dx).sum(1)
            level = level + (o * y).sum(1) / o.sum(1) / len(steps)
        out[how] = dict(iv=100 * zy / zx / level, plain=100 * xy / xx / level, reduced=100 * zy / zz / level, first=zx / zz)
    pick = lambda k: Draws({h: out[h][k] for h in BOTH}, cells=len(i))
    first = pick('first')
    iv = pick('iv')
    iv.info.update(first_stage=first.est, F=(first.est / first.se) ** 2 if first.se > 0 else np.nan)
    return iv, pick('plain'), pick('reduced')
