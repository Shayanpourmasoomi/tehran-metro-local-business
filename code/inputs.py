"""Cells, stations and straight lines, and who is served by a new station and when."""
import numpy as np
import pandas as pd

import settings as s


class City:
    """The 2,720 cells of 500 m, the stations and the distances between them."""

    def __init__(self):
        cells = pd.read_csv(s.DATA / 'cells.csv').sort_values('grid_id').reset_index(drop=True)
        self.cells = cells
        self.id = cells.grid_id.values
        self.n = len(cells)
        self.xy = cells[['x', 'y']].values
        self.district = cells.district.values.astype(int)
        self.km = cells.km_to_centre.values
        self.stations = pd.read_csv(s.DATA / 'stations.csv')
        self.sxy = self.stations[['x', 'y']].values
        self.old = self.stations.old.values.astype(bool)             # opened before 2015
        self.year = self.stations.year_in_operation.values.astype(float)
        self.line = self.stations.line.values.astype(int)
        self.to_station = np.sqrt(((self.xy[:, None, :] - self.sxy[None]) ** 2).sum(2))
        self.catchment = self.to_station.argmin(1)                   # nearest station
        self.to_old = self.to_station[:, self.old].min(1)
        self.to_any = self.to_station.min(1)
        self.draw(pd.read_csv(s.DATA / 'straight_lines.csv'))

    def draw(self, lines):
        """Takes a list of straight segments; columns line, year and the end points x0, y0, x1, y1."""
        self.lines = lines
        self.segments = lines[['x0', 'y0', 'x1', 'y1']].values.astype(float)
        self.line_year = lines.year.values.astype(float)
        self.line_of_segment = lines.line.values.astype(int)
        anchors = np.unique(np.r_[self.segments[:, :2], self.segments[:, 2:]], axis=0)
        self.to_anchor = np.sqrt(((self.xy[:, None, :] - anchors[None]) ** 2).sum(2)).min(1)
        return self

    def position(self, grid_id):
        """Row numbers of the cells with these identifiers."""
        return pd.Series(np.arange(self.n), index=self.id).reindex(grid_id).values


LEFT_OUT = -1.0


def served(city, radius=s.R_MAIN, clear=s.CLEAR, last=2024, only=None, drop=None,
           stations=None, years=None, old=None):
    """Calendar year in which each cell gets its first new station within `radius`.

    nan  = never served (no station within `clear` metres)
    -1   = left out: near a station opened before 2015, near a station but not within
           `radius`, or first served after `last`
    only, drop = lists of metro lines to keep or to leave out
    """
    d = city.to_station if stations is None else stations
    years = city.year if years is None else years
    old = city.old if old is None else old
    near = d <= radius
    when = np.where(near & ~old, years, np.inf)
    g = when.min(1)
    first = np.where(when == g[:, None], d, np.inf).argmin(1)
    out = np.where(np.isinf(g), np.nan, g)
    if clear:
        out[np.isnan(out) & (d.min(1) <= clear)] = LEFT_OUT
    out[(near & old).any(1)] = LEFT_OUT
    out[out > last] = LEFT_OUT
    line = city.line[first]
    treated = np.isfinite(out) & (out > 0)
    if only is not None:
        out[treated & ~np.isin(line, only)] = LEFT_OUT
    if drop is not None:
        out[treated & np.isin(line, drop)] = LEFT_OUT
    return out


def distance_to_segments(xy, segments):
    """Distance from each point to each straight segment."""
    p, a, b = xy[:, None, :], segments[None, :, :2], segments[None, :, 2:]
    ab = b - a
    t = np.clip(((p - a) * ab).sum(2) / (ab ** 2).sum(2), 0, 1)
    return np.sqrt(((a + t[..., None] * ab - p) ** 2).sum(2))


def on_line(city, radius, keep=None, segments=None):
    """Year in which a straight line within `radius` of the cell opened (nan = on no line)."""
    d = distance_to_segments(city.xy, city.segments if segments is None else segments)
    year = city.line_year.copy()
    if keep is not None:
        year = np.where(np.isin(city.line_of_segment, keep), year, np.inf)
    z = np.where(d <= radius, year[None, :], np.inf).min(1)
    return np.where(np.isinf(z), np.nan, z)


def shift_segments(city, rng, low=3000, high=5000):
    """Every straight segment moved sideways by 3 to 5 km."""
    out = city.segments.copy()
    for i, (x0, y0, x1, y1) in enumerate(city.segments):
        normal = np.array([-(y1 - y0), x1 - x0])
        move = normal / np.hypot(*normal) * rng.uniform(low, high) * rng.choice([-1, 1])
        out[i] = [x0 + move[0], y0 + move[1], x1 + move[0], y1 + move[1]]
    return out


def bands(x, k):
    """Groups of equal size, 0 to k-1."""
    return pd.qcut(pd.Series(x), k, labels=False, duplicates='drop').values.astype(int)


class Outcome:
    """Function of the base year that returns an array [cell, tax year]; `first` is its first tax year."""

    def __init__(self, function, first):
        self.function, self.first = function, first
        self.kept = {}

    def __call__(self, base):
        if base not in self.kept:
            self.kept[base] = self.function(base)
        return self.kept[base]


def fixed(array, first):
    """An outcome that is the same for every base year."""
    return Outcome(lambda base: array, first)


class Panel:
    """Counts of businesses by cell, kept as arrays [base year, cell, tax year]."""

    def __init__(self, name):
        z = np.load(s.PANELS / f'{name}.npz')
        self.years = z['years']
        self.first = int(self.years[0])
        self.filers = z['filers'].astype(float)
        self.counts = {k: z[k] for k in z.files if k not in ('years', 'filers')}

    def number(self, base, kind='on_file'):
        """Businesses of the group fixed in `base` that are still there in each year."""
        return self.counts[kind][base - self.first].astype(float)

    def log(self, kind='on_file'):
        """Outcome of the paper: 100 log(1 + businesses of the base year still there)."""
        return Outcome(lambda base: 100 * np.log1p(self.number(base, kind)), self.first)

    def total(self):
        """100 log(1 + number of businesses filing), whenever they first filed."""
        return fixed(100 * np.log1p(self.filers), self.first)

    def per_hundred(self, which):
        """Businesses in each year per 100 businesses of the base year: `stayers` (first return by
        the base year), `newcomers` or `all`."""
        def f(base):
            start = self.filers[:, base - self.first]
            stay = self.number(base, 'on_file')
            y = {'stayers': stay, 'newcomers': self.filers - stay, 'all': self.filers}[which]
            with np.errstate(divide='ignore', invalid='ignore'):
                return np.where((start >= s.MIN_BUSINESSES)[:, None], 100 * y / start[:, None], np.nan)
        return Outcome(f, self.first)

    def sample(self, minimum=s.MIN_BUSINESSES, year=None):
        return self.filers[:, (year or self.first) - self.first] >= minimum
