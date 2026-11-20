"""Callaway-Sant'Anna (2021) staggered DiD, unconditional (no covariates).
Control: never-treated. Base period: varying (pre) / g-1 (post). Anticipation 0.
Inference: multiplier bootstrap (Rademacher) on unit-level influence functions,
which equals clustering by cell. Aggregations: simple, event, with weight-IF terms
following the `did` R package.
"""
import numpy as np, pandas as pd


def _wide(df, unit, time, y):
    W = df.pivot(index=unit, columns=time, values=y).sort_index()
    return W


def att_gt(df, unit, time, y, gcol, B=999, seed=1, balanced=True, control='never', antic=0, base_period='varying'):
    W = _wide(df, unit, time, y)
    G = df.drop_duplicates(unit).set_index(unit)[gcol].reindex(W.index).values.astype(float)
    if balanced:
        keep = ~W.isna().any(axis=1).values
        W, G = W[keep], G[keep]
    T = np.array(W.columns, dtype=float)
    Y = W.values
    N = len(G)
    never = np.isnan(G)
    groups = np.array(sorted(set(G[~never]) & set(T[1:])))  # cohorts with a pre period inside panel
    res, IFs = [], []
    for g in groups:
        gi = (G == g)
        pg = gi.mean()
        for ti, t in enumerate(T):
            if ti == 0 and base_period == 'varying':
                continue
            if t < g - antic and base_period == 'varying':
                b = T[ti - 1]
            else:
                b = g - 1 - antic
            if t == b:
                continue
            if b not in T:
                continue
            bi = int(np.where(T == b)[0][0])
            if control == 'never':
                cm = never
            else:  # not-yet-treated at max(t,b) (incl. never-treated, if any)
                cm = never | (np.nan_to_num(G, nan=np.inf) > max(t, b))
                cm = cm & ~gi
            if cm.sum() == 0:
                continue
            pc = cm.mean()
            dY = Y[:, ti] - Y[:, bi]
            mg = dY[gi].mean(); mc = dY[cm].mean()
            att = mg - mc
            IF = np.zeros(N)
            IF[gi] = (dY[gi] - mg) / pg
            IF[cm] = -(dY[cm] - mc) / pc
            res.append(dict(g=g, t=t, e=t - g, att=att, n_g=int(gi.sum()), pg=pg))
            IFs.append(IF)
    R = pd.DataFrame(res)
    IF = np.array(IFs).T  # N x K
    rng = np.random.default_rng(seed)
    xi = rng.choice([-1.0, 1.0], size=(B, N))
    boot = xi @ IF / N  # B x K  (deviation of each ATT)
    R['se'] = boot.std(axis=0, ddof=1)
    out = dict(R=R, IF=IF, boot=boot, N=N, G=G, T=T, units=W.index.values)
    return out


def _agg(out, mask, w_raw, Gvec):
    """aggregate ATT(g,t) over mask with weights proportional to pg; include weight IF."""
    R, IF, N = out['R'], out['IF'], out['N']
    idx = np.where(mask)[0]
    if len(idx) == 0:
        return np.nan, np.nan, None
    pg = R['pg'].values[idx]
    w = pg / pg.sum()
    theta = (w * R['att'].values[idx]).sum()
    # weight influence function (did::compute.aggte wif)
    G = out['G']
    gk = R['g'].values[idx]
    ind = np.stack([(G == g).astype(float) for g in gk], axis=1)  # N x k
    if1 = (ind - pg) / pg.sum()
    if2 = np.outer((ind - pg).sum(axis=1), pg) / pg.sum() ** 2
    wif = if1 - if2
    IFa = IF[:, idx] @ w + wif @ R['att'].values[idx]
    return theta, IFa


def aggregate(out, B=999, seed=2, emin=-5, emax=8):
    R = out['R']; N = out['N']
    rng = np.random.default_rng(seed)
    xi = rng.choice([-1.0, 1.0], size=(B, N))
    rows = []
    post = (R['t'] >= R['g']).values
    th, IFa = _agg(out, post, None, None)
    bs = xi @ IFa / N
    rows.append(dict(kind='simple', e=np.nan, att=th, se=bs.std(ddof=1)))
    # event study
    evIF = []
    for e in sorted(R['e'].unique()):
        if e < emin or e > emax:
            continue
        th, IFe = _agg(out, (R['e'] == e).values, None, None)
        bs = xi @ IFe / N
        rows.append(dict(kind='event', e=e, att=th, se=bs.std(ddof=1)))
        evIF.append((e, IFe))
    # average of pre-period event coefficients (e<=-2 not defined w/ varying base: use e<0)
    pre = [IFe for e, IFe in evIF if e < 0]
    pre_e = [r for r in rows if r['kind'] == 'event' and r['e'] < 0]
    if pre:
        th = np.mean([r['att'] for r in pre_e])
        IFp = np.mean(pre, axis=0)
        bs = xi @ IFp / N
        rows.append(dict(kind='pre_avg', e=np.nan, att=th, se=bs.std(ddof=1)))
        # joint Wald test on pre coefficients
        Bm = np.stack([xi @ I / N for I in pre], axis=1)
        V = np.cov(Bm, rowvar=False)
        b = np.array([r['att'] for r in pre_e])
        try:
            wald = float(b @ np.linalg.pinv(np.atleast_2d(V)) @ b)
        except Exception:
            wald = np.nan
        from scipy import stats
        rows.append(dict(kind='pre_wald_p', e=len(b), att=wald,
                         se=1 - stats.chi2.cdf(wald, len(b))))
    # dynamic average over post e in [0, emax]
    posts = [IFe for e, IFe in evIF if e >= 0]
    post_e = [r for r in rows if r['kind'] == 'event' and r['e'] >= 0]
    if posts:
        th = np.mean([r['att'] for r in post_e]); IFp = np.mean(posts, axis=0)
        rows.append(dict(kind='dynamic_avg', e=np.nan, att=th, se=(xi @ IFp / N).std(ddof=1)))
    A = pd.DataFrame(rows)
    A['lo'] = A['att'] - 1.96 * A['se']; A['hi'] = A['att'] + 1.96 * A['se']
    A.loc[A.kind == 'pre_wald_p', ['lo', 'hi']] = np.nan
    return A


def run(df, unit, time, y, gcol, B=999, emin=-5, emax=8, control='never', antic=0):
    out = att_gt(df, unit, time, y, gcol, B=B, control=control, antic=antic)
    return out, aggregate(out, B=B, emin=emin, emax=emax)


def simple_if(out):
    """simple ATT and its influence function (incl. weight IF)."""
    R = out['R']
    return _agg(out, (R['t'] >= R['g']).values, None, None)


def wald_did(d, unit, time, y, dcol, zcol, B=999, seed=7, control='never'):
    """Wald-DiD: CS reduced form of y on instrument timing zcol / CS first stage of treatment dummy dcol."""
    o_rf = att_gt(d, unit, time, y, zcol, B=2, control=control)
    o_fs = att_gt(d, unit, time, dcol, zcol, B=2, control=control)
    rf, IFr = simple_if(o_rf); fs, IFf = simple_if(o_fs)
    N = o_rf['N']
    rng = np.random.default_rng(seed); xi = rng.choice([-1.0, 1.0], size=(B, N))
    w = rf / fs
    IFw = (IFr - w * IFf) / fs
    se = lambda I: (xi @ I / N).std(ddof=1)
    return dict(rf=rf, rf_se=se(IFr), fs=fs, fs_se=se(IFf), wald=w, wald_se=se(IFw), N=N,
                n_z=int((~np.isnan(o_rf['G'])).sum()))
