"""Attributable risk and minimum-risk exposure from a fitted DLNM.

These functions are not part of the R package ``dlnm``; they port the
reference R functions that Antonio Gasparrini publishes alongside his
papers and that most temperature-mortality studies copy:

- :func:`attrdl` ports ``attrdl.R`` (Gasparrini & Leone, *BMC Medical
  Research Methodology* 2014, "Attributable risk from distributed lag
  models"), computing attributable fractions and numbers from the backward
  or forward perspective, with empirical confidence intervals by parametric
  simulation of the coefficients.
- :func:`findmin` ports ``findmin.R`` (Tobías, Armstrong & Gasparrini,
  *Epidemiology* 2017, "Investigating uncertainty in the minimum mortality
  temperature"), locating the minimum of the overall cumulative
  exposure-response curve and its simulation-based uncertainty.

Built on top of them, :func:`mmt` and :func:`attr_table` give the summaries
reported in practice: the minimum mortality temperature with its interval
and percentile, and attributable numbers/fractions for total, cold and heat
(and, optionally, extreme and moderate ranges), whose intervals all come from
one set of simulated coefficients. Under the backward perspective the
components do not sum to the total, because each day's fraction combines its
whole lag history on a scale that does not add. Under the forward
perspective they do.
"""

from __future__ import annotations

from dataclasses import dataclass

import warnings

import numpy as np

from ._messages import check_percentiles
from ._rcompat import quantile7
from .core import CrossBasis, OneBasis, onebasis
from .lag import lag_matrix, seqlag
from .predict import _resolve_coef, mkXpred, mkat

__all__ = ["attrdl", "findmin", "mmt", "attr_table", "simulate_coef", "MMTResult"]


# ----------------------------------------------------------------------------
def simulate_coef(coef, vcov, nsim: int = 5000, seed=None, normals=None,
                  eigvecs=None) -> np.ndarray:
    """Draw ``nsim`` coefficient vectors from N(coef, vcov).

    Uses the eigen-decomposition square root of ``vcov``, as ``MASS::mvrnorm``
    does in the R reference code. Returns an array of shape ``(k, nsim)``.

    Parameters
    ----------
    normals : (nsim, k) array, optional
        Standard normal deviates to use instead of drawing new ones (``nsim``
        and ``seed`` are then ignored).
    eigvecs : (k, k) array, optional
        The eigenvectors to use, columns ordered by decreasing eigenvalue. Pass
        R's ``eigen(vcov, symmetric = TRUE)$vectors`` together with R's normal
        deviates to reproduce R's draws exactly.
    coef : array_like
        Estimated coefficients.
    vcov : array_like
        Their covariance matrix.
    nsim : int
        Number of draws.
    seed : int, optional

    Returns
    -------
    ndarray
        Shape ``(k, nsim)``, one column per draw.

    Notes
    -----
    An eigenvector is defined only up to its sign, and different LAPACK
    routines and builds choose differently. The same normal deviates
    therefore give different draws unless the eigenvectors agree too:
    ``normals=`` alone does **not** reproduce R's draws in general, and needs
    ``eigvecs=``. Without ``eigvecs``, the sign of each eigenvector is fixed so
    that its largest entry is positive, which makes a seeded run give the same
    draws on any platform. To replay R's simulated coefficients directly,
    ``attrdl(..., coefsim=)`` also takes them as they are.

    The result is ``(k, nsim)``: one *column* per simulation. ``MASS::mvrnorm``
    returns the transpose, so a loop written as R's ``coefsim[s, ]`` becomes
    ``simulate_coef(...)[:, s]``.

    Examples
    --------
    >>> import dlnmpy as dl
    >>> draws = dl.simulate_coef([0.1, 0.2], [[0.01, 0], [0, 0.04]], nsim=1000, seed=1)
    >>> draws.shape
    (2, 1000)
    """
    coef = np.asarray(coef, dtype=float).ravel()
    vcov = np.asarray(vcov, dtype=float)
    if normals is not None:
        Z = np.asarray(normals, dtype=float)
        if Z.ndim != 2 or Z.shape[1] != coef.size:
            raise ValueError(f"'normals' must have shape (nsim, {coef.size}), got {Z.shape}")
    else:
        Z = np.random.default_rng(seed).standard_normal((nsim, coef.size))
    return _coefsim_from_normals(coef, vcov, Z, eigvecs)


def _coefsim_from_normals(coef, vcov, Z, eigvecs=None) -> np.ndarray:
    """``coef + V^{1/2} Z'`` with the eigen square root (R: eigen$vectors %*%
    diag(sqrt(values)) %*% t(X)). ``Z`` is (nsim, k)."""
    if eigvecs is not None:
        U = np.asarray(eigvecs, dtype=float)
        if U.shape != vcov.shape:
            raise ValueError(f"'eigvecs' must have shape {vcov.shape}, got {U.shape}")
        w = np.einsum("ij,jk,ki->i", U.T, vcov, U)        # eigenvalues in U's order
    else:
        w, U = np.linalg.eigh(vcov)
        # R's eigen() returns values in decreasing order; match that ordering
        order = np.argsort(w)[::-1]
        w, U = w[order], U[:, order]
        # fix each sign so the draws do not depend on the LAPACK build
        big = np.argmax(np.abs(U), axis=0)
        U = U * np.where(U[big, np.arange(U.shape[1])] < 0, -1.0, 1.0)
    w = np.maximum(w, 0)
    return coef[:, None] + U @ (np.sqrt(w)[:, None] * Z.T)


def _xpred_all(basis, at, cen):
    """Sum over lags of the (centred) prediction basis for the rows of ``at``."""
    predlag = seqlag(basis.lag) if isinstance(basis, CrossBasis) else np.array([0.0])
    n = at.shape[0]
    predvar = np.arange(n, dtype=float)
    X = mkXpred(basis, at, predvar, predlag, cen)
    Xall = np.zeros((n, X.shape[1]))
    for i in range(len(predlag)):
        Xall += X[i * n:(i + 1) * n]
    return Xall


# ----------------------------------------------------------------------------
def attrdl(x, basis, cases, model=None, coef=None, vcov=None, model_link=None,
           type: str = "af", dir: str = "back", tot: bool = True, cen=None,
           range=None, sim: bool = False, nsim: int = 5000, seed=None,
           coefsim=None, name: str = "cb", group=None):
    """Attributable fraction or number from a DLNM (port of ``attrdl.R``).

    Parameters
    ----------
    x : array_like
        Exposure series, or (``dir="back"`` only) a matrix of lagged exposures.
    basis : CrossBasis
        The cross-basis built from ``x``.
    cases : array_like
        Daily cases (vector), or (``dir="forw"`` only) a matrix of future
        cases.
    model, coef, vcov, model_link
        As in :func:`dlnmpy.crosspred`. The link must be log or logit.
        ``coef``/``vcov`` may also be *reduced* estimates for the predictor
        space (from :func:`crossreduce`), in which case only ``dir="forw"``
        is allowed.
    type : {"af", "an"}
        Attributable fraction or attributable number.
    dir : {"back", "forw"}
        Backward perspective (risk at time t attributed to past exposures)
        or forward perspective (exposure at time t contributes to future
        cases).
    tot : bool
        Return the total over the series (True) or the daily contributions.
    cen : float
        Counterfactual reference exposure (e.g. the minimum mortality
        temperature). Falls back to the centring stored in ``basis``.
    range : (float, float), optional
        Only exposures within this range contribute; others are set to
        ``cen`` (null risk). Use it for cold/heat or extreme ranges.
    sim : bool
        With ``tot=True``, return ``nsim`` simulated totals (for empirical
        intervals) instead of the point estimate.
    nsim : int
        Number of simulated coefficient vectors.
    seed, coefsim
        Random seed, or an explicit ``(k, nsim)`` matrix of simulated
        coefficients (e.g. from :func:`simulate_coef`) to share across calls.
    name : str
        Name of the basis columns in the model.
    group : array_like, optional
        Group labels of the same length as ``x`` when ``basis`` was built
        with ``group=`` (several series stacked). Lagged exposures are then
        formed within groups, as the cross-basis was, so the first ``lag``
        rows of every series are excluded. Without it the lags would run
        across the boundary from one series into the next. (The reference
        ``attrdl.R`` has no such argument.) The total is one pooled
        fraction, ``sum(an) / sum(cases)`` over the rows with a complete
        lag history, applied to all cases; it is not the sum of per-group
        totals, which weight each group by its own ratio of all cases to
        cases with a complete history. The two differ by a fraction of a
        percent when the first ``lag`` days of a series are unusual.

    Returns
    -------
    float or ndarray
        The total, the daily contributions (``tot=False``), or ``nsim`` simulated
        totals (``sim=True``).

    Examples
    --------
    >>> import dlnmpy as dl
    >>> df = dl.datasets.chicago_nmmaps()
    >>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
    >>> cen = fit.mmt(seed=1).mmt
    >>> af = dl.attrdl(df.temp, fit.cb, df.death, fit.model, cen=cen, name="cb")
    >>> round(100 * af, 2)                    # per cent of deaths attributable to temperature
    8.19
    >>> heat = dl.attrdl(df.temp, fit.cb, df.death, fit.model, cen=cen, name="cb",
    ...                  range=(cen, 100), type="an")
    >>> round(heat)                           # deaths attributable to heat
    994
    """
    if type not in ("an", "af"):
        raise ValueError("'type' must be 'an' or 'af'")
    out = _attr_core(x, basis, cases, model, coef, vcov, model_link, dir, tot, cen, range,
                     sim, nsim, seed, coefsim, name, group)
    if sim:
        return out["ansim"] if type == "an" else out["afsim"]
    return out["an"] if type == "an" else out["af"]


def _attr_core(x, basis, cases, model, coef, vcov, model_link, dir, tot, cen, range,
               sim, nsim, seed, coefsim, name, group=None):
    if dir not in ("back", "forw"):
        raise ValueError("'dir' must be 'back' or 'forw'")
    if not isinstance(basis, CrossBasis):
        raise TypeError("'basis' must be a CrossBasis")
    if group is not None:
        group = np.asarray(group)
        if group.shape[0] != np.shape(x)[0]:
            raise ValueError("'group' and 'x' must have the same length")
    elif basis.group is not None and np.ndim(x) == 1:
        warnings.warn("the cross-basis was built with 'group' but attrdl() was not given one: "
                      "lagged exposures will run across group boundaries. Pass group=.",
                      UserWarning, stacklevel=3)
    if cen is None:
        cen = basis.argvar.get("cen")
    if cen is None:
        raise ValueError("'cen' must be provided")
    cen = float(cen)

    x = np.asarray(x, dtype=float)
    if range is not None:
        x = x.copy()
        x[(x < range[0]) | (x > range[1])] = cen

    lag = basis.lag
    nlag = int(lag[1] - lag[0]) + 1
    if x.ndim == 1:
        at = lag_matrix(x, seqlag(lag), group=group) if dir == "back" else np.tile(x[:, None], (1, nlag))
    else:
        if dir == "forw":
            raise ValueError("'x' must be a vector when dir='forw'")
        if x.shape[1] != nlag:
            raise ValueError("dimension of 'x' not compatible with 'basis'")
        at = x

    cases = np.asarray(cases, dtype=float)
    if cases.shape[0] != at.shape[0]:
        raise ValueError("'x' and 'cases' not consistent")
    if cases.ndim == 2 and cases.shape[1] > 1:
        if dir == "back":
            raise ValueError("'cases' must be a vector if dir='back'")
        if cases.shape[1] != nlag:
            raise ValueError("dimension of 'cases' not compatible")
        den = float(np.nansum(np.nanmean(cases, axis=1)))
        cases = np.mean(cases, axis=1)  # NaN if any lag missing, as in R rowMeans
    else:
        cases = cases.ravel()
        den = float(np.nansum(cases))
        if dir == "forw":
            fut = lag_matrix(cases, -seqlag(lag), group=group)
            cases = np.mean(fut, axis=1)

    # coefficients (full cross-basis or reduced predictor-space estimates)
    if model is not None:
        coef, vcov, model_link, _ = _resolve_coef(basis, model, None, None, model_link, name, "cb")
        if model_link not in ("log", "logit"):
            raise ValueError("'model' must have a log or logit link function")
    else:
        if coef is None or vcov is None:
            raise ValueError("At least 'model' or 'coef'-'vcov' must be provided")
        coef = np.asarray(coef, dtype=float).ravel()
        vcov = np.atleast_2d(np.asarray(vcov, dtype=float))
    typebasis = "one" if coef.size != basis.ncol else "cb"

    if typebasis == "cb":
        Xall = _xpred_all(basis, at, cen)
    else:
        if dir == "back":
            raise ValueError("only dir='forw' allowed for reduced estimates")
        av = dict(basis.argvar)
        fun = av.pop("fun")
        av.pop("cen", None)
        ob = onebasis(x, fun, **av)
        Xall = mkXpred(ob, x, x, np.array([0.0]), cen)
    if coef.size != Xall.shape[1]:
        raise ValueError("arguments 'basis' do not match 'model' or 'coef'-'vcov'")
    if vcov.shape != (coef.size, coef.size):
        raise ValueError("arguments 'coef' and 'vcov' do not match")

    af = 1 - np.exp(-(Xall @ coef))
    an = af * cases
    if tot:
        isna = np.isnan(an)
        af = float(np.sum(an[~isna]) / np.sum(cases[~isna]))
        an = af * den

    out = {"af": af, "an": an}
    if sim and not tot:
        raise ValueError("simulation samples only returned for tot=True")
    if sim:
        if coefsim is None:
            coefsim = simulate_coef(coef, vcov, nsim, seed)
        coefsim = np.asarray(coefsim, dtype=float)
        ani = (1 - np.exp(-(Xall @ coefsim))) * cases[:, None]
        ok = ~np.isnan(ani[:, 0])  # same missing pattern for every draw
        out["afsim"] = np.sum(ani[ok], axis=0) / np.sum(cases[ok])
        out["ansim"] = out["afsim"] * den
    return out


# ----------------------------------------------------------------------------
def findmin(basis, model=None, coef=None, vcov=None, at=None, from_=None, to=None,
            by=None, sim: bool = False, nsim: int = 5000, seed=None, coefsim=None,
            name: str = "cb"):
    """Minimum of the overall cumulative exposure-response curve (port of
    ``findmin.R``).

    Returns the predictor value at which the curve is lowest over the grid
    ``at`` (or ``from_``/``to``/``by``, default step 0.1 over the range). With
    ``sim=True`` returns ``nsim`` minima from simulated coefficients, whose
    quantiles give an empirical confidence interval.

    Parameters
    ----------
    basis : CrossBasis
        The cross-basis that went into the model.
    model : fitted model, optional
        Anything with named ``params`` and ``cov_params()``.
    coef, vcov : array_like, optional
        Coefficients and covariance matrix, instead of ``model``.
    at, from_, to, by : optional
        Exposure grid to search.
    sim : bool
        Return the minimum of each simulated curve.
    nsim : int
        Number of simulated coefficient vectors.
    seed : int, optional
        Seed, for intervals that are the same on every run.
    coefsim : (k, nsim) array, optional
        Draws to use instead of new ones.
    name : str
        Name of the basis columns in the model.

    Returns
    -------
    float or ndarray
        The minimum, or ``nsim`` simulated minima.

    Examples
    --------
    >>> import dlnmpy as dl
    >>> df = dl.datasets.chicago_nmmaps()
    >>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
    >>> round(dl.findmin(fit.cb, fit.model, from_=0, to=30, name="cb"), 1)
    23.9
    """
    if not isinstance(basis, (CrossBasis, OneBasis)):
        raise TypeError("'basis' must be a CrossBasis or OneBasis")
    one = isinstance(basis, OneBasis)
    lag = np.array([0, 0]) if one else basis.lag
    kind = "one" if one else "cb"
    coef, vcov, _, _ = _resolve_coef(basis, model, coef, vcov, None, name, kind)
    if by is None and at is None:
        by = 0.1
    at = mkat(at, from_, to, by, basis.range, lag, 1)
    if at.ndim == 2:
        raise ValueError("'at' must be a vector")
    predlag = seqlag(lag)
    X = mkXpred(basis, at, at, predlag, None)
    n = at.size
    Xall = np.zeros((n, X.shape[1]))
    for i in np.arange(len(predlag)):
        Xall += X[i * n:(i + 1) * n]
    pred = Xall @ coef
    if not sim:
        return float(at[int(np.argmin(pred))])
    if coefsim is None:
        coefsim = simulate_coef(coef, vcov, nsim, seed)
    predsim = Xall @ np.asarray(coefsim, dtype=float)
    return at[np.argmin(predsim, axis=0)]


# ----------------------------------------------------------------------------
@dataclass
class MMTResult:
    """Minimum mortality (risk) exposure with simulation-based uncertainty.

    Attributes
    ----------
    mmt : float
        The estimate, in the units of the exposure.
    low, high : float
        Limits of the interval.
    percentile : float or None
        Where the estimate lies in the exposure distribution, from 0 to 100.
    ci_level : float
    sims : ndarray
        The simulated minima.
    """

    mmt: float
    low: float
    high: float
    percentile: float | None
    ci_level: float
    sims: np.ndarray

    def __repr__(self):
        pct = "" if self.percentile is None else f", percentile={self.percentile:.1f}"
        return (f"MMTResult(mmt={self.mmt:.2f}, {int(self.ci_level * 100)}% CI "
                f"({self.low:.2f}, {self.high:.2f}){pct})")


def mmt(basis, model=None, coef=None, vcov=None, x=None, from_=None, to=None, by=0.1,
        percentiles=(1, 99), ci_level: float = 0.95, nsim: int = 5000, seed=None,
        coefsim=None, name: str = "cb") -> MMTResult:
    """Minimum mortality temperature (or minimum-risk exposure) with an
    empirical confidence interval.

    The search is restricted to the ``percentiles`` of the exposure
    distribution ``x`` (default 1st to 99th, as is common practice, to avoid
    spurious minima in the sparse tails), unless ``from_``/``to`` are given.
    ``x`` is also used to report the percentile of the MMT.

    Parameters
    ----------
    basis : CrossBasis
        The cross-basis that went into the model.
    model : fitted model, optional
        Anything with named ``params`` and ``cov_params()``.
    coef, vcov : array_like, optional
        Coefficients and covariance matrix, instead of ``model``.
    x : array_like, optional
        The exposure series, for the search range and the percentile.
    from_, to : float, optional
        Search limits, instead of ``percentiles``.
    by : float
        Step of the search grid.
    percentiles : (float, float)
        Search limits as percentiles of ``x``, from 0 to 100.
    ci_level : float
    nsim : int
        Number of simulated coefficient vectors.
    seed : int, optional
        Seed, for intervals that are the same on every run.
    coefsim : (k, nsim) array, optional
        Draws to use instead of new ones.
    name : str
        Name of the basis columns in the model.

    Returns
    -------
    MMTResult
        With ``mmt``, ``low``, ``high`` and ``percentile``.

    Examples
    --------
    >>> import dlnmpy as dl
    >>> df = dl.datasets.chicago_nmmaps()
    >>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
    >>> dl.mmt(fit.cb, fit.model, x=df.temp, seed=1, name="cb")
    MMTResult(mmt=23.90, 95% CI (22.60, 28.60), percentile=90.6)
    """
    if x is not None:
        x = np.asarray(x, dtype=float)   # once, so a list works with from_/to given
    if x is not None and (from_ is None or to is None):
        check_percentiles(percentiles)
        lo, hi = quantile7(x, np.asarray(percentiles) / 100)
        from_ = lo if from_ is None else from_
        to = hi if to is None else to
    kw = dict(model=model, coef=coef, vcov=vcov, from_=from_, to=to, by=by, name=name)
    point = findmin(basis, **kw)
    sims = findmin(basis, sim=True, nsim=nsim, seed=seed, coefsim=coefsim, **kw)
    a = (1 - ci_level) / 2
    low, high = np.quantile(sims, [a, 1 - a])
    pct = None
    if x is not None:
        xx = x[~np.isnan(x)]
        pct = float(100 * np.mean(xx <= point))
    return MMTResult(float(point), float(low), float(high), pct, ci_level, sims)


# ----------------------------------------------------------------------------
def attr_table(x, basis, cases, model=None, coef=None, vcov=None, model_link=None,
               cen=None, dir: str = "back", extreme_percentiles=(2.5, 97.5),
               ci_level: float = 0.95, nsim: int = 5000, seed=None, name: str = "cb", group=None):
    """Attributable numbers and fractions for total, cold and heat (and
    extreme/moderate components), with empirical confidence intervals.

    ``cen`` is the reference (typically the MMT from :func:`mmt`). Cold is
    the range below ``cen``, heat above; "extreme" ranges lie beyond the
    given percentiles of ``x`` and "moderate" between them and ``cen``.
    All components use the same simulated coefficients. Note that cold and
    heat do not sum exactly to the total: the fraction is ``1 - exp(-sum)``
    over lags, which is not additive (the R reference behaves the same).
    Returns a pandas DataFrame with columns ``component``, ``range``,
    ``an``, ``an_low``, ``an_high``, ``af``, ``af_low``, ``af_high``.

    A day exactly at a percentile cut-off counts in the extreme range only,
    so the extreme and moderate components partition the days of each side.
    (Two closed ranges, as in calls of ``attrdl.R`` with ``range=``, count
    such days twice.)

    If ``cen`` lies beyond one of the extreme percentiles the corresponding
    "moderate" range is empty and the "extreme" range is cut at ``cen``,
    so that no component straddles the reference. ``group`` is as in
    :func:`attrdl`.

    Parameters
    ----------
    x : array_like
        The exposure series the cross-basis was built from.
    basis : CrossBasis
    cases : array_like
        Daily counts.
    model : fitted model, optional
    coef, vcov : array_like, optional
        Coefficients and covariance matrix, instead of ``model``.
    model_link : str, optional
    cen : float
        Reference exposure, usually the MMT.
    dir : {"back", "forw"}
        Backward or forward perspective, as in :func:`attrdl`.
    extreme_percentiles : (float, float) or None
        Where extreme cold and extreme heat start, from 0 to 100.
    ci_level : float
    nsim : int
        Number of simulated coefficient vectors.
    seed : int, optional
        Seed, for intervals that are the same on every run.
    name : str
        Name of the basis columns in the model.
    group : array_like, optional
        Labels of the stacked series, if the cross-basis was built with them.

    Returns
    -------
    DataFrame
        One row per component. ``af`` is a proportion, so 0.08 is 8%.

    Examples
    --------
    >>> import dlnmpy as dl
    >>> df = dl.datasets.chicago_nmmaps()
    >>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
    >>> tab = dl.attr_table(df.temp, fit.cb, df.death, fit.model, cen=fit.mmt(seed=1).mmt, seed=1, name="cb")
    >>> tab[["component", "af", "af_low", "af_high"]].round(4).head(3)
      component      af  af_low  af_high
    0     total  0.0819  0.0482   0.1146
    1      cold  0.0802  0.0474   0.1124
    2      heat  0.0017 -0.0008   0.0041
    """
    import pandas as pd

    x = np.asarray(x, dtype=float)
    if cen is None:
        cen = basis.argvar.get("cen")
    if cen is None:
        raise ValueError("'cen' must be provided (e.g. the MMT)")
    cen = float(cen)
    xmin, xmax = float(np.nanmin(x)), float(np.nanmax(x))
    ranges = {"total": (xmin, xmax), "cold": (xmin, cen), "heat": (cen, xmax)}
    if extreme_percentiles is not None:
        check_percentiles(extreme_percentiles)
        plo, phi = quantile7(x, np.asarray(extreme_percentiles) / 100)
        # keep every component on one side of the reference
        plo, phi = min(float(plo), cen), max(float(phi), cen)
        # attrdl's ranges are closed at both ends, so a day exactly at a
        # cut-off would fall in both the extreme and the moderate range (ties
        # are common in temperatures converted from whole degrees). Keep the
        # cut-off in the extreme range and open the moderate range there, so
        # the four components partition the days.
        ranges.update({
            "extreme cold": (xmin, float(plo)),
            "moderate cold": (float(np.nextafter(plo, np.inf)) if plo < cen else cen, cen),
            "moderate heat": (cen, float(np.nextafter(phi, -np.inf)) if phi > cen else cen),
            "extreme heat": (float(phi), xmax),
        })
    # one set of simulated coefficients shared by every component
    if model is not None:
        c, v, model_link, _ = _resolve_coef(basis, model, None, None, model_link, name, "cb")
        # as attrdl: an attributable fraction 1 - exp(-eta) needs a log or logit link
        if model_link not in ("log", "logit"):
            raise ValueError("'model' must have a log or logit link function")
    else:
        c, v = np.asarray(coef, float).ravel(), np.atleast_2d(np.asarray(vcov, float))
    coefsim = simulate_coef(c, v, nsim, seed)
    a = (1 - ci_level) / 2
    rows = []
    for comp, rng in ranges.items():
        o = _attr_core(x, basis, cases, None, c, v, model_link, dir, True, cen, rng, True, nsim, None, coefsim,
                       name, group)
        rows.append({"component": comp, "range": rng, "an": o["an"],
                     "an_low": float(np.quantile(o["ansim"], a)), "an_high": float(np.quantile(o["ansim"], 1 - a)),
                     "af": o["af"], "af_low": float(np.quantile(o["afsim"], a)), "af_high": float(np.quantile(o["afsim"], 1 - a))})
    return pd.DataFrame(rows)
