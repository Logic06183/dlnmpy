# Attributable risk and the MMT

Ports of Gasparrini's `attrdl.R` and `findmin.R`, with `mmt` and `attr_table` wrapping them into the summaries papers report. They are in `dlnmpy.attribution`.

## dl.mmt

```python
dl.mmt(basis, model=None, coef=None, vcov=None, x=None, from_=None, to=None, by=0.1, percentiles=(1, 99), ci_level=0.95, nsim=5000, seed=None, coefsim=None, name='cb')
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
```

## dl.attribution.MMTResult

```python
class dl.attribution.MMTResult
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
```

## dl.attr_table

```python
dl.attr_table(x, basis, cases, model=None, coef=None, vcov=None, model_link=None, cen=None, dir='back', extreme_percentiles=(2.5, 97.5), ci_level=0.95, nsim=5000, seed=None, name='cb', group=None)
"""Attributable numbers and fractions for total, cold and heat (and
extreme/moderate components), with empirical confidence intervals.

``cen`` is the reference (typically the MMT from `mmt`). Cold is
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
`attrdl`.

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
    Backward or forward perspective, as in `attrdl`.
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
```

## dl.attrdl

```python
dl.attrdl(x, basis, cases, model=None, coef=None, vcov=None, model_link=None, type='af', dir='back', tot=True, cen=None, range=None, sim=False, nsim=5000, seed=None, coefsim=None, name='cb', group=None)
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
    As in `crosspred`. The link must be log or logit.
    ``coef``/``vcov`` may also be *reduced* estimates for the predictor
    space (from `crossreduce`), in which case only ``dir="forw"``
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
    coefficients (e.g. from `simulate_coef`) to share across calls.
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
```

## dl.findmin

```python
dl.findmin(basis, model=None, coef=None, vcov=None, at=None, from_=None, to=None, by=None, sim=False, nsim=5000, seed=None, coefsim=None, name='cb')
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
```

## dl.simulate_coef

```python
dl.simulate_coef(coef, vcov, nsim=5000, seed=None, normals=None, eigvecs=None)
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
```
