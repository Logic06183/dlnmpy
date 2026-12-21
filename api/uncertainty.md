# Uncertainty and model choice

Monte Carlo intervals for any function of the coefficients, and quasi-AIC to compare cross-basis specifications. The functions are in `dlnmpy.uncertainty` and can all be called from the top level.

## dl.bootstrap

```python
dl.bootstrap(fn, coef, vcov, nsim=1000, seed=None, coefsim=None)
"""Evaluate ``fn(coef_draw)`` for ``nsim`` draws from N(coef, vcov).

Returns an array of shape ``(nsim, *fn(coef).shape)``. Pass ``coefsim``
(``(k, nsim)``, e.g. from `attribution.simulate_coef`) to
share one set of draws across several quantities.

Parameters
----------
fn : callable
    Takes a coefficient vector, returns a number or an array.
coef, vcov : array_like
    Estimated coefficients and their covariance matrix.
nsim : int
    Number of simulated coefficient vectors.
seed : int, optional
    Seed, for intervals that are the same on every run.
coefsim : (k, nsim) array, optional
    Draws to use instead of new ones.

Returns
-------
ndarray
    ``fn`` for each draw, along the first axis.

Examples
--------
>>> import numpy as np
>>> import dlnmpy as dl
>>> rr = dl.bootstrap(lambda b: np.exp(b[0]), [0.1], [[0.01]], nsim=2000, seed=1)
>>> rr.shape
(2000,)
"""
```

## dl.bootstrap_ci

```python
dl.bootstrap_ci(pred, nsim=1000, seed=None, level=0.95, basis=None, **kwargs)
"""Empirical (percentile) intervals for the overall cumulative RR of a
``CrossPred``; useful as a check on the delta-method intervals when the
curve is used on a scale where they are not exact.

Parameters
----------
pred : CrossPred
nsim : int
    Number of simulated coefficient vectors.
seed : int, optional
    Seed, for intervals that are the same on every run.
level : float
    Coverage.
basis : CrossBasis or OneBasis
    The basis ``pred`` was made from. Required.
**kwargs
    Passed to `crosspred`.

Returns
-------
dict
    With ``fit``, ``low``, ``high`` and ``samples``.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
>>> ci = dl.bootstrap_ci(fit.predict(at=[30], cen=21), nsim=200, seed=1, basis=fit.cb)
>>> sorted(ci)
['fit', 'high', 'low', 'samples']
"""
```

## dl.empirical_ci

```python
dl.empirical_ci(samples, level=0.95, axis=0)
"""Percentile interval (R's quantile type 7) of simulated values: ``(low, high)``.

Parameters
----------
samples : array_like
level : float
    Coverage.
axis : int
    Axis of the draws.

Returns
-------
tuple
    ``(low, high)``.

Examples
--------
>>> import dlnmpy as dl
>>> low, high = dl.empirical_ci(range(101))
>>> round(float(low), 1), round(float(high), 1)
(2.5, 97.5)
"""
```

## dl.simulate_pred

```python
dl.simulate_pred(basis, coef, vcov, nsim=1000, seed=None, model_link=None, **kwargs)
"""Simulated overall cumulative and lag-specific predictions.

Runs `crosspred` for ``nsim`` coefficient draws and returns
a dict with ``allfit`` (``nsim x nvar``) and ``matfit`` (``nsim x nvar x
nlag``) samples on the linear-predictor scale, the point prediction
``pred`` and ``coefsim``. Extra keyword arguments (``at``, ``cen``,
``by``, ``lag``, ``bylag`` ...) go to ``crosspred``.

Parameters
----------
basis : CrossBasis or OneBasis
coef, vcov : array_like
    Coefficients of the basis and their covariance matrix.
nsim : int
    Number of simulated coefficient vectors.
seed : int, optional
    Seed, for intervals that are the same on every run.
model_link : str, optional
**kwargs
    Passed to `crosspred`.

Returns
-------
dict
    With ``pred``, ``coefsim``, ``allfit`` and ``matfit``.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
>>> sim = dl.simulate_pred(fit.cb, fit.coef, fit.vcov, nsim=50, seed=1, model_link="log", at=[30], cen=21)
>>> sim["allfit"].shape, sim["matfit"].shape
((50, 1), (50, 1, 22))
"""
```

## dl.qaic

```python
dl.qaic(results)
"""Quasi-AIC for an over-dispersed Poisson GLM fitted with statsmodels:
``-2 * loglik(Poisson) + 2 * phi * k`` with ``phi`` the estimated
dispersion (Gasparrini, Armstrong & Kenward 2010; Peng et al. 2006).
For a fit with ``scale = 1`` this reduces to the AIC.

The Poisson log-likelihood is summed over all fitted rows without prior
weights, as in Gasparrini's ``fqaic``; fit weighted models with care.

The Poisson log-likelihood is evaluated at the fitted values rather than
read off ``results.llf``: for a quasi family statsmodels divides the
log-likelihood by the estimated dispersion, so ``results.llf`` is
``loglik / phi``. Using it would scale ``-2 * loglik`` by ``1 / phi``,
and because phi differs between candidate models the error does not
cancel in a comparison -- it favours the more over-dispersed (typically
the under-fitted) model. This is also why R's ``logLik()`` returns NA
for a quasipoisson glm and the reference implementations compute
``sum(dpois(y, fitted, log = TRUE))`` by hand.

Parameters
----------
results : fitted model
    A Poisson or quasi-Poisson fit.

Returns
-------
float
    Lower is better.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
>>> round(dl.qaic(fit.model), 1)
39664.5
"""
```

## dl.model_grid

```python
dl.model_grid(specs, fit_fn, criterion=<function qaic at 0x7fac3e4daac0>)
"""Fit a set of model specifications and rank them by a criterion.

``specs`` is a list of dicts (or any objects) passed one at a time to
``fit_fn(spec) -> results``; ``criterion(results)`` (default
`qaic`) scores each. Returns a DataFrame sorted by the criterion
with the spec fields as columns, ``criterion`` and ``delta`` (difference
from the best), and the fitted results in a ``results`` column.

An information criterion compares models fitted to the same observations.
Models with different maximum lags drop different numbers of initial days,
so a ``UserWarning`` is raised when the fits used different numbers of
rows (as R's ``AIC()`` warns); refit them on the common rows to compare.

Parameters
----------
specs : list
    Specifications, usually dicts.
fit_fn : callable
    Takes one of them and returns a fitted model.
criterion : callable
    Takes a fitted model and returns a number to minimise.

Returns
-------
DataFrame
    One row per specification, best first.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> def fit_one(spec):
...     return dl.dlnm(df, "death", "temp", lag=21, argvar={"fun": "ns", "df": spec["df"]},
...                    time="time", dow="dow").model
...
>>> grid = dl.model_grid([{"df": 3}, {"df": 5}], fit_one)
>>> grid[["df", "criterion", "delta"]].round(1)
   df  criterion  delta
0   5    39768.3    0.0
1   3    39916.8  148.5
"""
```
