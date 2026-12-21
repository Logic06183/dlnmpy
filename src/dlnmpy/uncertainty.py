"""Simulation-based uncertainty and model selection.

The helpers named ``bootstrap`` and ``bootstrap_ci`` keep their names for
compatibility, but they do not resample the data or refit the model: they
are Monte Carlo simulation from the estimated sampling distribution of the
coefficients, the empirical intervals of Gasparrini & Leone (2014).

The delta-method intervals in :class:`~dlnmpy.predict.CrossPred` are exact
on the scale of the linear predictor and adequate for relative risks. For
derived quantities that are non-linear in the coefficients (a minimum, a
ratio of two curves, an attributable fraction, a difference between two
lags) the standard route is to draw coefficient vectors from
``N(coef, vcov)`` and push each draw through the prediction. These helpers
make that a one-liner for any function of the coefficients and give
empirical intervals, following the approach used for attributable risk
(Gasparrini & Leone 2014) and the MMT (Tobías et al. 2017).

Also here: QAIC for over-dispersed count models (Peng, Dominici & Louis
2006; Gasparrini et al. 2010), used to compare cross-basis specifications.
"""

from __future__ import annotations

import numpy as np
from scipy.special import gammaln

from .attribution import simulate_coef
from .predict import CrossPred, crosspred

__all__ = ["bootstrap", "simulate_pred", "bootstrap_ci", "empirical_ci", "qaic", "model_grid"]


def bootstrap(fn, coef, vcov, nsim: int = 1000, seed=None, coefsim=None):
    """Evaluate ``fn(coef_draw)`` for ``nsim`` draws from N(coef, vcov).

    Returns an array of shape ``(nsim, *fn(coef).shape)``. Pass ``coefsim``
    (``(k, nsim)``, e.g. from :func:`dlnmpy.attribution.simulate_coef`) to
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
    coef = np.asarray(coef, dtype=float).ravel()
    if coefsim is None:
        coefsim = simulate_coef(coef, vcov, nsim, seed)
    coefsim = np.asarray(coefsim, dtype=float)
    out = [np.asarray(fn(coefsim[:, j]), dtype=float) for j in range(coefsim.shape[1])]
    return np.stack(out)


def empirical_ci(samples, level: float = 0.95, axis: int = 0):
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
    a = (1 - level) / 2
    return np.quantile(samples, a, axis=axis), np.quantile(samples, 1 - a, axis=axis)


def simulate_pred(basis, coef, vcov, nsim: int = 1000, seed=None, model_link=None, **kwargs):
    """Simulated overall cumulative and lag-specific predictions.

    Runs :func:`dlnmpy.crosspred` for ``nsim`` coefficient draws and returns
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
        Passed to :func:`dlnmpy.crosspred`.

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
    pred = crosspred(basis, coef=coef, vcov=vcov, model_link=model_link, **kwargs)
    coefsim = simulate_coef(pred.coef, pred.vcov, nsim, seed)
    allfit, matfit = [], []
    for j in range(nsim):
        p = crosspred(basis, coef=coefsim[:, j], vcov=pred.vcov, model_link=model_link, **kwargs)
        allfit.append(p.allfit)
        matfit.append(p.matfit)
    return {"pred": pred, "coefsim": coefsim, "allfit": np.stack(allfit), "matfit": np.stack(matfit)}


def bootstrap_ci(pred: CrossPred, nsim: int = 1000, seed=None, level: float = 0.95, basis=None, **kwargs):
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
        Passed to :func:`dlnmpy.crosspred`.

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
    if basis is None:
        raise ValueError("pass the basis the prediction was made from")
    # an uncentred prediction records cen=None; passing None back to
    # crosspred would centre the draws automatically while the point
    # estimate stays uncentred, and the fit would fall outside its interval
    cen = False if pred.cen is None else pred.cen
    sim = simulate_pred(basis, pred.coef, pred.vcov, nsim=nsim, seed=seed, model_link=pred.model_link,
                        at=pred.predvar if pred.at_matrix is None else pred.at_matrix, cen=cen,
                        lag=pred.lag, bylag=pred.bylag, **kwargs)
    f = np.exp if pred.is_exp else (lambda a: a)
    low, high = empirical_ci(f(sim["allfit"]), level)
    return {"fit": f(pred.allfit), "low": low, "high": high, "samples": f(sim["allfit"])}


# ----------------------------------------------------------------------------
def _check_poisson(results) -> None:
    """QAIC as implemented here is the Poisson quasi-likelihood criterion.
    Refuse anything else rather than return a plausible-looking number."""
    fam = getattr(results, "family", None)  # PenalizedGLMResults
    if fam is None:
        fam = getattr(getattr(results, "model", None), "family", None)
    if fam is None:
        return  # cannot tell (a duck-typed results object); trust the caller
    fname = fam if isinstance(fam, str) else type(fam).__name__
    if fname.lower() not in ("poisson", "quasipoisson"):
        raise ValueError(
            f"qaic() is defined for (quasi-)Poisson fits; this model's family is {fname}")


def qaic(results) -> float:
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
    _check_poisson(results)
    phi = float(getattr(results, "scale", 1.0))
    edf = getattr(results, "edf", None)
    # for a penalised fit the parameter count is the total effective degrees
    # of freedom (Gasparrini et al. 2017 compare penalised DLNMs this way)
    k = float(np.sum(edf)) if edf is not None else int(np.size(results.params))
    mu = np.asarray(results.fittedvalues, dtype=float)
    endog = getattr(results, "endog", None)
    if endog is None:
        endog = results.model.endog
    y = np.asarray(endog, dtype=float)
    llf = float(np.sum(y * np.log(mu) - mu - gammaln(y + 1.0)))
    return -2 * llf + 2 * phi * k


def model_grid(specs, fit_fn, criterion=qaic):
    """Fit a set of model specifications and rank them by a criterion.

    ``specs`` is a list of dicts (or any objects) passed one at a time to
    ``fit_fn(spec) -> results``; ``criterion(results)`` (default
    :func:`qaic`) scores each. Returns a DataFrame sorted by the criterion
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
    import warnings

    import pandas as pd
    rows, nobs = [], set()
    for spec in specs:
        res = fit_fn(spec)
        row = dict(spec) if isinstance(spec, dict) else {"spec": spec}
        row["criterion"] = float(criterion(res))
        row["results"] = res
        rows.append(row)
        n = getattr(res, "nobs", None)
        if n is not None:
            nobs.add(int(n))
    if len(nobs) > 1:
        warnings.warn(f"models were fitted to different numbers of observations ({sorted(nobs)}); "
                      "the criterion is not comparable across them", UserWarning, stacklevel=2)
    df = pd.DataFrame(rows).sort_values("criterion").reset_index(drop=True)
    df["delta"] = df["criterion"] - df["criterion"].iloc[0]
    return df
