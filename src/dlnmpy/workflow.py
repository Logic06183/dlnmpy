"""One call from a daily data frame to the quantities a paper reports.

The R workflow for a temperature-mortality analysis is forty lines spread
over ``crossbasis``, ``glm``, ``crosspred``, ``findmin.R``, ``attrdl.R`` and
a plotting block, and every study re-types them. :func:`dlnm` collapses
that into one function whose result knows its own data, so the minimum
mortality temperature, the relative risks at chosen percentiles, the
attributable fractions and the standard figure are each one method call::

    fit = dl.dlnm(chicago, outcome="death", exposure="temp", lag=21,
                  argvar={"fun": "ns", "knots": dl.percentile_knots(chicago.temp, [10, 75, 90])},
                  arglag={"fun": "ns", "knots": dl.logknots(21, 3)},
                  time="time", df_per_year=7, dow="dow")
    fit.mmt()             # minimum mortality temperature with its interval and percentile
    fit.rr_at([1, 99])    # RR (95% CI) at the 1st and 99th percentiles, relative to the MMT
    fit.attributable()    # attributable numbers and fractions: total, cold, heat, extreme, moderate
    fit.figure()          # overall curve with the MMT, percentile axis and the exposure distribution

Everything is built from the same validated primitives (``crossbasis``,
``fit_glm``, ``crosspred``, ``mmt``, ``attr_table``), which remain available
for anything the wrapper does not cover.
"""

from __future__ import annotations

import inspect
import keyword
import re
import warnings
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd

from ._messages import (GLM_FIT_OPTIONS, check_columns, check_keywords, check_percentiles,
                        explain_formula_error)
from ._rcompat import quantile7
from .attribution import MMTResult, attr_table, mmt as _mmt
from .core import CrossBasis, _check_spec, crossbasis, onebasis
from .model import design_matrix, extract_coef_vcov, fit_glm, get_link
from .predict import CrossPred, CrossReduce, crosspred, crossreduce

__all__ = ["dlnm", "DLNM", "percentile_knots", "percentile_of"]


# ----------------------------------------------------------------------------
def percentile_knots(x, percentiles=(10, 75, 90)) -> np.ndarray:
    """Knots at the given percentiles of ``x`` (R's ``quantile(type=7)``,
    NaN ignored), the usual placement for the exposure-response basis.

    Parameters
    ----------
    x : array_like
        The exposure.
    percentiles : sequence of float
        Percentiles from 0 to 100.

    Returns
    -------
    ndarray
        Knots, in the units of ``x``.

    Examples
    --------
    >>> import dlnmpy as dl
    >>> df = dl.datasets.chicago_nmmaps()
    >>> dl.percentile_knots(df.temp, [10, 75, 90]).round(1).tolist()
    [-3.9, 19.4, 23.9]
    """
    check_percentiles(percentiles)
    return quantile7(np.asarray(x, dtype=float), np.asarray(percentiles, dtype=float) / 100)


def percentile_of(x, values) -> np.ndarray:
    """Empirical percentile (0-100) of each of ``values`` within ``x``.

    Parameters
    ----------
    x : array_like
        The exposure.
    values : float or array_like
        Values to place in the distribution of ``x``.

    Returns
    -------
    ndarray
        Percentiles from 0 to 100.

    Examples
    --------
    >>> import dlnmpy as dl
    >>> df = dl.datasets.chicago_nmmaps()
    >>> dl.percentile_of(df.temp, [30]).round(1).tolist()
    [99.6]
    """
    xx = np.asarray(x, dtype=float)
    xx = np.sort(xx[~np.isnan(xx)])
    v = np.atleast_1d(np.asarray(values, dtype=float))
    return 100 * np.searchsorted(xx, v, side="right") / xx.size


def _time_index(values, name: str = "time") -> np.ndarray:
    """Days as a float array, whatever the column holds.

    ``time=`` is documented as a day index, but a date column is the obvious
    thing to reach for and ``np.asarray(dates, dtype=float)`` silently yields
    nanoseconds since the epoch: fourteen years of daily data become 1.2e12
    "years" and the seasonal spline is asked for 8e12 degrees of freedom.
    Datetimes are therefore converted to offsets in days from the first
    observation, which is what the rest of the function assumes.
    """
    arr = np.asarray(values)
    text = [v for v in arr.ravel() if isinstance(v, str)] if arr.dtype.kind in "OUST" else []
    if text:
        # 03/04/2015 is March or April depending on who wrote it, and pandas
        # guesses from the first row and turns what does not fit into NaT
        # (a year in front, as in 2015-04-03 12:00, settles the order)
        unclear = [v for v in text
                   if (not re.match(r"\s*\d{4}[/.\- ]", v)
                       and re.search(r"(?<!\d)\d{1,2}[/.\- ]\d{1,2}[/.\- ]\d", v))
                   or re.fullmatch(r"\s*\d{6}\s*", v)]
        given = pd.Series([None if isinstance(v, str) and not v.strip() else v for v in arr], dtype=object)
        dates = pd.to_datetime(given, errors="coerce") if not unclear else None
        if dates is not None:
            unclear = [v for v in given[dates.isna() & given.notna()]]
        if unclear:
            raise ValueError(f"time={name!r} holds text, and {unclear[0]!r} is not a clear date. Convert the "
                             f"column first and give its format, for example df[{name!r}] = "
                             f"pd.to_datetime(df[{name!r}], format=\"%d/%m/%Y\")")
        arr = dates.to_numpy()
    if np.issubdtype(arr.dtype, np.datetime64):
        days = (arr - np.nanmin(arr)) / np.timedelta64(1, "D")
        return np.asarray(days, dtype=float)
    if arr.dtype == object:                      # e.g. datetime.date objects
        conv = pd.to_datetime(pd.Series(arr), errors="coerce")
        if conv.notna().any():
            return np.asarray((conv - conv.min()).dt.total_seconds() / 86400.0, dtype=float)
    return np.asarray(values, dtype=float)


def _season_spline(t: np.ndarray, df_per_year: float, time: str):
    df_time = max(int(round(df_per_year * _years(t))), 1)
    if df_time >= len(t):
        raise ValueError(
            f"the seasonal spline on {time!r} would need {df_time} degrees of "
            f"freedom for {len(t)} observations. {time!r} is expected to be a "
            "day index (or a date column); check its units and df_per_year."
        )
    return onebasis(t, "ns", df=df_time)


def _years(t: np.ndarray) -> float:
    return (np.nanmax(t) - np.nanmin(t) + 1) / 365.25


# ----------------------------------------------------------------------------
@dataclass
class DLNM:
    """A fitted distributed lag non-linear model bound to its data.

    Attributes
    ----------
    cb : CrossBasis
    model : fitted results (statsmodels GLM or :class:`PenalizedGLMResults`)
    x, y : ndarray
        Exposure and outcome series in data order.
    formula : str
        The formula that was fitted.

    Examples
    --------
    >>> import dlnmpy as dl
    >>> df = dl.datasets.chicago_nmmaps()
    >>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
    >>> fit.mmt(seed=1)
    MMTResult(mmt=23.90, 95% CI (22.60, 28.60), percentile=90.6)
    >>> fit.rr_at([1, 99]).round(3)
       percentile    temp     rr    low   high
    0         1.0 -15.000  1.267  1.182  1.357
    1        99.0  28.611  1.039  0.976  1.107
    >>> fit.attributable(seed=1)[["component", "af"]].round(4).head(3)
      component      af
    0     total  0.0819
    1      cold  0.0802
    2      heat  0.0017
    >>> fit.predict(at=[30]).overall().round(3)
        var    fit    low   high
    0  30.0  1.063  0.969  1.165
    """

    cb: CrossBasis
    model: Any
    x: np.ndarray
    y: np.ndarray
    formula: str
    name: str = "cb"
    exposure: str = "x"
    outcome: str = "y"
    family: str = "quasipoisson"
    data: pd.DataFrame | None = field(default=None, repr=False)
    group: np.ndarray | None = field(default=None, repr=False)
    _mmt: MMTResult | None = field(default=None, repr=False)

    # --- basics ---------------------------------------------------------------
    @property
    def lag(self) -> tuple:
        """First and last lag."""
        return tuple(int(v) for v in self.cb.lag)

    @property
    def coef(self) -> np.ndarray:
        """Coefficients of the cross-basis columns."""
        return extract_coef_vcov(self.model, self.name, "cb", self.cb.ncol)[0]

    @property
    def vcov(self) -> np.ndarray:
        """Covariance matrix of the cross-basis coefficients."""
        return extract_coef_vcov(self.model, self.name, "cb", self.cb.ncol)[1]

    def quantile(self, percentiles) -> np.ndarray:
        """Exposure values at the given percentiles (0-100)."""
        check_percentiles(percentiles, stacklevel=4)
        return quantile7(self.x, np.atleast_1d(np.asarray(percentiles, dtype=float)) / 100)

    def percentile(self, values) -> np.ndarray:
        """Percentile (0-100) of exposure values."""
        return percentile_of(self.x, values)

    # --- centring -------------------------------------------------------------
    def mmt(self, percentiles=(1, 99), ci_level: float = 0.95, nsim: int = 5000, seed=None,
            by: float = 0.1) -> MMTResult:
        """Minimum mortality (minimum risk) exposure, searched between the
        given percentiles, with a simulation interval.

        The result of the most recent call is kept and its point estimate is
        the default reference for :meth:`predict`, :meth:`rr_at`,
        :meth:`attributable` and :meth:`figure`. The point estimate does not
        depend on ``seed`` or ``nsim``; only the interval does. Repeated
        calls with the same arguments return the same object."""
        key = (tuple(percentiles), ci_level, nsim, seed, by)
        if self._mmt is not None and getattr(self, "_mmt_key", None) == key:
            return self._mmt
        res = _mmt(self.cb, self.model, x=self.x, percentiles=percentiles, ci_level=ci_level,
                   nsim=nsim, seed=seed, by=by, name=self.name)
        self._mmt = res
        self._mmt_key = key
        return res

    def _cen(self, cen):
        if cen is not None:
            return cen
        if self._mmt is None:
            self.mmt(seed=0)
        return self._mmt.mmt

    # --- predictions ----------------------------------------------------------
    def predict(self, at=None, percentiles=None, cen=None, by=None, from_=None, to=None,
                lag=None, bylag: float = 1, cumul: bool = False, ci_level: float = 0.95) -> CrossPred:
        """Exposure-lag-response predictions (:func:`dlnmpy.crosspred`).

        ``percentiles`` gives the grid as percentiles of the exposure instead
        of values. ``cen`` defaults to the MMT (computed on first use);
        ``cen=False`` leaves the prediction uncentred.
        """
        if percentiles is not None:
            at = self.quantile(percentiles)
        if cen is None:
            cen = self._cen(None)
        return crosspred(self.cb, self.model, at=at, from_=from_, to=to, by=by, lag=lag, bylag=bylag,
                         cen=cen, cumul=cumul, ci_level=ci_level, name=self.name)

    def reduce(self, type: str = "overall", value=None, cen=None, **kwargs) -> CrossReduce:
        """One-dimensional reduction (:func:`dlnmpy.crossreduce`), e.g. the
        overall cumulative curve for a second-stage meta-analysis."""
        return crossreduce(self.cb, self.model, type=type, value=value, cen=self._cen(cen),
                           name=self.name, **kwargs)

    def rr_at(self, percentiles=(1, 2.5, 10, 90, 97.5, 99), cen=None, ci_level: float = 0.95) -> pd.DataFrame:
        """Overall cumulative association at exposure percentiles, relative
        to ``cen`` (default the MMT): the numbers a results table reports.

        For a log or logit link the effect column is ``rr`` (exponentiated;
        for a logit link it is an odds ratio, as R's ``allRRfit`` is, and
        :meth:`summary` labels it OR).
        For any other link (a Gaussian model, say) it is ``effect``, on the
        scale of the linear predictor, since a ratio has no meaning there.

        Percentiles run from 0 to 100. Returns a DataFrame with columns
        ``percentile``, the exposure under its own name, the effect, ``low``
        and ``high``."""
        pct = np.atleast_1d(np.asarray(percentiles, dtype=float))
        at = self.quantile(pct)
        p = self.predict(at=at, cen=cen, ci_level=ci_level)
        col = "rr" if p.is_exp else "effect"
        f = np.exp if p.is_exp else (lambda a: a)
        rows = []
        for q, v in zip(pct, at):
            i = p._var_index(v)
            rows.append({"percentile": q, self.exposure: v, col: f(p.allfit[i]),
                         "low": f(p.alllow[i]), "high": f(p.allhigh[i])})
        return pd.DataFrame(rows)

    def attributable(self, cen=None, dir: str = "back", extreme_percentiles=(2.5, 97.5),
                     ci_level: float = 0.95, nsim: int = 5000, seed=None) -> pd.DataFrame:
        """Attributable numbers and fractions for total, cold and heat, and
        their extreme and moderate parts (:func:`dlnmpy.attr_table`), with
        ``cen`` (default the MMT) as the counterfactual. Cold is everything
        below ``cen`` and heat everything above it. With a ``cen`` that is not
        the MMT, a side where the risk falls below that at ``cen`` has a
        negative fraction, which is a valid result.

        Returns a DataFrame with one row per component and columns
        ``component``, ``range``, ``an``, ``an_low``, ``an_high``, ``af``,
        ``af_low`` and ``af_high``. ``af`` is a proportion (0.08 is 8%)."""
        return attr_table(self.x, self.cb, self.y, self.model, cen=self._cen(cen), dir=dir,
                          extreme_percentiles=extreme_percentiles, ci_level=ci_level, nsim=nsim,
                          seed=seed, name=self.name, group=self.group)

    def qaic(self) -> float:
        """Quasi-AIC of the model (:func:`dlnmpy.qaic`). Lower is better."""
        from .uncertainty import qaic
        return qaic(self.model)

    # --- figures --------------------------------------------------------------
    def figure(self, cen=None, by=None, percentiles=(1, 10, 50, 90, 99), hist: bool = True,
               xlab=None, ylab="RR", title=None, ax=None, **kwargs):
        """The overall cumulative exposure-response curve with the MMT, a
        percentile axis and the exposure distribution (see
        :func:`dlnmpy.plot.plot_overall_risk`). With ``cen``, the dashed line and
        the split between cold and heat are at that value."""
        from .plot import plot_overall_risk
        pred = self.predict(cen=cen, by=by)  # computes the MMT on first use
        m = self._mmt if cen is None else None
        return plot_overall_risk(pred, x=self.x, mmt=m if m is not None else pred.cen, percentiles=percentiles,
                                 hist=hist, xlab=xlab or self.exposure, ylab=ylab, title=title, ax=ax, **kwargs)

    def plot(self, ptype=None, cen=None, by=None, **kwargs):
        """Any of the ``CrossPred`` plots (``overall``, ``slices``, ``contour``, ``3d``)."""
        return self.predict(cen=cen, by=by).plot(ptype, **kwargs)

    def summary_figure(self, cen=None, by=None, **kwargs):
        """The four-panel figure (:func:`dlnmpy.plot.summary_figure`)."""
        from .plot import summary_figure
        kwargs.setdefault("xlab", self.exposure)
        return summary_figure(self.predict(cen=cen, by=by), **kwargs)

    # --- report ---------------------------------------------------------------
    def summary(self, nsim: int = 2000, seed=0) -> str:
        """A short report. The minimum-risk exposure and its interval are
        those of the most recent :meth:`mmt` (also computed, with seed 0, by
        :meth:`predict`, :meth:`rr_at` and the other methods that need a
        reference); ``nsim`` and ``seed`` apply only when none has been
        computed yet. The report states which draws it used."""
        m = self._mmt or self.mmt(nsim=nsim, seed=seed)
        key = getattr(self, "_mmt_key", None)
        rr = self.rr_at([1, 99])
        lab = ("OR" if get_link(self.model) == "logit" else "RR") if "rr" in rr.columns else "effect"
        est = rr["rr"] if "rr" in rr.columns else rr["effect"]
        lines = [f"DLNM: {self.outcome} ~ {self.exposure}, lag {self.lag[0]}-{self.lag[1]}, {self.family}",
                 f"observations: {self.x.size} (fitted: {self._nobs()})   cross-basis df: {self.cb.df[0]} x {self.cb.df[1]}",
                 f"minimum-risk {self.exposure}: {m.mmt:.1f} ({int(100 * m.ci_level)}% CI {m.low:.1f} to {m.high:.1f}), "
                 f"percentile {m.percentile:.1f}" + (f" ({key[2]} draws, seed {key[3]})" if key else ""),
                 f"{lab} at 1st percentile ({rr.iloc[0, 1]:.1f}): {est[0]:.3f} ({rr.low[0]:.3f}, {rr.high[0]:.3f})",
                 f"{lab} at 99th percentile ({rr.iloc[1, 1]:.1f}): {est[1]:.3f} ({rr.low[1]:.3f}, {rr.high[1]:.3f})"]
        try:
            lines.append(f"QAIC: {self.qaic():.1f}")
        except ValueError:      # qaic is defined for Poisson-type fits only
            pass
        return "\n".join(lines)

    def _nobs(self) -> int:
        n = getattr(self.model, "nobs", None)
        return int(n) if n is not None else int(np.sum(~np.isnan(self.cb.matrix).any(axis=1)))

    def __repr__(self):
        return (f"DLNM({self.outcome} ~ {self.exposure}, lag={self.lag}, df={self.cb.df}, "
                f"family={self.family!r})")


# ----------------------------------------------------------------------------
def _term(name: str) -> str:
    """A column name as a formula term, quoted when it is not a plain name
    (``"deaths (all)"`` or ``"tmean.c"``)."""
    name = str(name)
    return name if name.isidentifier() and not keyword.iskeyword(name) else f"Q({name!r})"


def dlnm(data: pd.DataFrame, outcome: str, exposure: str, lag, argvar=None, arglag=None,
         time=None, df_per_year: float = 7, dow=None, controls=(), family: str = "quasipoisson",
         offset=None, group=None, penalised: bool | None = None, method: str = "reml",
         name: str = "cb", **fit_kwargs) -> DLNM:
    """Fit a DLNM from a data frame in one call.

    Parameters
    ----------
    data : DataFrame
        Daily (or otherwise regularly spaced) series, one row per unit of time.
    outcome, exposure : str
        Column names of the outcome counts and the exposure.
    lag : int or (int, int)
        Maximum lag in rows (days), or first and last lag. 21 is common when
        cold matters, 3 to 10 for heat alone.
    argvar, arglag : dict
        Basis specifications as for :func:`dlnmpy.crossbasis`. Defaults: a
        natural cubic spline with knots at the 10th, 75th and 90th percentiles
        of the exposure; a natural cubic spline of the lags with knots
        equally spaced on the log scale (``logknots(lag, 3)``, with fewer
        knots when there are only three or four lags), or a single stratum
        for ``lag <= 1``.
    time : str, optional
        Column with the day number or the date. A natural cubic spline of it is
        added to control for season and trend. Without ``time`` there is no such
        control, and a temperature effect is confounded by season.
    df_per_year : float
        Degrees of freedom of that spline per year. 7 or 8 is usual for daily
        mortality. The spline gets ``df_per_year * days / 365.25`` df, rounded,
        with the days counted from the first to the last.
    dow : str, optional
        Column with the day of the week, added as a factor.
    controls : sequence of str
        Column names or formula terms to adjust for (``"pm10"``, ``"C(holiday)"``).
    family : str
        ``"quasipoisson"`` (default), ``"poisson"``, ``"gaussian"``, ``"binomial"``.
    offset : str, optional
        Column with a log-offset (e.g. log population).
    group : str, optional
        Column identifying separate series stacked in ``data`` (several
        locations, say). Lags are not computed across groups, the formula
        gets a group intercept (``C(group)``), and the seasonal spline on
        ``time`` is fitted separately within each group. This is a pooled
        model with one common exposure-lag-response surface; when the
        association may differ by location the usual design is one
        ``dlnm()`` per location followed by :func:`dlnmpy.crossreduce` and
        ``mixmetapy.mixmeta`` (``pip install dlnmpy[twostage]``;
        ``examples/two_stage.py``).
    penalised : bool, optional
        Fit by penalised likelihood with REML/ML smoothing
        (:func:`dlnmpy.fit_pgam`). Defaults to True when either basis is
        ``ps`` or ``cr``.
    method : {"reml", "ml"}
        Smoothing criterion of a penalised fit.
    name : str
        Prefix of the cross-basis columns in the design.
    **fit_kwargs
        Passed to :func:`dlnmpy.fit_glm` (or ``fit_pgam``).

    Returns
    -------
    DLNM
        The fitted model with its data. ``mmt()``, ``rr_at()``,
        ``attributable()``, ``figure()``, ``predict()`` and ``reduce()`` take it
        from there.

    Examples
    --------
    >>> import dlnmpy as dl
    >>> df = dl.datasets.chicago_nmmaps()
    >>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
    >>> print(fit.summary())
    DLNM: death ~ temp, lag 0-21, quasipoisson
    observations: 5114 (fitted: 5093)   cross-basis df: 4 x 5
    minimum-risk temp: 23.9 (95% CI 22.5 to 28.6), percentile 90.6 (2000 draws, seed 0)
    RR at 1st percentile (-15.0): 1.267 (1.182, 1.357)
    RR at 99th percentile (28.6): 1.039 (0.976, 1.107)
    QAIC: 39664.5

    Your own knots, a control for humidity, and one row per day with a date
    column:

    >>> fit = dl.dlnm(df, "death", "temp", lag=14,
    ...               argvar={"fun": "ns", "knots": dl.percentile_knots(df.temp, [10, 75, 90])},
    ...               arglag={"fun": "ns", "knots": dl.logknots(14, 2)},
    ...               time="date", df_per_year=8, dow="dow", controls=["rhum"])
    >>> fit.cb.df
    (4, 4)
    """
    from .knots import logknots
    from .lag import mklag

    if not isinstance(data, pd.DataFrame):
        raise TypeError(f"'data' must be a pandas DataFrame, got {type(data).__name__}")
    named = {"outcome": outcome, "exposure": exposure, "time": time, "dow": dow,
             "offset": offset, "group": group}
    check_columns(data, **named)
    controls = [] if controls is None else [controls] if isinstance(controls, str) else list(controls)
    for c in controls:                      # anything that is not a plain name is a formula term
        if str(c).isidentifier():
            check_columns(data, controls=c)
    if str(fit_kwargs.get("method", "IRLS")).upper() == "IRLS":
        options = (GLM_FIT_OPTIONS | {"var_weights", "freq_weights", "drop_aliased"}
                   | {"weights", "sp", "exog_names", "penalty_names"})
        check_keywords(fit_kwargs, options, [*inspect.signature(dlnm).parameters, *options], "dlnm()")

    if not data.index.is_unique:
        # the design is joined to the data on the index; a repeated index
        # (per-location frames stacked with pd.concat, say) would join every
        # pair of rows sharing a label and multiply the data silently
        data = data.reset_index(drop=True)
    x = np.asarray(data[exposure], dtype=float)
    y = np.asarray(data[outcome], dtype=float)
    lag_ = mklag(lag)
    _check_spec("argvar", argvar)
    _check_spec("arglag", arglag)
    if argvar is None:
        argvar = {"fun": "ns", "knots": percentile_knots(x, (10, 75, 90))}
    if arglag is None:
        # a natural spline with k knots and an intercept has k + 2 columns, and
        # there are only as many lags as nlag: with three knots on three or
        # four lags the cross-basis is collinear and nothing can be predicted
        # from it. (A penalised fit copes, and keeps the three knots.)
        nlag = int(lag_[1] - lag_[0]) + 1
        smooth = penalised or (penalised is None and argvar.get("fun") in ("ps", "cr"))
        nk = 3 if smooth else min(3, nlag - 2)
        arglag = {"fun": "ns", "knots": logknots(lag_, nk)} if nlag > 2 else {}
    cb = crossbasis(data[exposure], lag=lag_, argvar=argvar, arglag=arglag,
                    group=None if group is None else data[group])

    terms = [(name, cb)]
    rhs = []
    glab = None if group is None else np.asarray(data[group])
    if time is not None:
        ns_time = "ns_" + re.sub(r"\W", "_", str(time))
        t = _time_index(data[time], time)
        # lags are taken by row, as R's crossbasis does: the rows of each
        # series must be consecutive, equally spaced time points
        for g in ([None] if glab is None else pd.unique(glab)):
            tg = t if g is None else t[glab == g]
            steps = np.diff(tg)
            if steps.size and (np.any(steps <= 0) or not np.allclose(steps, steps[0])):
                warnings.warn(f"'{time}' is not equally spaced and increasing"
                              f"{'' if g is None else f' within {group} {g!r}'}; lags are taken by row, "
                              "so gaps or unsorted rows make them span the wrong days", UserWarning, stacklevel=2)
                break
        if glab is None:
            terms.append((ns_time, _season_spline(t, df_per_year, time)))
        else:
            # one seasonal spline per group: block-diagonal design so that
            # each series gets its own trend and seasonality
            for k, g in enumerate(pd.unique(glab)):
                m = glab == g
                sub = _season_spline(t[m], df_per_year, time).to_dataframe(f"{ns_time}_g{k}")
                block = pd.DataFrame(0.0, index=data.index, columns=sub.columns)
                block.loc[m, :] = sub.to_numpy()
                terms.append(block)
    if glab is not None:
        rhs.append(f"C({_term(group)})")
    if dow is not None:
        rhs.append(f"C({_term(dow)})")
    rhs.extend(_term(c) if c in data.columns else c for c in controls)
    X = design_matrix(data, *terms, intercept=False)
    frame = data.join(X)
    formula = f"{_term(outcome)} ~ " + " + ".join(list(X.columns) + rhs)
    if offset is not None:
        fit_kwargs["offset"] = np.asarray(data[offset], dtype=float)

    funs = (cb.argvar.get("fun"), cb.arglag.get("fun"))
    if penalised is None:
        penalised = any(f in ("ps", "cr") for f in funs)
    for k in () if penalised else ("sp", "weights"):
        if k in fit_kwargs:
            hint = "use var_weights or freq_weights" if k == "weights" else "pass penalised=True or a ps or cr basis"
            raise TypeError(f"dlnm() takes {k!r} only for a penalised fit: {hint}")
    try:
        if penalised:
            from .penalized import fit_pgam
            from .penalty import cbpen
            model = fit_pgam(formula, frame, {name: cbpen(cb)}, family=family, method=method, **fit_kwargs)
        else:
            model = fit_glm(formula, frame, family=family, **fit_kwargs)
    except Exception as e:
        explain_formula_error(e, controls, data.columns)
        raise
    return DLNM(cb=cb, model=model, x=x, y=y, formula=formula, name=name, exposure=exposure,
                outcome=outcome, family=family, data=data, group=glab)
