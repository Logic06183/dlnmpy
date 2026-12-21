# One-call workflow

`dlnm()`, in `dlnmpy.workflow`, builds the cross-basis, adds the seasonal spline and day of the week, fits the model and returns a `DLNM` object that knows its own data. The MMT, relative risks, attributable fractions and the standard figure are then methods on that object.

## dl.dlnm

```python
dl.dlnm(data, outcome, exposure, lag, argvar=None, arglag=None, time=None, df_per_year=7, dow=None, controls=(), family='quasipoisson', offset=None, group=None, penalised=None, method='reml', name='cb', **fit_kwargs)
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
    Basis specifications as for `crossbasis`. Defaults: a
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
    ``dlnm()`` per location followed by `crossreduce` and
    ``mixmetapy.mixmeta`` (``pip install dlnmpy[twostage]``;
    ``examples/two_stage.py``).
penalised : bool, optional
    Fit by penalised likelihood with REML/ML smoothing
    (`fit_pgam`). Defaults to True when either basis is
    ``ps`` or ``cr``.
method : {"reml", "ml"}
    Smoothing criterion of a penalised fit.
name : str
    Prefix of the cross-basis columns in the design.
**fit_kwargs
    Passed to `fit_glm` (or ``fit_pgam``).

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
```

## dl.DLNM

```python
class dl.DLNM
"""A fitted distributed lag non-linear model bound to its data.

Attributes
----------
cb : CrossBasis
model : fitted results (statsmodels GLM or `PenalizedGLMResults`)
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

    .lag
        """First and last lag.
        """

    .coef
        """Coefficients of the cross-basis columns.
        """

    .vcov
        """Covariance matrix of the cross-basis coefficients.
        """

    .quantile(percentiles)
        """Exposure values at the given percentiles (0-100).
        """

    .percentile(values)
        """Percentile (0-100) of exposure values.
        """

    .mmt(percentiles=(1, 99), ci_level=0.95, nsim=5000, seed=None, by=0.1)
        """Minimum mortality (minimum risk) exposure, searched between the
        given percentiles, with a simulation interval.

        The result of the most recent call is kept and its point estimate is
        the default reference for `predict`, `rr_at`,
        `attributable` and `figure`. The point estimate does not
        depend on ``seed`` or ``nsim``; only the interval does. Repeated
        calls with the same arguments return the same object.
        """

    .predict(at=None, percentiles=None, cen=None, by=None, from_=None, to=None, lag=None, bylag=1, cumul=False, ci_level=0.95)
        """Exposure-lag-response predictions (`crosspred`).

        ``percentiles`` gives the grid as percentiles of the exposure instead
        of values. ``cen`` defaults to the MMT (computed on first use);
        ``cen=False`` leaves the prediction uncentred.
        """

    .reduce(type='overall', value=None, cen=None, **kwargs)
        """One-dimensional reduction (`crossreduce`), e.g. the
        overall cumulative curve for a second-stage meta-analysis.
        """

    .rr_at(percentiles=(1, 2.5, 10, 90, 97.5, 99), cen=None, ci_level=0.95)
        """Overall cumulative association at exposure percentiles, relative
        to ``cen`` (default the MMT): the numbers a results table reports.

        For a log or logit link the effect column is ``rr`` (exponentiated;
        for a logit link it is an odds ratio, as R's ``allRRfit`` is, and
        `summary` labels it OR).
        For any other link (a Gaussian model, say) it is ``effect``, on the
        scale of the linear predictor, since a ratio has no meaning there.

        Percentiles run from 0 to 100. Returns a DataFrame with columns
        ``percentile``, the exposure under its own name, the effect, ``low``
        and ``high``.
        """

    .attributable(cen=None, dir='back', extreme_percentiles=(2.5, 97.5), ci_level=0.95, nsim=5000, seed=None)
        """Attributable numbers and fractions for total, cold and heat, and
        their extreme and moderate parts (`attr_table`), with
        ``cen`` (default the MMT) as the counterfactual. Cold is everything
        below ``cen`` and heat everything above it. With a ``cen`` that is not
        the MMT, a side where the risk falls below that at ``cen`` has a
        negative fraction, which is a valid result.

        Returns a DataFrame with one row per component and columns
        ``component``, ``range``, ``an``, ``an_low``, ``an_high``, ``af``,
        ``af_low`` and ``af_high``. ``af`` is a proportion (0.08 is 8%).
        """

    .qaic()
        """Quasi-AIC of the model (`qaic`). Lower is better.
        """

    .figure(cen=None, by=None, percentiles=(1, 10, 50, 90, 99), hist=True, xlab=None, ylab='RR', title=None, ax=None, **kwargs)
        """The overall cumulative exposure-response curve with the MMT, a
        percentile axis and the exposure distribution (see
        `plot.plot_overall_risk`). With ``cen``, the dashed line and
        the split between cold and heat are at that value.
        """

    .plot(ptype=None, cen=None, by=None, **kwargs)
        """Any of the ``CrossPred`` plots (``overall``, ``slices``, ``contour``, ``3d``).
        """

    .summary_figure(cen=None, by=None, **kwargs)
        """The four-panel figure (`plot.summary_figure`).
        """

    .summary(nsim=2000, seed=0)
        """A short report. The minimum-risk exposure and its interval are
        those of the most recent `mmt` (also computed, with seed 0, by
        `predict`, `rr_at` and the other methods that need a
        reference); ``nsim`` and ``seed`` apply only when none has been
        computed yet. The report states which draws it used.
        """
```

## dl.percentile_knots

```python
dl.percentile_knots(x, percentiles=(10, 75, 90))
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
```

## dl.percentile_of

```python
dl.percentile_of(x, values)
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
```
