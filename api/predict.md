# Prediction and reduction

## dl.crosspred

```python
dl.crosspred(basis, model=None, coef=None, vcov=None, model_link=None, at=None, from_=None, to=None, by=None, lag=None, bylag=1, cen=None, ci_level=0.95, cumul=False, name='cb')
"""Predict exposure-lag-response associations from a fitted DLNM.

Parameters
----------
basis : CrossBasis or OneBasis
model : fitted model, optional
    A statsmodels results object (or any object with ``.params`` named
    as produced by ``basis.to_dataframe(name)`` and ``.cov_params()``).
coef, vcov : array_like, optional
    Coefficients and covariance matrix for the basis columns, used
    instead of ``model``.
model_link : str, optional
    Link function (``"log"``, ``"logit"``, ``"identity"`` ...). Extracted
    from ``model`` when possible.
at : array_like, optional
    Predictor values (vector), or a matrix of exposure histories.
from_, to, by : float, optional
    Alternative way to define the grid of predictor values.
lag : int or (int, int), optional
    Lag range for prediction; defaults to the one used in ``basis``.
bylag : float
    Step along lags (finer grids give smoother lag-response curves).
cen : float or bool, optional
    Centring value (reference). ``None``/``True`` picks an automatic
    value for continuous functions; ``False`` disables centring.
ci_level : float
cumul : bool
    Also compute incremental cumulative effects over integer lags.
name : str
    Name prefix of the basis columns in the model design (the ``name``
    given to ``to_dataframe``).

Returns
-------
CrossPred
    Estimates by exposure and lag, and the overall cumulative association.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
>>> pred = dl.crosspred(fit.cb, fit.model, at=[-10, 30], cen=21, name="cb")
>>> pred.overall().round(3)               # RR over lags 0 to 21, relative to 21 °C
    var    fit    low   high
0 -10.0  1.200  1.131  1.273
1  30.0  1.048  0.953  1.153
>>> pred.slice_var(30).round(3).head(3)   # RR at 30 °C, lag by lag
   lag    fit    low   high
0  0.0  1.053  1.026  1.080
1  1.0  1.090  1.076  1.103
2  2.0  1.074  1.059  1.089
"""
```

## dl.CrossPred

```python
class dl.CrossPred
"""Predictions from a DLNM (see `crosspred`).

The estimates are on the scale of the linear predictor. ``matfit`` and
``matse`` are (n predictor values x n lags) matrices of lag-specific
effects; ``allfit``/``allse`` are the overall cumulative effects;
``cumfit``/``cumse`` (if ``cumul=True``) the incremental cumulative
effects over integer lags. Exponentiated versions (``allRRfit``,
``matRRlow`` ...) are always available; ``is_exp`` says whether the
model link (log or logit) makes them the natural scale.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
>>> pred = fit.predict(at=[-10, 30], cen=21)
>>> pred.allRRfit.round(3).tolist()       # overall cumulative RR
[1.2, 1.048]
>>> pred.matRRfit.shape                   # exposure values by lags
(2, 22)
>>> pred.to_dataframe().shape             # the same as a long table
(44, 6)
"""

    .z
        """Normal quantile for ``ci_level`` (1.96 for 95%).
        """

    .predlag
        """The lags of the columns of ``matfit``.
        """

    .is_exp
        """True for a log or logit link, where effects are reported as ratios.
        """

    .matlow
        """Lower limit of ``matfit``.
        """

    .mathigh
        """Upper limit of ``matfit``.
        """

    .alllow
        """Lower limit of ``allfit``.
        """

    .allhigh
        """Upper limit of ``allfit``.
        """

    .cumlow
        """Lower limit of ``cumfit``, or None.
        """

    .cumhigh
        """Upper limit of ``cumfit``, or None.
        """

    .matRRfit
        """Lag-specific effects, exponentiated (exposure values by lags).
        """

    .matRRlow
        """Lower limit of ``matRRfit``.
        """

    .matRRhigh
        """Upper limit of ``matRRfit``.
        """

    .allRRfit
        """Overall cumulative effect, exponentiated: the RR (or OR) at each exposure.
        """

    .allRRlow
        """Lower limit of ``allRRfit``.
        """

    .allRRhigh
        """Upper limit of ``allRRfit``.
        """

    .cumRRfit
        """Incremental cumulative effects, exponentiated, or None.
        """

    .cumRRlow
        """Lower limit of ``cumRRfit``, or None.
        """

    .cumRRhigh
        """Upper limit of ``cumRRfit``, or None.
        """

    .overall(exp=None)
        """DataFrame of the overall cumulative association, with columns
        ``var``, ``fit``, ``low`` and ``high``: the effect of an exposure held at
        ``var`` on every lag, relative to one held at ``cen``. ``exp=False``
        gives the log scale.
        """

    .slice_var(var, exp=None, cumul=False)
        """Lag-response curve at predictor value ``var`` (DataFrame).
        """

    .slice_lag(lag, exp=None)
        """Exposure-response curve at lag ``lag`` (DataFrame).
        """

    .to_dataframe(exp=None, cumul=False)
        """Long ("tidy") table of the lag-specific effects: one row per
        predictor value and lag, with columns ``var``, ``lag``, ``fit``,
        ``se``, ``low``, ``high``. With ``cumul=True`` the incremental
        cumulative effects over integer lags are returned instead. Ready for
        pandas, seaborn, plotnine or export.
        """

    .summary()
        """What was predicted and from which model, as text to print.
        """

    .plot(*args, **kwargs)
        """Plot with `plot.plot_crosspred`: ``plot("overall")``,
        ``plot("slices", var=..., lag=...)``, ``plot("contour")`` or ``plot("3d")``.
        """
```

## dl.crossreduce

```python
dl.crossreduce(basis, model=None, type='overall', value=None, coef=None, vcov=None, model_link=None, at=None, from_=None, to=None, by=None, lag=None, bylag=1, cen=None, ci_level=0.95, name='cb')
"""Reduce a DLNM to a one-dimensional summary.

``type="overall"`` gives the overall cumulative exposure-response,
``type="lag"`` the exposure-response at lag ``value``, and
``type="var"`` the lag-response at predictor value ``value``. The
reduced coefficients/vcov can be used, e.g., in multivariate
meta-analysis.

Parameters
----------
basis : CrossBasis
model : fitted model, optional
type : {"overall", "lag", "var"}
    Which one-dimensional summary to take.
value : float, optional
    The lag or the exposure, for ``type="lag"`` and ``type="var"``.
coef, vcov : array_like, optional
    Coefficients and covariance matrix, instead of ``model``.
model_link : str, optional
at, from_, to, by : optional
    Exposure grid, as in `crosspred`.
lag : int or (int, int), optional
    Lag period to reduce over.
bylag : float
    Step along the lags, for ``type="var"``.
cen : float or bool, optional
    Reference exposure, as in `crosspred`.
ci_level : float
name : str
    Name of the basis columns in the model.

Returns
-------
CrossReduce
    Reduced ``coef`` and ``vcov``, and the fitted curve.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
>>> red = dl.crossreduce(fit.cb, fit.model, cen=21, name="cb")
>>> fit.cb.ncol, red.coef.size            # 20 parameters become 4
(20, 4)
"""
```

## dl.CrossReduce

```python
class dl.CrossReduce
"""Reduced one-dimensional summary of a DLNM (see `crossreduce`).

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
>>> red = fit.reduce(cen=21, at=[-10, 30])
>>> red.to_dataframe().round(3)
    var    fit    low   high
0 -10.0  1.200  1.131  1.273
1  30.0  1.048  0.953  1.153
"""

    .z
        """Normal quantile for ``ci_level`` (1.96 for 95%).
        """

    .is_exp
        """True for a log or logit link, where effects are reported as ratios.
        """

    .x
        """Horizontal axis: lags for ``type='var'``, predictor otherwise.
        """

    .low
        """Lower limit of ``fit``.
        """

    .high
        """Upper limit of ``fit``.
        """

    .RRfit
        """``fit``, exponentiated.
        """

    .RRlow
        """Lower limit of ``RRfit``.
        """

    .RRhigh
        """Upper limit of ``RRfit``.
        """

    .to_dataframe(exp=None)
        """The curve as a DataFrame with ``var`` (or ``lag``), ``fit``, ``low`` and
        ``high``, exponentiated for a log or logit link unless ``exp`` says otherwise.
        """

    .plot(*args, **kwargs)
        """Plot with `plot.plot_crossreduce`.
        """
```
