# Bases and cross-bases

The building blocks, as in R: a one-dimensional basis for the exposure or the lags, and the cross-basis that combines the two.

## dl.crossbasis

```python
dl.crossbasis(x, lag=None, argvar=None, arglag=None, group=None)
"""Generate a cross-basis matrix.

Parameters
----------
x : array_like
    A time series vector, or a matrix of exposure histories with
    ``lag[1] - lag[0] + 1`` columns (see `exphist`).
lag : int or (int, int)
    Maximum lag, or ``(min lag, max lag)``. Defaults to ``(0, ncol(x)-1)``
    for matrix input.
argvar : dict
    Basis specification for the predictor space, e.g.
    ``{"fun": "ns", "df": 5}`` or ``{"fun": "thr", "thr_value": 25}``.
    Defaults to ``fun="ns"``.
arglag : dict
    Basis specification for the lag space. Defaults to a single stratum
    over all lags (a moving sum) when empty or when ``lag[0] == lag[1]``.
    The coefficient of a single stratum is the effect of one unit on one
    lag, the same for every lag. The cumulative effect of holding the
    exposure over all lags is that times the number of lags, and it is what
    `CrossPred.overall` gives.
    An intercept is included by default, as in R.
group : array_like, optional
    Grouping factor for time series made of several consecutive series
    (lags are not computed across groups).

Returns
-------
CrossBasis
    One row per observation. The first ``lag`` rows are NaN, since their
    history is incomplete.

Examples
--------
A natural spline of temperature and of the lags, over lags 0 to 21:

>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> cb = dl.crossbasis(df.temp, lag=21,
...                    argvar={"fun": "ns", "knots": dl.percentile_knots(df.temp, [10, 75, 90])},
...                    arglag={"fun": "ns", "knots": dl.logknots(21, 3)})
>>> cb.df, cb.shape
((4, 5), (5114, 20))

A linear threshold model for heat above 25 °C, with the same effect at each
of lags 0 to 3:

>>> dl.crossbasis(df.temp, lag=3, argvar={"fun": "thr", "thr_value": 25},
...               arglag={"fun": "strata"}).shape
(5114, 1)
"""
```

## dl.CrossBasis

```python
class dl.CrossBasis
"""A cross-basis matrix for a distributed lag (non-)linear model.

Attributes
----------
matrix : ndarray (n, vx * vl)
df : (int, int)
    Number of basis columns in the predictor and lag spaces.
range : (float, float)
    Range of the predictor.
lag : ndarray [lag0, lag1]
argvar, arglag : dict
    Function name and attributes for each dimension, used to rebuild
    the bases at prediction time.
group : int or None
    Number of groups if ``group`` was used.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> cb = dl.crossbasis(df.temp, lag=3, argvar={"fun": "lin"}, arglag={"fun": "ns", "df": 2})
>>> cb.to_dataframe("cb").columns.tolist()
['cb_v1_l1', 'cb_v1_l2']
"""

    .colnames
        """Column labels, as in R.
        """

    .to_dataframe(name='cb', index=None)
        """Return a DataFrame with columns ``{name}_v{i}_l{j}``, ready to be
        joined to a data frame and used in a statsmodels formula.

        The index of the pandas object the cross-basis was built from is
        carried over, so ``data.join(cb.to_dataframe("cb"))`` aligns even
        when ``data`` does not have a default RangeIndex (after a groupby or
        a filter, say). Pass ``index`` to override it.
        """

    .basis_var(x)
        """Predictor-space basis evaluated at ``x``.
        """

    .basis_lag(lags)
        """Lag-space basis evaluated at ``lags``.
        """

    .summary()
        """The two bases, their knots and the lag period, as text to print.
        """
```

## dl.onebasis

```python
dl.onebasis(x, fun='ns', cen=None, **kwargs)
"""Generate a basis matrix for a vector ``x``.

Parameters
----------
x : array_like
fun : str or callable
    Basis function name (``"ns"`` by default) or a callable
    ``f(x, **kwargs) -> (matrix, attrs)``.
cen : float, optional
    Centring value kept for the prediction stage (not applied here).
**kwargs
    Arguments passed to the basis function (R spellings accepted).

Returns
-------
OneBasis
    Behaves like a numpy array, and rebuilds itself on new values.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> season = dl.onebasis(df.time, "ns", df=7 * 14)     # 7 df a year for 14 years
>>> season.to_dataframe("ns_time").shape
(5114, 98)
"""
```

## dl.OneBasis

```python
class dl.OneBasis
"""A one-dimensional basis matrix with the information to rebuild it.

Attributes
----------
matrix : ndarray (n, k)
fun : str or callable
attrs : dict
    Attributes returned by the basis function (knots, thresholds, ...).
range : (float, float)
    Range of the original ``x``.
cen : float or None
    Centring value stored for later use in prediction (optional).

Examples
--------
>>> import dlnmpy as dl
>>> b = dl.onebasis([0, 10, 20, 30], "ns", df=2)
>>> b.shape, b.fun_name
((4, 2), 'ns')
>>> b.transform([15]).shape          # the same spline at a new value
(1, 2)
"""

    .colnames
        """Column labels, as in R.
        """

    .fun_name
        """Name of the basis function.
        """

    .pred_args()
        """Arguments to re-apply the same transformation to new data.
        """

    .transform(x)
        """Apply the stored transformation to new values ``x``.
        """

    .to_dataframe(name='b', index=None)
        """DataFrame of the basis columns.

        The index of the pandas object the basis was built from is carried
        over, so ``data.join(basis.to_dataframe(...))`` aligns even when
        ``data`` does not have a default RangeIndex. Pass ``index`` to
        override it.
        """
```

## Basis functions

The functions in `dlnmpy.basis`. Their names are the values of `fun` in `argvar` and `arglag`.

### dl.lin

```python
dl.lin(x, intercept=False)
"""Linear basis: ``x`` (optionally preceded by a column of ones).

Parameters
----------
x : array_like
intercept : bool
    Add a column of ones.

Returns
-------
tuple (ndarray, dict)
    The basis matrix, one row per value of ``x``, and the arguments needed
    to rebuild it on new values.

Examples
--------
>>> import dlnmpy as dl
>>> basis, args = dl.lin([10, 20, 30])
>>> basis.ravel().tolist()
[10.0, 20.0, 30.0]
"""
```

### dl.poly

```python
dl.poly(x, degree=1, scale=None, intercept=False)
"""Polynomial basis ``(x/scale)^k`` for ``k = 1..degree`` (``0..degree``
with intercept). ``scale`` defaults to ``max(abs(x))``.

Parameters
----------
x : array_like
degree : int
    Highest power.
scale : float, optional
    Divisor applied to ``x`` before taking powers.
intercept : bool
    Add the zeroth power, a column of ones.

Returns
-------
tuple (ndarray, dict)
    The basis matrix, one row per value of ``x``, and the arguments needed
    to rebuild it on new values.

Examples
--------
>>> import dlnmpy as dl
>>> basis, args = dl.poly([10, 20, 40], degree=2)
>>> basis.tolist()
[[0.25, 0.0625], [0.5, 0.25], [1.0, 1.0]]
"""
```

### dl.strata

```python
dl.strata(x, df=1, breaks=None, ref=1, intercept=False)
"""Indicator variables for strata of ``x`` defined by ``breaks``
(left-closed intervals ``[a, b)``). Without ``breaks``, ``df`` strata are
formed at equally spaced quantiles. ``ref`` (1-based) is the reference
stratum dropped from the basis (``0`` keeps all, only with intercept).

Parameters
----------
x : array_like
df : int
    Number of columns, when ``breaks`` is not given.
breaks : array_like, optional
    Cut-points between the strata.
ref : int
    Reference stratum, counted from 1.
intercept : bool
    Add a column for the intercept.

Returns
-------
tuple (ndarray, dict)
    The basis matrix, one row per value of ``x``, and the arguments needed
    to rebuild it on new values.

Examples
--------
>>> import dlnmpy as dl
>>> basis, args = dl.strata([5, 15, 25], breaks=[10, 20])   # reference: below 10
>>> basis.tolist()
[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]]
"""
```

### dl.thr

```python
dl.thr(x, thr_value=None, side=None, intercept=False)
"""Threshold (hockey-stick) functions.

``side`` is ``"h"`` (linear above the threshold, zero below), ``"l"``
(linear below) or ``"d"`` (double threshold: two columns, linear below
``thr_value[0]`` and above ``thr_value[-1]``). The default is ``"d"`` when
two thresholds are given and ``"h"`` otherwise; the default threshold is
the median of ``x``.

Parameters
----------
x : array_like
thr_value : float or (float, float), optional
    Threshold, or the low and high thresholds.
side : {"h", "l", "d"}, optional
    Linear above, below, or on both sides.
intercept : bool
    Add a column of ones.

Returns
-------
tuple (ndarray, dict)
    The basis matrix, one row per value of ``x``, and the arguments needed
    to rebuild it on new values.

Examples
--------
>>> import dlnmpy as dl
>>> basis, args = dl.thr([10, 20, 30], thr_value=25)        # heat above 25
>>> basis.ravel().tolist()
[0.0, 0.0, 5.0]
>>> dl.thr([10, 20, 30], thr_value=[15, 25])[0].tolist()    # cold below 15, heat above 25
[[5.0, 0.0], [-0.0, 0.0], [-0.0, 5.0]]
"""
```

### dl.integer

```python
dl.integer(x, values=None, intercept=False)
"""One indicator column per (integer) value of ``x``; the first level is
dropped unless ``intercept`` is True. Used for unconstrained DLMs.

Parameters
----------
x : array_like
values : array_like, optional
    The levels. Defaults to the values found in ``x``.
intercept : bool
    Keep the first level.

Returns
-------
tuple (ndarray, dict)
    The basis matrix, one row per value of ``x``, and the arguments needed
    to rebuild it on new values.

Examples
--------
>>> import dlnmpy as dl
>>> basis, args = dl.integer([0, 1, 2], intercept=True)     # one parameter per lag
>>> basis.tolist()
[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
"""
```

### dl.ns

```python
dl.ns(x, df=None, knots=None, intercept=False, Boundary_knots=None, **kw)
"""Natural cubic spline, the same matrix as R's ``splines::ns``.

Linear beyond the boundary knots. This is the usual choice for the
exposure and for the lags.

Parameters
----------
x : array_like
df : int, optional
    Degrees of freedom. Knots then go at equally spaced quantiles.
knots : array_like, optional
    Internal knots, instead of ``df``.
intercept : bool
    Include the intercept in the basis.
Boundary_knots : (float, float), optional
    Outer knots, by default the range of ``x``. ``boundary_knots`` and R's
    ``Boundary.knots`` are accepted too.

Returns
-------
tuple (ndarray, dict)
    The basis matrix, one row per value of ``x``, and the arguments needed
    to rebuild it on new values.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> basis, args = dl.ns(df.temp, knots=dl.percentile_knots(df.temp, [10, 75, 90]))
>>> basis.shape
(5114, 4)
"""
```

### dl.bs

```python
dl.bs(x, df=None, knots=None, degree=3, intercept=False, Boundary_knots=None, **kw)
"""B-spline, the same matrix as R's ``splines::bs``.

Parameters
----------
x : array_like
df : int, optional
    Degrees of freedom. Knots then go at equally spaced quantiles.
knots : array_like, optional
    Internal knots, instead of ``df``.
degree : int
    Degree of the piecewise polynomial. 2 is common for temperature.
intercept : bool
    Include the intercept in the basis.
Boundary_knots : (float, float), optional
    Outer knots, by default the range of ``x``. ``boundary_knots`` and R's
    ``Boundary.knots`` are accepted too.

Returns
-------
tuple (ndarray, dict)
    The basis matrix, one row per value of ``x``, and the arguments needed
    to rebuild it on new values.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> basis, args = dl.bs(df.temp, degree=2, knots=dl.percentile_knots(df.temp, [10, 75, 90]))
>>> basis.shape
(5114, 5)
"""
```

### dl.ps

```python
dl.ps(x, df=10, knots=None, degree=3, intercept=False, fx=False, S=None, diff=2)
"""P-spline basis (B-spline with equally spaced knots) and its
difference penalty matrix ``S`` (port of ``dlnm::ps``).

Parameters
----------
x : array_like
df : int
    Basis dimension.
knots : array_like, optional
    The full knot sequence, or its two outer limits.
degree : int
    Degree of the piecewise polynomial.
intercept : bool
    Include the intercept in the basis.
fx : bool
    Leave the basis unpenalised.
S : array_like, optional
    Penalty matrix to use instead of the default.
diff : int
    Order of the difference penalty.

Returns
-------
tuple (ndarray, dict)
    The basis matrix, one row per value of ``x``, and the arguments needed
    to rebuild it on new values. The penalty matrix is in
    the ``"S"`` entry.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> basis, args = dl.ps(df.temp, df=9)
>>> basis.shape, args["S"].shape
((5114, 9), (9, 9))
"""
```

### dl.cr

```python
dl.cr(x, df=10, knots=None, intercept=False, fx=False, S=None)
"""Cubic regression spline basis with its penalty (port of ``dlnm::cr``,
which wraps mgcv's ``smooth.construct.cr.smooth.spec``).

Knots default to quantiles of the unique values of ``x``; the first column
is dropped unless ``intercept``. Values beyond the outer knots are
extrapolated linearly, as in mgcv.

Parameters
----------
x : array_like
df : int
    Basis dimension.
knots : array_like, optional
    All knots, outer ones included.
intercept : bool
    Include the intercept in the basis.
fx : bool
    Leave the basis unpenalised.
S : array_like, optional
    Penalty matrix to use instead of the default.

Returns
-------
tuple (ndarray, dict)
    The basis matrix, one row per value of ``x``, and the arguments needed
    to rebuild it on new values. The penalty matrix is in
    the ``"S"`` entry.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> basis, args = dl.cr(df.temp, df=8)
>>> basis.shape, args["S"].shape
((5114, 8), (8, 8))
"""
```

## Knots

### dl.logknots

```python
dl.logknots(x, nk=None, fun='ns', df=1, degree=3, intercept=True)
"""Knots at equally spaced values on the log scale of the lags.

``x`` is a lag range (length 1 or 2) or a vector whose range is used.
The number of knots is ``nk`` or derived from ``fun``/``df``/``degree``/
``intercept`` for the lag basis (note ``intercept=True`` by default, as
the lag basis in a cross-basis includes an intercept).

Parameters
----------
x : int, (int, int) or array_like
    Maximum lag, lag range, or a vector whose range is used.
nk : int, optional
    Number of knots.
fun : {"ns", "bs", "strata"}
    Basis the knots are for, used with ``df`` when ``nk`` is not given.
df : int
    Degrees of freedom of that basis.
degree : int
    Degree, for ``fun="bs"``.
intercept : bool
    Whether that basis has an intercept.

Returns
-------
ndarray
    The knots.

Examples
--------
>>> import dlnmpy as dl
>>> dl.logknots(21, 3).round(2).tolist()
[1.01, 2.78, 7.64]
"""
```

### dl.equalknots

```python
dl.equalknots(x, nk=None, fun='ns', df=1, degree=3, intercept=False)
"""Knots at equally spaced values along the range of ``x``.

Parameters
----------
x : array_like
nk : int, optional
    Number of knots.
fun : {"ns", "bs", "strata"}
    Basis the knots are for, used with ``df`` when ``nk`` is not given.
df : int
    Degrees of freedom of that basis.
degree : int
    Degree, for ``fun="bs"``.
intercept : bool
    Whether that basis has an intercept.

Returns
-------
ndarray
    The knots.

Examples
--------
>>> import dlnmpy as dl
>>> dl.equalknots([0, 40], 3).tolist()
[10.0, 20.0, 30.0]
"""
```

## Lags and exposure histories

### dl.exphist

```python
dl.exphist(exp, times=None, lag=None, fill=0.0)
"""Build a matrix of exposure histories (port of ``dlnm::exphist``).

Given an exposure profile ``exp`` observed at consecutive integer times
``1..len(exp)``, returns for each of ``times`` a row with the exposures
experienced at lags ``lag[0]..lag[1]`` before it. Times outside the
observed profile are padded with ``fill``.

Parameters
----------
exp : array_like
    Exposure at times 1, 2, 3 and so on.
times : array_like of int, optional
    Times to give the history for. Defaults to all of them.
lag : int or (int, int), optional
    Lag period. Defaults to the whole profile.
fill : float
    Exposure assumed outside the profile.

Returns
-------
ndarray
    One row per time and one column per lag, ready for
    `crossbasis` or the ``at`` argument of
    `crosspred`.

Examples
--------
>>> import dlnmpy as dl
>>> dl.exphist([10, 20, 30], times=[2, 3], lag=2).tolist()
[[20.0, 10.0, 0.0], [30.0, 20.0, 10.0]]
"""
```

### dl.lag_matrix

```python
dl.lag_matrix(v, k, group=None)
"""Matrix of lagged copies of the series ``v`` (port of ``tsModel::Lag``).

Column ``j`` holds ``v`` shifted by ``k[j]`` positions (positive lags
shift forward in time, so the first ``k[j]`` rows are NaN). With
``group``, the series is broken at group boundaries and lagged within
each group, as for seasonal or multi-city series stacked vertically.

Parameters
----------
v : array_like
    The series, in time order.
k : int or array_like of int
    Lags, one per column.
group : array_like, optional
    Labels of separate series stacked in ``v``.

Returns
-------
ndarray
    ``len(v)`` rows and one column per lag, NaN where the history is missing.

Examples
--------
>>> import dlnmpy as dl
>>> dl.lag_matrix([1, 2, 3], [0, 1]).tolist()
[[1.0, nan], [2.0, 1.0], [3.0, 2.0]]
"""
```

### dl.mklag

```python
dl.mklag(lag)
"""Normalise a lag specification to an integer pair ``[lag0, lag1]``.

A scalar ``L >= 0`` means ``[0, L]``; a negative scalar ``L`` means
``[L, 0]``. A pair is returned as given (rounded).

Parameters
----------
lag : int or (int, int)

Returns
-------
ndarray
    ``[first lag, last lag]``.

Examples
--------
>>> import dlnmpy as dl
>>> dl.mklag(21).tolist(), dl.mklag((2, 8)).tolist()
([0, 21], [2, 8])
"""
```

### dl.seqlag

```python
dl.seqlag(lag, by=1.0)
"""Sequence of lag values from ``lag[0]`` to ``lag[1]`` in steps ``by``.

Parameters
----------
lag : (int, int)
    First and last lag, as `mklag` returns.
by : float
    Step.

Returns
-------
ndarray
    The lags.

Examples
--------
>>> import dlnmpy as dl
>>> dl.seqlag(dl.mklag(3)).tolist()
[0.0, 1.0, 2.0, 3.0]
"""
```

## Small helpers from R

### dl.quantile7

```python
dl.quantile7(x, probs)
"""R's default ``quantile(x, probs, type=7)``, ignoring NaN.

Parameters
----------
x : array_like
probs : array_like
    Probabilities from 0 to 1. (The percentile arguments elsewhere in dlnmpy
    run from 0 to 100.)

Returns
-------
ndarray
    The quantiles.

Examples
--------
>>> import dlnmpy as dl
>>> dl.quantile7([1, 2, 3, 4], [0.5]).tolist()
[2.5]
"""
```

### dl.pretty

```python
dl.pretty(x, n=5, min_n=None, shrink_sml=0.75, high_u_bias=1.5, u5_bias=None, eps_correct=0, f_min=9.5367431640625e-07)
"""Equivalent of R's ``pretty.default``.

Computes a sequence of about ``n + 1`` equally spaced "round" values
covering the range of ``x``. Non-integer ``n`` is truncated, as R's
``asInteger`` does. ``min_n`` defaults to ``n %/% 3``.

Parameters
----------
x : array_like
n : float
    Roughly how many intervals.
min_n, shrink_sml, high_u_bias, u5_bias, eps_correct, f_min
    As in R, seldom needed.

Returns
-------
ndarray
    The values.

Examples
--------
>>> import dlnmpy as dl
>>> dl.pretty([0, 23]).tolist()
[0.0, 5.0, 10.0, 15.0, 20.0, 25.0]
"""
```
