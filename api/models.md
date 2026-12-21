# Model fitting

`crosspred` and `crossreduce` only need the cross-basis coefficients and their covariance matrix, so any fitting library works. These helpers reproduce R's `glm`, `survival::clogit` and `mgcv::gam(paraPen=)` closely enough that the results match R to the precision given on the [validation](../validation.md) page.

## dl.design_matrix

```python
dl.design_matrix(data, *terms, intercept=True)
"""Column-bind a DataFrame with any number of basis objects/arrays.

``terms`` may be ``CrossBasis``/``OneBasis`` objects (use their
``to_dataframe`` names), tuples ``(name, obj)`` or DataFrames.

Parameters
----------
data : DataFrame
    The data the bases were built from. Only its index is used.
*terms
    Bases, ``(name, basis)`` pairs or DataFrames.
intercept : bool
    Add a column of ones. Use False when the columns go into a formula, which
    has its own intercept.

Returns
-------
DataFrame
    One column per basis column, named ``{name}_v1_l1`` and so on.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> cb = dl.crossbasis(df.temp, lag=3, argvar={"fun": "lin"}, arglag={"fun": "ns", "df": 2})
>>> X = dl.design_matrix(df, ("cb", cb), intercept=False)
>>> X.columns.tolist()
['cb_v1_l1', 'cb_v1_l2']
"""
```

## dl.fit_glm

```python
dl.fit_glm(formula, data, family='quasipoisson', drop_aliased=True, offset=None, exposure=None, freq_weights=None, var_weights=None, **kwargs)
"""Fit a GLM with statsmodels' formula API.

``family`` is one of ``"quasipoisson"`` (Poisson with Pearson dispersion,
as in R), ``"poisson"``, ``"gaussian"``, ``"binomial"``,
``"quasibinomial"``. Rows with missing values are dropped, as R's ``glm``
does by default. With ``drop_aliased=True`` linearly dependent design
columns are removed before fitting (R reports them as ``NA``
coefficients), which keeps the residual degrees of freedom, and hence
the dispersion and standard errors, identical to R's.

``offset``, ``exposure``, ``freq_weights`` and ``var_weights`` are
arguments of the model rather than of the fit, and are passed on as such;
``offset`` is R's ``offset()`` term. They are named explicitly because
``GLM.fit()`` accepts arbitrary keywords and would silently discard them.

For the quasi families the dispersion is R's: the Pearson chi-square
divided by ``n - p`` with ``n`` the number of fitted rows with a non-zero
prior weight and ``p`` the number of non-aliased coefficients, and
``res.df_resid`` is set to ``n - p`` to match. Aliased columns are found
with ``glm.fit``'s tolerance (see `aliased_columns`). This also holds with
``freq_weights``, where statsmodels itself would divide by
``sum(weights) - p``; R's ``glm(weights=)`` counts rows, not weight.

Parameters
----------
formula : str
    A patsy formula. Factors go in ``C()``.
data : DataFrame
family : str
    ``"quasipoisson"``, ``"poisson"``, ``"gaussian"``, ``"binomial"`` or
    ``"quasibinomial"``.
drop_aliased : bool
    Drop linearly dependent columns, as R does.
offset, exposure, freq_weights, var_weights : array_like, optional
    One value per row of ``data``.
**kwargs
    Options of statsmodels' ``GLM.fit``, such as ``maxiter`` or ``cov_type``.
    Anything else raises ``TypeError``.

Returns
-------
GLMResultsWrapper
    The statsmodels results object, with the names of dropped columns in
    ``aliased``.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> cb = dl.crossbasis(df.temp, lag=21, argvar={"fun": "ns", "df": 4}, arglag={"fun": "ns", "df": 4})
>>> season = dl.onebasis(df.time, "ns", df=7 * 14)
>>> X = dl.design_matrix(df, ("cb", cb), ("season", season), intercept=False)
>>> model = dl.fit_glm("death ~ " + " + ".join(X.columns) + " + C(dow)", df.join(X))
>>> pred = dl.crosspred(cb, model, cen=21, at=[30], name="cb")
>>> pred.overall().round(3)
    var    fit    low   high
0  30.0  0.941  0.875  1.013
"""
```

## dl.fit_clogit

```python
dl.fit_clogit(y, X, groups, **kwargs)
"""Conditional logistic regression (matched case-control designs), the
Python counterpart of ``survival::clogit``.

Uses statsmodels' ``ConditionalLogit`` fitted by Newton-Raphson with a
tight tolerance. The default BFGS optimiser can stop early on flat
likelihoods and give coefficients that differ from R's at the second
decimal, so it is not used. statsmodels' Newton takes full steps, and on
designs with large columns it can overflow and return non-finite
coefficients. Only in that case is the model refitted from zero with a
step-halving Newton method, as ``survival::coxph`` uses throughout.

Rows with a missing value in ``y``, any column of ``X`` or ``groups`` are
dropped before fitting, as ``clogit`` does through ``na.action``. A
cross-basis built from a time series always has such rows (the first
``lag`` of each series). The number dropped is stored as ``res.n_dropped``.

Parameters
----------
y : array_like
    1 for the case (or the case day), 0 for its controls.
X : DataFrame or ndarray
    Design, one row per value of ``y``. No intercept.
groups : array_like
    Label of the matched set each row belongs to.
**kwargs
    Passed to statsmodels' ``ConditionalLogit.fit``.

Returns
-------
ConditionalResultsWrapper
    The statsmodels results object, with ``converged`` and ``n_dropped``.

Examples
--------
Occupational exposure in a nested case-control study, with exposure
histories over lags 3 to 40 years:

>>> import numpy as np
>>> import dlnmpy as dl
>>> nested = dl.datasets.nested()
>>> exposure = nested.filter(regex="^exp").to_numpy()       # by 5-year age period from age 15
>>> history = np.vstack([dl.exphist(np.repeat(np.r_[0, 0, 0, e], 5), times=[age], lag=(3, 40))
...                      for age, e in zip(nested.age, exposure)])
>>> cb = dl.crossbasis(history, lag=(3, 40), argvar={"fun": "lin"},
...                    arglag={"fun": "ns", "knots": [10, 30], "intercept": False})
>>> res = dl.fit_clogit(nested.case, cb.to_dataframe("cb"), groups=nested.riskset)
>>> dl.crosspred(cb, res, at=[50], name="cb").overall().round(3)    # odds ratios
    var    fit    low   high
0  50.0  2.466  1.307  4.653
"""
```

## dl.extract_coef_vcov

```python
dl.extract_coef_vcov(model, name, kind, ncol)
"""Return ``(coef, vcov)`` for the ``ncol`` columns of basis ``name``.

Parameters
----------
model : fitted model
    Anything with named ``params`` and ``cov_params()``.
name : str
    Name of the basis in the design.
kind : {"cb", "one"}
    Cross-basis or one-dimensional basis.
ncol : int
    Number of columns of the basis.

Returns
-------
tuple (ndarray, ndarray)
    Coefficients and covariance matrix, in basis order.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
>>> coef, vcov = dl.extract_coef_vcov(fit.model, "cb", "cb", fit.cb.ncol)
>>> coef.shape, vcov.shape
((20,), (20, 20))
"""
```

## dl.get_link

```python
dl.get_link(model, model_link=None)
"""Best-effort extraction of the link function name from a results object.

Parameters
----------
model : fitted model
model_link : str, optional
    Returned as it is when given.

Returns
-------
str or None
    ``"log"``, ``"logit"``, ``"identity"`` and so on, or None if unknown.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
>>> dl.get_link(fit.model)
'log'
"""
```

## Penalised DLNMs

See also the [penalised DLNMs guide](../penalized.md).

### dl.cbpen

```python
dl.cbpen(cb, sp=-1, add_slag=None)
"""Penalty matrices for a cross-basis with penalised bases.

Parameters
----------
cb : CrossBasis or OneBasis
    Built with ``ps`` or ``cr`` in at least one dimension.
sp : float or array_like
    Smoothing parameters to store. -1 means they are to be estimated.
add_slag : array_like or list, optional
    Extra penalties on the lag dimension, as vectors (diagonals) or matrices.

Returns
-------
dict
    The penalty matrices (``Svar``, ``Slag``, ...), ``rank`` and ``sp``.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps().iloc[:1500]
>>> cb = dl.crossbasis(df.temp, lag=10, argvar={"fun": "cr", "df": 6}, arglag={"fun": "ps", "df": 5})
>>> pen = dl.cbpen(cb)
>>> pen["Svar"].shape, pen["rank"]
((30, 30), {'Svar': 25, 'Slag': 18})
"""
```

### dl.fit_pgam

```python
dl.fit_pgam(formula, data, penalties, family='quasipoisson', method='reml', sp=None, **kwargs)
"""Penalised GLM from a formula, the Python counterpart of
``mgcv::gam(formula, family, paraPen=list(cb=cbPen(cb)), method="REML")``.

``penalties`` maps a design-column prefix (the ``name`` given to
``CrossBasis.to_dataframe``) to the output of `cbpen` or to a
list of penalty matrices for those columns. Rows with missing values are
dropped, as R does.

Parameters
----------
formula : str
data : DataFrame
penalties : dict
    Name of a basis in the design to its penalties, ``{"cb": cbpen(cb)}``.
family : str
    As in `fit_glm`.
method : {"reml", "ml"}
    Criterion for the smoothing parameters.
sp : array_like, optional
    Fixed smoothing parameters.
**kwargs
    ``offset``, ``weights`` or ``maxiter``, for `fit_pglm`.

Returns
-------
PenalizedGLMResults
    Works with `crosspred` like any other model. Check
    ``converged``.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps().iloc[:1500]
>>> cb = dl.crossbasis(df.temp, lag=10, argvar={"fun": "cr", "df": 6}, arglag={"fun": "ps", "df": 5})
>>> X = dl.design_matrix(df, ("cb", cb), ("season", dl.onebasis(df.time, "ns", df=28)), intercept=False)
>>> fit = dl.fit_pgam("death ~ " + " + ".join(X.columns), df.join(X), {"cb": dl.cbpen(cb)})
>>> fit.converged, fit.edf_by("cb") < cb.ncol
(True, True)
>>> pred = dl.crosspred(cb, fit, cen=21, name="cb")
"""
```

### dl.fit_pglm

```python
dl.fit_pglm(y, X, penalties, family='poisson', method='reml', sp=None, offset=None, weights=None, exog_names=None, penalty_names=None, maxiter=200)
"""Fit a penalised GLM ``g(E y) = X beta`` with penalty ``sum_k sp_k beta' S_k beta``.

Parameters
----------
y : (n,) array
X : (n, p) array or DataFrame (column names are used for ``params``)
penalties : list of (p, p) arrays
    Penalty matrices, zero-padded to the full coefficient vector.
family : {"poisson", "quasipoisson", "gaussian", "binomial", "quasibinomial"}
method : {"reml", "ml"}
    Criterion for the smoothing parameters (ignored if ``sp`` is given).
sp : array_like, optional
    Fixed smoothing parameters; if given no outer optimisation is done
    and ``converged`` reports the inner penalised IRLS.
maxiter : int
    Iteration limit of the BFGS stage of the smoothing-parameter search.
    The Nelder-Mead stage that follows is limited to 2000 iterations.
offset : array_like, optional
    One value per row.
weights : array_like, optional
    Prior weights.
exog_names, penalty_names : list of str, optional
    Names for the coefficients and the penalties.

Returns
-------
PenalizedGLMResults

Notes
-----
The smoothing parameters are selected with a general-purpose optimiser on
numerical derivatives, where mgcv uses Newton's method on analytic ones.
The fit given the smoothing parameters is checked against mgcv; the
selection itself is checked only on the models of Gasparrini et al.
(2017), and on flat or badly conditioned criteria it can stop at other
smoothing parameters with almost the same score. ``res.convergence``
says whether the search met its own stopping rule or was accepted on a
gradient check.

Examples
--------
>>> import numpy as np
>>> import dlnmpy as dl
>>> x = np.linspace(0, 1, 200)
>>> y = np.random.default_rng(1).poisson(np.exp(1 + np.sin(6 * x)))
>>> B = dl.onebasis(x, "ps", df=10)
>>> X = np.column_stack([np.ones(200), B])
>>> S = np.zeros((11, 11))
>>> S[1:, 1:] = B.attrs["S"]                 # the intercept is not penalised
>>> fit = dl.fit_pglm(y, X, [S], family="poisson")
>>> fit.converged, fit.edf_total < 11
(True, True)
"""
```

### dl.PenalizedGLMResults

```python
class dl.PenalizedGLMResults
"""Result of `fit_pglm` / `fit_pgam`.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps().iloc[:1500]
>>> cb = dl.crossbasis(df.temp, lag=10, argvar={"fun": "cr", "df": 6}, arglag={"fun": "ps", "df": 5})
>>> X = dl.design_matrix(df, ("cb", cb), intercept=False)
>>> fit = dl.fit_pgam("death ~ " + " + ".join(X.columns), df.join(X), {"cb": dl.cbpen(cb)}, sp=[10, 10])
>>> fit.sp.tolist(), fit.convergence
([10.000000000000002, 10.000000000000002], 'fixed sp')
"""

    .cov_params()
        """Covariance matrix of the coefficients.
        """

    .bse
        """Standard errors of the coefficients.
        """

    .edf_total
        """Total effective degrees of freedom.
        """

    .fittedvalues
        """Alias of ``fitted_values`` (statsmodels spelling), so helpers such as
        `qaic` accept either kind of result.
        """

    .edf_by(prefix)
        """Effective degrees of freedom of the basis named ``prefix`` (the
        ``name`` given to ``to_dataframe``).
        """

    .summary()
        """Smoothing parameters, scale and convergence, as text to print.
        """
```
