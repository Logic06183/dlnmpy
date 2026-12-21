# Two-stage designs

The two ends of a multi-location analysis, in `dlnmpy.twostage`. The pooling in the middle is done by [mixmetapy](https://github.com/Logic06183/mixmetapy), installed with `pip install "dlnmpy[twostage]"`.

## dl.stack_reduced

```python
dl.stack_reduced(reduced)
"""Stack the coefficients and covariances of a list of ``CrossReduce``
objects (one per location) into the ``y`` and ``S`` inputs of
``mixmetapy.mixmeta``.

Parameters
----------
reduced : list of CrossReduce
    One per location, all built with the same ``argvar`` knots and reference.

Returns
-------
tuple (ndarray, list of ndarray)
    ``y``, one row of coefficients per location, and ``S``, their covariance
    matrices.

Examples
--------
>>> import dlnmpy as dl
>>> sim = dl.datasets.simulate_cities(n_cities=3, n_days=1000)
>>> argvar = {"fun": "ns", "knots": [8, 15, 22], "boundary_knots": [-5, 40]}
>>> fits = [dl.dlnm(d, "y", "tmean", lag=10, argvar=argvar, time="time") for _, d in sim.groupby("city")]
>>> y, S = dl.stack_reduced([f.reduce(cen=18) for f in fits])
>>> y.shape, len(S), S[0].shape
((3, 4), 3, (4, 4))
"""
```

## dl.predict_reduced

```python
dl.predict_reduced(basis, coef, vcov, at=None, from_=None, to=None, by=None, cen=None, model_link='log', ci_level=0.95)
"""Exposure-response curve from reduced (one-dimensional) coefficients,
e.g. pooled or BLUP coefficients from ``mixmetapy.mixmeta``.

``basis`` is a ``CrossBasis`` whose predictor-space specification
(``argvar``) defines the one-dimensional basis, or a ``OneBasis``.

Parameters
----------
basis : CrossBasis or OneBasis
coef, vcov : array_like
    Coefficients of the exposure dimension and their covariance matrix.
at, from_, to, by : optional
    Exposure grid, as in `crosspred`.
cen : float, optional
    Reference exposure.
model_link : str
    Link of the first-stage models.
ci_level : float

Returns
-------
CrossPred
    The curve is in its overall cumulative part (``overall()``).

Examples
--------
The curve of the first city from its reduced coefficients. Pooled
coefficients from ``mixmetapy.mixmeta`` go in the same way:

>>> import dlnmpy as dl
>>> sim = dl.datasets.simulate_cities(n_cities=3, n_days=1000)
>>> argvar = {"fun": "ns", "knots": [8, 15, 22], "boundary_knots": [-5, 40]}
>>> fits = [dl.dlnm(d, "y", "tmean", lag=10, argvar=argvar, time="time") for _, d in sim.groupby("city")]
>>> y, S = dl.stack_reduced([f.reduce(cen=18) for f in fits])
>>> dl.predict_reduced(fits[0].cb, y[0], S[0], at=[25], cen=18).overall().round(2)
    var   fit   low  high
0  25.0  1.13  0.95  1.35
"""
```
