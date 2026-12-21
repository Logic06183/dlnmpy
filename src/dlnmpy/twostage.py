"""Bridges between the two stages of a multi-location DLNM analysis.

Stage 1 reduces each location's DLNM to one-dimensional coefficients
(:func:`dlnmpy.crossreduce`); stage 2 pools them with a multivariate
meta-analysis, which lives in the separate package ``mixmetapy`` (as
``mixmeta`` is separate from ``dlnm`` in R). These helpers move coefficients
out of stage 1 and pooled or BLUP coefficients back into dlnmpy's prediction
machinery. They take and return plain arrays, so neither needs ``mixmetapy``;
any pooling method that gives a coefficient vector and a covariance matrix
works with :func:`predict_reduced`.
"""

from __future__ import annotations

import numpy as np

from .core import CrossBasis, OneBasis
from .predict import CrossPred, crosspred

__all__ = ["stack_reduced", "predict_reduced"]


def stack_reduced(reduced: list) -> tuple[np.ndarray, list]:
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
    y = np.vstack([r.coef for r in reduced])
    S = [r.vcov for r in reduced]
    return y, S


def predict_reduced(basis, coef, vcov, at=None, from_=None, to=None, by=None, cen=None,
                    model_link: str = "log", ci_level: float = 0.95) -> CrossPred:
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
        Exposure grid, as in :func:`dlnmpy.crosspred`.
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
    if isinstance(basis, CrossBasis):
        av = dict(basis.argvar)
        fun = av.pop("fun")
        av.pop("cen", None)
        ob = OneBasis(matrix=np.zeros((1, basis.df[0])), fun=fun, attrs=av, range=basis.range)
    elif isinstance(basis, OneBasis):
        ob = basis
    else:
        raise TypeError("'basis' must be a CrossBasis or OneBasis")
    return crosspred(ob, coef=coef, vcov=vcov, model_link=model_link, at=at, from_=from_,
                     to=to, by=by, cen=cen, ci_level=ci_level)
