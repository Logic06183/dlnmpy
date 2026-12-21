"""Penalised GLMs with smoothing parameters chosen by REML or ML.

R users fit penalised DLNMs (Gasparrini et al. 2017) with ``mgcv::gam`` and
``paraPen`` penalties from ``cbPen``. Python has no mgcv, so this module
provides the piece that was missing: a penalised iteratively reweighted
least squares fitter whose smoothing parameters (and, for quasi families,
the scale) are chosen by maximising the Laplace-approximate restricted
marginal likelihood of Wood (2011), the criterion ``gam(method="REML")``
uses. The criterion has the terms of ``mgcv::gam.fit3``:

    V(rho) = D_p/(2 phi) - l_s(phi) + log|X'WX + S_rho|/2 - log|S_rho|_+/2
             - M_p log(2 pi phi)/2

with ``D_p`` the penalised deviance, ``l_s`` the saturated log-likelihood,
``S_rho = sum_k exp(rho_k) S_k``, ``|.|_+`` the generalised determinant and
``M_p`` the dimension of the penalty null space. ``log|S_rho|_+`` is taken
directly from the eigenvalues of ``S_rho``, where mgcv uses the stable
transform of Wood (2011, appendix B); it loses accuracy when smoothing
parameters differ by a factor of about e^20 or more. Unlike mgcv it uses a
generic quasi-Newton optimiser on ``rho`` (numerical derivatives), which is
adequate for the two or three smoothing parameters of a cross-basis; the
result is validated against ``gam`` in ``tests/test_penalized.py``.

The fitted object exposes ``params`` (named), ``cov_params()`` (Bayesian
posterior covariance ``(X'WX + S)^-1 phi``), ``edf``, ``sp``, ``scale`` and
``link`` so that :func:`dlnmpy.crosspred` and friends accept it like a
statsmodels result.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import warnings

import numpy as np
import pandas as pd
from scipy import optimize
from scipy.special import gammaln

from ._messages import need_statsmodels, unknown_family

__all__ = ["fit_pglm", "fit_pgam", "PenalizedGLMResults"]


# ----------------------------------------------------------------------------
class _Family:
    def __init__(self, name: str):
        name = name.lower()
        self.name = name
        if name in ("poisson", "quasipoisson"):
            self.link, self.scale_known = "log", name == "poisson"
        elif name in ("gaussian", "normal"):
            self.link, self.scale_known = "identity", False
        elif name in ("binomial", "quasibinomial"):
            self.link, self.scale_known = "logit", name == "binomial"
        else:
            raise unknown_family(name)

    def linkinv(self, eta):
        if self.link == "log":
            return np.exp(eta)
        if self.link == "identity":
            return eta
        return 1 / (1 + np.exp(-eta))

    def mu_eta(self, eta):  # d mu / d eta
        if self.link == "log":
            return np.exp(eta)
        if self.link == "identity":
            return np.ones_like(eta)
        p = 1 / (1 + np.exp(-eta))
        return p * (1 - p)

    def variance(self, mu):
        if self.link == "log":
            return mu
        if self.link == "identity":
            return np.ones_like(mu)
        return mu * (1 - mu)

    def dev_resids(self, y, mu, w):
        if self.link == "log":
            r = np.where(y > 0, y * np.log(np.where(y > 0, y / mu, 1.0)), 0.0) - (y - mu)
            return 2 * w * r
        if self.link == "identity":
            return w * (y - mu) ** 2
        y1 = np.where(y > 0, y * np.log(np.where(y > 0, y / mu, 1.0)), 0.0)
        y0 = np.where(y < 1, (1 - y) * np.log(np.where(y < 1, (1 - y) / (1 - mu), 1.0)), 0.0)
        return 2 * w * (y1 + y0)

    def initial_mu(self, y):
        if self.link == "log":
            return y + 0.1
        if self.link == "identity":
            return y.astype(float)
        return (y + 0.5) / 2

    def ls(self, y, w, scale):
        """Saturated log-likelihood (mgcv's ``family$ls``)."""
        nobs = int(np.sum(w > 0))
        if self.name == "poisson":
            return float(np.sum(w * (np.where(y > 0, y * np.log(np.where(y > 0, y, 1)) - y, 0.0) - gammaln(y + 1))))
        if self.name == "gaussian":
            return -nobs * np.log(2 * np.pi * scale) / 2 + np.sum(np.log(w[w > 0])) / 2
        if self.name == "binomial":
            y1 = np.where(y > 0, y * np.log(np.where(y > 0, y, 1)), 0.0)
            y0 = np.where(y < 1, (1 - y) * np.log(np.where(y < 1, 1 - y, 1)), 0.0)
            return float(np.sum(w * (y1 + y0)))
        # quasi families: extended quasi-likelihood form
        return -nobs * np.log(scale) / 2 + np.sum(np.log(w[w > 0])) / 2


# ----------------------------------------------------------------------------
@dataclass
class PenalizedGLMResults:
    """Result of :func:`fit_pglm` / :func:`fit_pgam`.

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

    params: pd.Series
    vcov: np.ndarray
    sp: np.ndarray
    scale: float
    edf: np.ndarray
    deviance: float
    reml: float
    method: str
    family: str
    link: str
    converged: bool
    fitted_values: np.ndarray
    linear_predictor: np.ndarray
    nobs: int
    reml_scale: float = float("nan")
    penalty_names: list = field(default_factory=list)
    exog_names: list = field(default_factory=list)
    endog: np.ndarray | None = field(default=None, repr=False)
    exog: np.ndarray | None = field(default=None, repr=False)
    #: how ``converged`` was decided: "fixed sp" (inner fit only), "optimiser"
    #: (the smoothing-parameter search met its own stopping rule), "gradient
    #: check" (it did not, but the gradient of the criterion is negligible),
    #: or "failed"
    convergence: str = ""

    def cov_params(self) -> pd.DataFrame:
        """Covariance matrix of the coefficients."""
        return pd.DataFrame(self.vcov, index=self.params.index, columns=self.params.index)

    @property
    def bse(self) -> pd.Series:
        """Standard errors of the coefficients."""
        return pd.Series(np.sqrt(np.diag(self.vcov)), index=self.params.index)

    @property
    def edf_total(self) -> float:
        """Total effective degrees of freedom."""
        return float(np.sum(self.edf))

    @property
    def fittedvalues(self) -> np.ndarray:
        """Alias of ``fitted_values`` (statsmodels spelling), so helpers such as
        :func:`dlnmpy.qaic` accept either kind of result."""
        return self.fitted_values

    def edf_by(self, prefix: str) -> float:
        """Effective degrees of freedom of the basis named ``prefix`` (the
        ``name`` given to ``to_dataframe``)."""
        idx = _columns_of(list(self.params.index), prefix)
        return float(np.sum(self.edf[idx]))

    def summary(self) -> str:
        """Smoothing parameters, scale and convergence, as text to print."""
        lines = [f"Penalised GLM ({self.family}, {self.link} link), smoothing by {self.method.upper()}",
                 f"observations: {self.nobs}   coefficients: {self.params.size}   total edf: {self.edf_total:.2f}",
                 "smoothing parameters: " + ", ".join(f"{n}={s:.4g}" for n, s in zip(self.penalty_names, self.sp)),
                 f"scale: {self.scale:.4f}   deviance: {self.deviance:.2f}   {self.method.upper()} score: {self.reml:.4f}",
                 f"converged: {self.converged}" + (f" ({self.convergence})" if self.convergence else "")]
        return "\n".join(lines)

    def __repr__(self):
        return (f"PenalizedGLMResults(family={self.family!r}, method={self.method!r}, "
                f"sp={np.round(self.sp, 4).tolist()}, edf={self.edf_total:.2f}, scale={self.scale:.4f})")


def _columns_of(names: list, prefix: str) -> list:
    """Indices of the design columns that belong to the basis called
    ``prefix``: the name followed by a column label of the form ``v1_l1`` /
    ``v1.l1`` (cross-basis) or ``b1`` (one-basis), as ``to_dataframe`` writes
    them. A bare ``startswith`` also picks up the columns of a second basis
    whose name extends the first (``cb`` and ``cb_o3``), and the penalty or the
    edf would silently be applied to both. Same rule as ``model._match``."""
    import re
    pat = re.compile(rf"^{re.escape(prefix)}[._]?(v\d+[._]l\d+|b\d+)$")
    return [i for i, n in enumerate(names) if n == prefix or pat.match(n)]


# ----------------------------------------------------------------------------
class ConvergenceWarning(UserWarning):
    """A penalised fit did not converge, or produced non-finite estimates."""


def _start_rho(y, X, Slist, fam, w, off, p):
    """Starting log smoothing parameters: scale each penalty so that ``sp * S``
    has trace comparable to ``X'WX``.

    The weights come from an unpenalised fit, which is cheap and usually fine.
    But the penalty is sometimes the only thing making the model estimable --
    a rare-outcome Poisson against a wide cross-basis, say -- and then the
    unpenalised fit diverges and ``trace(X'WX)`` is not finite, which used to
    leave every starting value NaN and abort the search with an opaque
    ``LinAlgError``. Fall back to weights from a lightly penalised fit, and
    then to the unit weights of the working response, so a start always exists.
    """
    def trace_from(S):
        try:
            _, W0, *_ = _pirls(y, X, S, fam, w, off)
        except (np.linalg.LinAlgError, ValueError, FloatingPointError):
            return None
        t = float(np.trace((X.T * W0) @ X))
        return t if np.isfinite(t) and t > 0 else None

    total = sum(Slist)
    tr = trace_from(np.zeros((p, p)))
    if tr is None:                                  # unpenalised fit diverged
        for mult in (1.0, 1e2, 1e4, 1e6):
            tr = trace_from(mult * total)
            if tr is not None:
                break
    if tr is None:                                  # last resort: unweighted
        tr = float(np.trace(X.T @ X))
    if not np.isfinite(tr) or tr <= 0:
        tr = float(X.shape[0])
    return np.array([np.log(tr / max(np.trace(Sk), 1e-12)) for Sk in Slist])


def _pirls(y, X, S, fam, w, offset, beta0=None, maxit=100, tol=1e-10):
    """Penalised IRLS for a fixed total penalty ``S``.

    Returns beta, W, dev, mu, eta and ``ok``, which is True only when the
    penalised deviance met the tolerance within ``maxit`` iterations and the
    estimates are finite. Callers must pass ``ok`` on: a fit that ran out of
    iterations is not a converged fit.
    """
    n, p = X.shape
    if beta0 is None:
        mu = fam.initial_mu(y)
        eta = np.log(mu) if fam.link == "log" else (mu if fam.link == "identity" else np.log(mu / (1 - mu)))
    else:
        eta = X @ beta0 + offset
        mu = fam.linkinv(eta)
    dev_old = np.inf
    beta = beta0
    ok = False
    for it in range(maxit):
        mu_eta = fam.mu_eta(eta)
        var = fam.variance(mu)
        z = (eta - offset) + (y - mu) / mu_eta
        W = w * mu_eta ** 2 / var
        XtW = X.T * W
        A = XtW @ X + S
        beta_new = np.linalg.solve(A, XtW @ z)
        eta = X @ beta_new + offset
        mu = fam.linkinv(eta)
        dev = float(np.sum(fam.dev_resids(y, mu, w)))
        pen = float(beta_new @ S @ beta_new)
        beta = beta_new
        if abs(dev + pen - dev_old) < tol * (abs(dev + pen) + 0.1):
            ok = True
            break
        dev_old = dev + pen
    mu_eta = fam.mu_eta(eta)
    W = w * mu_eta ** 2 / fam.variance(mu)
    ok = bool(ok and np.all(np.isfinite(beta)) and np.isfinite(dev))
    return beta, W, dev, mu, eta, ok


def _logdet_plus_fixed_rank(S, rank):
    """Log generalised determinant of ``S`` over its (known) rank: the sum of
    the logs of the ``rank`` largest eigenvalues. Using a fixed rank keeps the
    criterion continuous as a smoothing parameter tends to zero."""
    ev = np.sort(np.linalg.eigvalsh((S + S.T) / 2))[::-1][:rank]
    return float(np.sum(np.log(np.maximum(ev, 1e-300))))


def _logdet_plus(S, tol=1e-10):
    ev = np.linalg.eigvalsh((S + S.T) / 2)
    ev = ev[ev > tol * max(ev.max(), 1e-300)]
    return float(np.sum(np.log(ev))), ev.size


def fit_pglm(y, X, penalties, family: str = "poisson", method: str = "reml", sp=None,
             offset=None, weights=None, exog_names=None, penalty_names=None,
             maxiter: int = 200) -> PenalizedGLMResults:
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
    if isinstance(X, pd.DataFrame):
        exog_names = list(X.columns) if exog_names is None else exog_names
        X = X.to_numpy(dtype=float)
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float).ravel()
    n, p = X.shape
    w = np.ones(n) if weights is None else np.asarray(weights, dtype=float)
    off = np.zeros(n) if offset is None else np.asarray(offset, dtype=float)
    # rows with zero prior weight carry no information and, as in R, do not
    # count as observations in a scale estimate
    pos = w > 0
    n_ok = int(np.count_nonzero(pos))
    fam = _Family(family)
    method = method.lower()
    if method not in ("reml", "ml"):
        raise ValueError("'method' must be 'reml' or 'ml'")
    reml_ind = 1 if method == "reml" else 0
    Slist = [np.asarray(S, dtype=float) for S in penalties]
    for S in Slist:
        if S.shape != (p, p):
            raise ValueError("each penalty must be a (p, p) matrix zero-padded to the full design")
    exog_names = exog_names or [f"x{i}" for i in range(p)]
    penalty_names = penalty_names or [f"S{i + 1}" for i in range(len(Slist))]
    nsp = len(Slist)
    # null-space dimension of the total penalty, and a basis of the null space
    # (unpenalised directions) used by the ML criterion
    if nsp:
        Stot = sum(Slist)
        _, rank_total = _logdet_plus(Stot)
        ev, U = np.linalg.eigh((Stot + Stot.T) / 2)
        Ur = U[:, ev > 1e-10 * max(ev.max(), 1e-300)]
    else:
        rank_total, Ur = 0, np.zeros((p, 0))
    Mp = p - rank_total

    state = {"beta": None}

    def fit_at(rho, log_phi=None):
        S = sum(np.exp(r) * Sk for r, Sk in zip(rho, Slist)) if nsp else np.zeros((p, p))
        beta, W, dev, mu, eta, inner_ok = _pirls(y, X, S, fam, w, off, beta0=state["beta"])
        state["beta"] = beta
        pen = float(beta @ S @ beta)
        XtWX = (X.T * W) @ X
        A = XtWX + S
        with np.errstate(divide="ignore", over="ignore", invalid="ignore", under="ignore"):
            _, logdetA = np.linalg.slogdet(A)
        if method == "ml" and Ur.shape[1]:
            # ML integrates out only the penalised coefficients: the log
            # determinant is that of the Hessian projected onto the range space
            # of the penalty (mgcv's MLpenalty1)
            with np.errstate(divide="ignore", over="ignore", invalid="ignore", under="ignore"):
                logdetA = np.linalg.slogdet(Ur.T @ A @ Ur)[1]
        logdetS = _logdet_plus_fixed_rank(S, rank_total) if nsp else 0.0
        if fam.scale_known:
            phi = 1.0
        elif log_phi is not None:
            phi = float(np.exp(log_phi))
        else:
            phi = float(np.sum(w * (y - mu) ** 2 / fam.variance(mu)) / (n_ok - Mp))
        Dp = dev + pen
        crit = (Dp / (2 * phi) - fam.ls(y, w, phi)) + logdetA / 2 - logdetS / 2 - reml_ind * Mp / 2 * np.log(2 * np.pi * phi)
        return crit, dict(beta=beta, W=W, dev=dev, mu=mu, eta=eta, S=S, A=A, phi=phi, pen=pen,
                          inner_ok=inner_ok)

    if sp is not None:
        rho = np.log(np.atleast_1d(np.asarray(sp, dtype=float)))
        if rho.size != nsp:
            raise ValueError(f"'sp' must have one value per penalty ({nsp}), got {rho.size}")
        if fam.scale_known:
            crit, out = fit_at(rho)
        else:
            phi0 = fit_at(rho)[1]["phi"]
            res = optimize.minimize_scalar(lambda lp: fit_at(rho, lp)[0], bracket=(np.log(phi0) - 1, np.log(phi0) + 1))
            crit, out = fit_at(rho, res.x)
        # With sp given there is no outer search, so convergence is that of
        # the inner penalised IRLS (and, for an estimated scale, of the
        # one-dimensional search for it). It used to be reported as True
        # without looking at either.
        converged = bool(out["inner_ok"] and (fam.scale_known or getattr(res, "success", True)))
        how = "fixed sp"
    elif nsp == 0:
        crit, out = fit_at(np.array([]))
        rho, converged = np.array([]), bool(out["inner_ok"])
        how = "no penalty"
    else:
        rho0 = _start_rho(y, X, Slist, fam, w, off, p)
        # A trial value of the smoothing parameters can make the penalised
        # information singular, which used to abort the whole search with
        # LinAlgError. Treat it as an infinitely bad point instead, so the
        # optimiser steps back out of that region (as the mixmeta fitter does).
        def _guard(f):
            def wrapped(r):
                try:
                    v, _ = f(r)
                except (np.linalg.LinAlgError, FloatingPointError, ValueError):
                    return 1e100
                return v if np.isfinite(v) else 1e100
            return wrapped

        if fam.scale_known:
            obj = _guard(lambda r: fit_at(r))
            x0 = rho0
        else:
            phi0 = fit_at(rho0)[1]["phi"]
            obj = _guard(lambda r: fit_at(r[:-1], r[-1]))
            x0 = np.r_[rho0, np.log(phi0)]
        res = optimize.minimize(obj, x0, method="BFGS", options={"gtol": 1e-6, "maxiter": maxiter, "eps": 1e-5})
        res = optimize.minimize(obj, res.x, method="Nelder-Mead",
                                options={"xatol": 1e-5, "fatol": 1e-9, "maxiter": 2000, "initial_simplex": None})
        # Nelder-Mead often exhausts maxiter polishing a flat optimum, so also
        # accept a central-difference gradient that is negligible relative to the score
        h = 1e-4
        grad = np.array([(obj(res.x + h * e) - obj(res.x - h * e)) / (2 * h) for e in np.eye(res.x.size)])
        by_gradient = bool(np.max(np.abs(grad)) < 1e-6 * (1 + abs(res.fun)))
        converged = bool(np.isfinite(res.fun) and (res.success or by_gradient))
        how = "optimiser" if res.success else ("gradient check" if converged else "failed")
        if fam.scale_known:
            rho = res.x
            try:
                crit, out = fit_at(rho)
            except np.linalg.LinAlgError as e:
                raise np.linalg.LinAlgError(
                    "the penalised fit is singular at the selected smoothing parameters "
                    f"({np.array2string(np.exp(rho), precision=3)}). The design is probably too "
                    "rich for the data; reduce 'df', or pass 'sp' explicitly.") from e
        else:
            rho = res.x[:-1]
            crit, out = fit_at(rho, res.x[-1])
        converged = converged and bool(out["inner_ok"])
        if not out["inner_ok"]:
            how = "failed"

    A, W, beta, phi = out["A"], out["W"], out["beta"], out["phi"]
    Ainv = np.linalg.inv(A)
    F = Ainv @ ((X.T * W) @ X)
    edf = np.diag(F)
    if not fam.scale_known:
        # mgcv reports (and scales Vp by) the Fletcher (2012) corrected Pearson
        # estimate rather than the REML scale parameter
        mu = out["mu"]
        pearson = float(np.sum(w * (y - mu) ** 2 / fam.variance(mu)))
        scale_est = pearson / (n_ok - float(np.sum(edf)))
        dvar = np.ones_like(mu) if fam.link == "log" else (np.zeros_like(mu) if fam.link == "identity" else 1 - 2 * mu)
        s_bar = max(-0.9, float(np.mean((dvar * (y - mu) / fam.variance(mu))[pos])))
        if np.isfinite(s_bar):
            scale_est = scale_est / (1 + s_bar)
        reml_scale, phi = phi, scale_est
    else:
        reml_scale = phi
    vcov = Ainv * phi
    # A fit that returned NaN is not a converged fit. The smoothing-parameter
    # search can run sp off to ~1e19 and come back with nothing finite; saying
    # converged=True there is a silent wrong answer, and the failure would
    # otherwise surface much later as "coef/vcov not consistent with basis
    # matrix" from crosspred, which points at the wrong thing.
    if not (np.all(np.isfinite(beta)) and np.all(np.isfinite(vcov)) and np.isfinite(crit)):
        converged = False
        warnings.warn(
            "penalised fit did not produce finite estimates (smoothing parameters "
            f"reached {np.array2string(np.exp(rho), precision=3)}); coefficients, "
            "covariance or the criterion are NaN and 'converged' is False. Supply "
            "'sp' explicitly, or rescale the design.",
            ConvergenceWarning, stacklevel=2)
    elif not out["inner_ok"]:
        # as mgcv warns when its inner P-IRLS fails to converge
        warnings.warn(
            "penalised IRLS did not converge at smoothing parameters "
            f"{np.array2string(np.exp(rho), precision=3)}; 'converged' is False and the "
            "coefficients are those of the last iteration.", ConvergenceWarning, stacklevel=2)
    elif not converged:
        # as mgcv warns when its outer iteration fails: the estimates are
        # finite but the smoothing parameters may not maximise the criterion
        warnings.warn(
            "the smoothing-parameter search did not converge (smoothing parameters "
            f"{np.array2string(np.exp(rho), precision=3)}); 'converged' is False. Check the "
            "criterion near this point or supply 'sp' explicitly.", ConvergenceWarning, stacklevel=2)
    return PenalizedGLMResults(
        params=pd.Series(beta, index=exog_names), vcov=vcov, sp=np.exp(rho), scale=phi, reml_scale=reml_scale,
        edf=edf, deviance=out["dev"], reml=float(crit), method=method, family=fam.name, link=fam.link,
        converged=converged, convergence=how if converged else "failed", fitted_values=out["mu"], linear_predictor=out["eta"], nobs=n_ok,
        penalty_names=list(penalty_names), exog_names=list(exog_names), endog=y, exog=X)


# ----------------------------------------------------------------------------
def fit_pgam(formula: str, data, penalties: dict, family: str = "quasipoisson",
             method: str = "reml", sp=None, **kwargs) -> PenalizedGLMResults:
    """Penalised GLM from a formula, the Python counterpart of
    ``mgcv::gam(formula, family, paraPen=list(cb=cbPen(cb)), method="REML")``.

    ``penalties`` maps a design-column prefix (the ``name`` given to
    ``CrossBasis.to_dataframe``) to the output of :func:`dlnmpy.cbpen` or to a
    list of penalty matrices for those columns. Rows with missing values are
    dropped, as R does.

    Parameters
    ----------
    formula : str
    data : DataFrame
    penalties : dict
        Name of a basis in the design to its penalties, ``{"cb": cbpen(cb)}``.
    family : str
        As in :func:`dlnmpy.fit_glm`.
    method : {"reml", "ml"}
        Criterion for the smoothing parameters.
    sp : array_like, optional
        Fixed smoothing parameters.
    **kwargs
        ``offset``, ``weights`` or ``maxiter``, for :func:`fit_pglm`.

    Returns
    -------
    PenalizedGLMResults
        Works with :func:`dlnmpy.crosspred` like any other model. Check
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
    need_statsmodels()
    import statsmodels.formula.api as smf
    import statsmodels.api as sm

    fam = _Family(family)
    smfam = {"log": sm.families.Poisson(), "identity": sm.families.Gaussian(), "logit": sm.families.Binomial()}[fam.link]
    model = smf.glm(formula, data=data, family=smfam, missing="drop")
    X = pd.DataFrame(model.exog, columns=model.exog_names)
    y = model.endog
    # an offset or weights given for every row of ``data`` must follow the
    # rows that the NaN drop removed
    dropped = np.asarray(getattr(model.data, "missing_row_idx", []), dtype=int)
    if dropped.size:
        keep = np.setdiff1d(np.arange(len(data)), dropped)
        for key in ("offset", "weights"):
            v = kwargs.get(key)
            if v is not None and np.size(v) == len(data):
                kwargs[key] = np.asarray(v, dtype=float)[keep]
    p = X.shape[1]
    Slist, names = [], []
    for prefix, pen in penalties.items():
        cols = _columns_of(list(X.columns), prefix)
        mats = [v for k, v in pen.items() if isinstance(v, np.ndarray) and k not in ("rank", "sp")] if isinstance(pen, dict) else list(pen)
        labels = [k for k, v in pen.items() if isinstance(v, np.ndarray) and k not in ("rank", "sp")] if isinstance(pen, dict) else [f"{prefix}{i + 1}" for i in range(len(mats))]
        for lab, M in zip(labels, mats):
            M = np.asarray(M, dtype=float)
            if M.shape != (len(cols), len(cols)):
                raise ValueError(f"penalty '{lab}' is {M.shape} but '{prefix}' has {len(cols)} columns")
            full = np.zeros((p, p))
            full[np.ix_(cols, cols)] = M
            Slist.append(full)
            names.append(f"{prefix}:{lab}")
    return fit_pglm(y, X, Slist, family=family, method=method, sp=sp, penalty_names=names, **kwargs)
