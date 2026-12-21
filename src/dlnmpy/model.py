"""Glue between fitted regression models and the prediction functions.

The prediction functions only need three things from a fitted model: the
coefficients of the basis columns, their covariance matrix and the link
function. This module extracts them from statsmodels results objects (GLM,
GEE, OLS, discrete models, mixed models) and from plain ``dict``/tuple
inputs so that any modelling library can be used.
"""

from __future__ import annotations

import re

import warnings

import numpy as np

from ._messages import GLM_FIT_OPTIONS, bases_in, check_keywords, need_statsmodels, unknown_family

__all__ = ["extract_coef_vcov", "get_link", "fit_glm", "fit_clogit", "design_matrix"]


def _params_index(model):
    params = getattr(model, "params", None)
    if params is None:
        raise TypeError("'model' must expose .params (a statsmodels results object), "
                        "or pass 'coef' and 'vcov' directly")
    names = list(getattr(params, "index", []))
    if not names:
        raise ValueError("model parameters are not named; build the design matrix with "
                         "named columns (see CrossBasis.to_dataframe) or pass coef/vcov")
    return np.asarray(params, dtype=float), names


def _cov(model) -> np.ndarray:
    if hasattr(model, "cov_params"):
        cov = model.cov_params()
    elif hasattr(model, "vcov"):
        cov = model.vcov
    else:
        raise TypeError("cannot extract a covariance matrix from 'model'")
    return np.asarray(cov, dtype=float)


def _match(names: list[str], name: str, kind: str, ncol: int) -> list[int]:
    """Indices (in model order, then sorted by basis column) of the
    coefficients belonging to the basis called ``name``."""
    esc = re.escape(name)
    if ncol == 1:
        exact = [i for i, n in enumerate(names) if n == name]
        if exact:
            return exact
    # the separator between the basis name and the column label is optional
    # (R pastes them directly: "cbv1.l1"; to_dataframe uses "cb_v1_l1"), but
    # it must be a separator: without this anchor the name "cb" also matches
    # the columns of a second basis called "cb2".
    if kind == "cb":
        pat = re.compile(rf"^{esc}[._]?v(\d+)[._]l(\d+)$")
    else:
        pat = re.compile(rf"^{esc}[._]?b(\d+)$")
    found = []
    for i, n in enumerate(names):
        m = pat.match(n)
        if m:
            key = tuple(int(g) for g in m.groups())
            found.append((key, i))
    found.sort()
    return [i for _, i in found]


def extract_coef_vcov(model, name: str, kind: str, ncol: int):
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
    params, names = _params_index(model)
    idx = _match(names, name, kind, ncol)
    if len(idx) != ncol:
        found = bases_in(names)
        lost = _match(list(getattr(model, "aliased", None) or []), name, kind, ncol)
        fits = [k for k, n in found.items() if n == ncol and k != name]
        if lost and len(idx) + len(lost) == ncol:
            hint = (f"The other {len(lost)} were dropped from the model because they are collinear with "
                    "the rest of the design. Use a simpler basis (fewer df or knots, especially for "
                    "short lags) or remove the term that duplicates it")
        elif fits:
            hint = "The model has a basis of that size: pass " + " or ".join(f"name={k!r}" for k in fits)
        elif found:
            hint = ("The bases in the model are "
                    + ", ".join(f"{k!r} ({n} columns)" for k, n in found.items())
                    + "; pass the basis object that went into this model, and its name")
        else:
            hint = ("Name the design columns with to_dataframe(name=...) and pass the same name, "
                    "or supply coef/vcov directly")
        raise ValueError(f"found {len(idx)} coefficients matching basis '{name}' but the basis has "
                         f"{ncol} columns. {hint}")
    cov = _cov(model)
    return params[idx], cov[np.ix_(idx, idx)]


def get_link(model, model_link: str | None = None) -> str | None:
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
    if model_link is not None:
        return model_link
    if model is None:
        return None
    if isinstance(getattr(model, "link", None), str):  # e.g. PenalizedGLMResults
        return model.link
    m = getattr(model, "model", model)
    fam = getattr(m, "family", None)
    link = getattr(fam, "link", None)
    if link is not None:
        cname = type(link).__name__.lower()
        # compound names first: "log" is a substring of "cloglog" and
        # "loglog", so testing it earlier reports those as a log link and
        # makes crosspred exponentiate them into relative risks
        # statsmodels' LogC is log(1 - p), not a log link: exponentiating it
        # would report a ratio of (1 - p) as a relative risk
        if cname == "logc":
            return "logc"
        for cand in ("cloglog", "loglog", "logit", "log", "identity", "probit", "inverse"):
            if cand in cname:
                return cand
        return cname
    cname = type(m).__name__.lower()
    if cname in ("logit", "conditionallogit", "conditionalmnlogit"):
        return "logit"
    if cname in ("poisson", "negativebinomial", "phreg", "conditionalpoisson"):
        return "log"
    if cname in ("ols", "wls", "gls", "mixedlm"):
        return "identity"
    return None


def design_matrix(data, *terms, intercept: bool = True):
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
    import pandas as pd
    if not data.index.is_unique:
        warnings.warn("'data' has a repeated index: the design copies it, so data.join(design) would "
                      "pair every row sharing a label and multiply the data. Use "
                      "data.reset_index(drop=True) first.", UserWarning, stacklevel=2)
    parts = []
    if intercept:
        parts.append(pd.DataFrame({"Intercept": np.ones(len(data))}, index=data.index))
    for t in terms:
        if isinstance(t, tuple):
            name, obj = t
            df = obj.to_dataframe(name)
        elif hasattr(t, "to_dataframe"):
            df = t.to_dataframe()
        else:
            df = pd.DataFrame(t)
        df.index = data.index
        parts.append(df)
    return pd.concat(parts, axis=1)


# glm.fit's aliasing tolerance, min(1e-7, epsilon / 1000) at the default epsilon = 1e-8
GLM_ALIAS_TOL = 1e-11


def aliased_columns(X, tol: float = 1e-7) -> list[int]:
    """Indices of linearly dependent columns of ``X``, detected the way R's
    QR does (LINPACK ``dqrdc2``): a column is aliased when its norm after
    orthogonalisation against the previous kept columns falls below ``tol``
    times its original norm. ``lm.fit`` uses ``tol = 1e-7``. ``glm.fit`` uses
    ``min(1e-7, epsilon / 1000)``, which is 1e-11 at its default
    ``epsilon = 1e-8``, and :func:`fit_glm` follows ``glm.fit``."""
    X = np.asarray(X, dtype=float)
    n, p = X.shape
    Q = np.zeros((n, 0))
    aliased = []
    for j in range(p):
        v = X[:, j]
        nrm0 = np.linalg.norm(v)
        if nrm0 == 0:
            aliased.append(j)
            continue
        with np.errstate(divide="ignore", over="ignore", invalid="ignore", under="ignore"):
            r = v - Q @ (Q.T @ v)
            r = r - Q @ (Q.T @ r)  # re-orthogonalise for stability
        nrm = np.linalg.norm(r)
        if nrm < tol * nrm0:
            aliased.append(j)
        else:
            Q = np.column_stack((Q, r / nrm))
    return aliased


def fit_glm(formula: str, data, family: str = "quasipoisson", drop_aliased: bool = True,
            offset=None, exposure=None, freq_weights=None, var_weights=None,
            **kwargs):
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
    with ``glm.fit``'s tolerance (see :func:`aliased_columns`). This also holds with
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
    if str(kwargs.get("method", "IRLS")).upper() == "IRLS":
        check_keywords(kwargs, GLM_FIT_OPTIONS,
                       ["var_weights", "freq_weights", "offset", "exposure", "drop_aliased", "family",
                        *sorted(GLM_FIT_OPTIONS)], "fit_glm()")
    need_statsmodels()
    import statsmodels.api as sm
    import statsmodels.formula.api as smf

    fam = family.lower()
    scale = None
    if fam == "quasipoisson":
        family_obj, scale = sm.families.Poisson(), "X2"
    elif fam == "poisson":
        family_obj = sm.families.Poisson()
    elif fam in ("gaussian", "normal"):
        family_obj = sm.families.Gaussian()
    elif fam in ("binomial", "logistic"):
        family_obj = sm.families.Binomial()
    elif fam == "quasibinomial":
        family_obj, scale = sm.families.Binomial(), "X2"
    else:
        raise unknown_family(family)
    model = smf.glm(formula, data=data, family=family_obj, missing="drop",
                    offset=offset, exposure=exposure,
                    freq_weights=freq_weights, var_weights=var_weights)
    # prior weights, as R's glm(weights=): rows with zero weight do not count
    # towards the residual degrees of freedom (glm.fit's n.ok)
    prior_w = np.ones(model.exog.shape[0])
    for w in (getattr(model, "freq_weights", None), getattr(model, "var_weights", None)):
        if w is not None:
            prior_w = prior_w * np.asarray(w, dtype=float)
    if drop_aliased:
        # glm.fit tests aliasing on the weighted design with tol = epsilon/1000
        bad = aliased_columns(model.exog * np.sqrt(prior_w)[:, None], tol=GLM_ALIAS_TOL)
        if bad:
            import pandas as pd
            keep = [i for i in range(model.exog.shape[1]) if i not in bad]
            exog = pd.DataFrame(model.exog[:, keep], columns=[model.exog_names[i] for i in keep])
            endog = pd.Series(model.endog, name=model.endog_names)
            dropped = [model.exog_names[i] for i in bad]
            # these have already been subset by missing="drop" above.
            # statsmodels stores ``exposure`` already logged, so it must be
            # carried over as an offset: passing it back as ``exposure`` would
            # log it a second time and shift every coefficient.
            off = getattr(model, "offset", None)
            expo = getattr(model, "exposure", None)
            if expo is not None:
                off = np.asarray(expo, dtype=float) if off is None else np.asarray(off, dtype=float) + expo
            model = sm.GLM(endog, exog, family=family_obj, offset=off,
                           freq_weights=getattr(model, "freq_weights", None),
                           var_weights=getattr(model, "var_weights", None))
            model.aliased = dropped  # names of the columns R would report as NA
    # R's glm.fit solves the IRLS weighted least squares by QR; statsmodels
    # defaults to a pseudo-inverse, which differs when the design is close to
    # singular. Use QR unless the caller says otherwise.
    kwargs.setdefault("wls_method", "qr")
    kwargs.setdefault("tol", 1e-10)
    res = model.fit(scale=scale, **kwargs) if scale else model.fit(**kwargs)
    if scale == "X2":
        # R divides the Pearson chi-square by n - p with p the number of
        # non-aliased coefficients; statsmodels uses a numerical rank, which
        # can be smaller for ill-conditioned designs. Re-fit with the R
        # dispersion so that standard errors agree.
        p = res.params.size
        n_ok = int(np.count_nonzero(prior_w))
        disp = float(res.pearson_chi2 / (n_ok - p))
        if not np.isclose(disp, res.scale):
            res = model.fit(scale=disp, start_params=res.params, **kwargs)
        getattr(res, "_results", res).df_resid = n_ok - p   # R's df.residual
    res.aliased = getattr(model, "aliased", [])
    return res


def fit_clogit(y, X, groups, **kwargs):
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
    need_statsmodels()
    from statsmodels.discrete.conditional_models import ConditionalLogit
    from statsmodels.tools.sm_exceptions import ConvergenceWarning

    kwargs.setdefault("method", "newton")
    kwargs.setdefault("tol", 1e-12)
    kwargs.setdefault("maxiter", 500)
    kwargs.setdefault("disp", 0)
    y_arr = np.asarray(y, dtype=float)
    g_arr = np.asarray(groups)
    X_arr = np.asarray(X, dtype=float)
    if X_arr.ndim == 1:
        X_arr = X_arr[:, None]
    if not (len(y_arr) == len(X_arr) == len(g_arr)):
        raise ValueError("'y', 'X' and 'groups' must have the same length")
    g_missing = np.array([g is None or (isinstance(g, float) and np.isnan(g)) for g in g_arr])
    ok = np.isfinite(y_arr) & np.isfinite(X_arr).all(axis=1) & ~g_missing
    n_dropped = int((~ok).sum())
    if n_dropped:
        y_arr, g_arr = y_arr[ok], g_arr[ok]
        X = X.iloc[ok] if hasattr(X, "iloc") else X_arr[ok]
    model = ConditionalLogit(y_arr, X, groups=g_arr)
    with warnings.catch_warnings():
        # a diverging Newton step overflows exp(X @ beta) and floods the log
        warnings.simplefilter("ignore", RuntimeWarning)
        res = model.fit(**kwargs)
    names = getattr(res.params, "index", None)    # keep the column names
    b = np.asarray(res.params, dtype=float)
    if not np.all(np.isfinite(b)):
        # statsmodels' Newton takes the full step with no step-halving, so a
        # design with large columns (a cross-basis of cumulative exposure, say)
        # can overflow on the first step and never recover -- silently, as NaN
        # coefficients rather than an error. R's coxph safeguards its Newton
        # with step-halving; do the same and start again from zero.
        b, converged = _newton_clogit(model, b.size)
        inner = getattr(res, "_results", res)
        inner.params = b
        # keep the names, so that crosspred(cb, res, name=...) finds the
        # cross-basis columns on this path as on the ordinary one
        import pandas as pd
        res.params = pd.Series(b, index=names) if names is not None else b
    else:
        converged = bool(getattr(res, "mle_retvals", {}).get("converged", True))
    if not converged:
        warnings.warn("conditional logistic regression did not converge: the likelihood stopped "
                      "improving away from a stationary point, so a coefficient may be infinite "
                      "(as with separated data); check res.converged", ConvergenceWarning, stacklevel=2)
    cov = _clogit_cov(model.score, b)
    inner = getattr(res, "_results", res)  # results may be wrapped
    inner.normalized_cov_params = cov
    inner.cov_params_default = cov
    res.n_dropped = n_dropped
    res.converged = converged
    return res


def _newton_clogit(model, p: int, maxiter: int = 200, tol: float = 1e-11):
    """Newton-Raphson with step-halving, as ``survival::coxph`` does it.

    Used when statsmodels' unsafeguarded Newton diverges. Halving the step
    whenever the log-likelihood fails to improve (or is not finite) keeps the
    iteration inside the region where ``exp(X @ beta)`` is representable.
    Returns the coefficients and whether the iteration converged; it has not
    when the step-halving finds no improvement before the steps become small,
    which happens when a coefficient is heading to infinity.
    """
    converged = False
    b = np.zeros(p)
    ll = float(model.loglike(b))
    for _ in range(maxiter):
        g = np.asarray(model.score(b), dtype=float)
        H = _score_jacobian(model.score, b, scale=np.ones(p))
        try:
            step = np.linalg.solve(-H, g)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(-H, g, rcond=None)[0]
        t, improved = 1.0, False
        for _ in range(60):                     # step-halving
            cand = b + t * step
            cand_ll = float(model.loglike(cand))
            if np.isfinite(cand_ll) and cand_ll >= ll - 1e-12:
                improved = True
                break
            t /= 2
        if not improved:
            break
        delta = np.max(np.abs(cand - b) / np.maximum(np.abs(b), 1e-8))
        b, ll = cand, cand_ll
        if delta < tol:
            converged = True
            break
    if not np.all(np.isfinite(b)):
        raise RuntimeError("conditional logistic regression did not converge; "
                           "check the scale of the design columns")
    return b, converged


def _clogit_cov(score, b) -> np.ndarray:
    """Covariance from the observed information, by finite differences of the
    analytic score.

    The step has to follow the scale of each coefficient, not a fixed absolute
    size: a design whose columns are large (a cumulative-exposure cross-basis)
    has coefficients of order 1e-5, and differencing those with a 1e-4 step
    measures the wrong curvature -- standard errors came out ~1e-3 relative
    away from R's. The standard error itself is the natural scale, so take a
    crude pass to get one and difference again around it. The step constant was
    calibrated against R on both regimes: a nested case-control fit whose
    standard errors reach 6, and a cumulative-exposure fit whose coefficients
    are of order 1e-5.
    """
    b = np.asarray(b, dtype=float)
    H = _score_jacobian(score, b, scale=np.maximum(np.abs(b), 1.0))
    try:
        se = np.sqrt(np.abs(np.diag(np.linalg.inv(-H))))
    except np.linalg.LinAlgError:
        return np.linalg.pinv(-H)
    if not np.all(np.isfinite(se)) or np.any(se <= 0):
        return np.linalg.inv(-H)
    H = _score_jacobian(score, b, scale=se, h0=1e-3)
    return np.linalg.inv(-H)


def _score_jacobian(score, b, scale=None, h0: float = 1e-4) -> np.ndarray:
    """Richardson-extrapolated central differences of ``score`` at ``b``.
    ``scale`` sets the differencing step per coordinate (``h = h0 * scale``)."""
    p = b.size
    if scale is None:
        scale = np.maximum(np.abs(b), 1.0)
    scale = np.asarray(scale, dtype=float)
    H = np.zeros((p, p))
    for j in range(p):
        h = h0 * scale[j]
        e = np.zeros(p)
        e[j] = h
        d1 = (score(b + e) - score(b - e)) / (2 * h)
        e[j] = h / 2
        d2 = (score(b + e) - score(b - e)) / h
        H[:, j] = (4 * d2 - d1) / 3
    return (H + H.T) / 2
