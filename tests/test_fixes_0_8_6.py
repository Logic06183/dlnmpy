"""Regression tests for points raised by the review of the dlnmpy paper
(Journal of Reproducible Statistics, submission 466, December 2026)."""

import warnings

import numpy as np
import pandas as pd
import pytest

import dlnmpy as dl
import dlnmpy.penalized as pen

pytest.importorskip("statsmodels")


def _data(seed=0, n=600):
    rng = np.random.default_rng(seed)
    x = 15 + 8 * np.sin(np.arange(n) / 58) + rng.normal(0, 2, n)
    cb = dl.crossbasis(x, lag=5, argvar={"fun": "ps", "df": 6}, arglag={"fun": "ps", "df": 5})
    eta = 2 + 0.002 * (x - 15) ** 2
    d = pd.DataFrame({"y": rng.poisson(np.exp(eta)).astype(float)})
    return d.join(cb.to_dataframe("cb")), cb


def _formula(d):
    return "y ~ " + " + ".join(c for c in d.columns if c.startswith("cb"))


@pytest.mark.parametrize("family", ["poisson", "quasipoisson"])
def test_sp_path_reports_converged_when_the_inner_fit_converges(family):
    d, cb = _data()
    res = dl.fit_pgam(_formula(d), d, penalties={"cb": dl.cbpen(cb)}, family=family, sp=[1.0, 1.0])
    assert res.converged is True


@pytest.mark.parametrize("family", ["poisson", "quasipoisson"])
def test_sp_path_reports_an_inner_fit_that_ran_out_of_iterations(family, monkeypatch):
    # fit_pglm(sp=) used to set converged=True without looking at the
    # penalised IRLS, which stops silently after maxit iterations
    d, cb = _data()
    real = pen._pirls

    def one_iteration(*a, **k):
        k["maxit"] = 1
        return real(*a, **k)

    monkeypatch.setattr(pen, "_pirls", one_iteration)
    with pytest.warns(pen.ConvergenceWarning, match="penalised IRLS did not converge"):
        res = dl.fit_pgam(_formula(d), d, penalties={"cb": dl.cbpen(cb)}, family=family, sp=[1.0, 1.0])
    assert res.converged is False


def test_search_path_also_checks_the_inner_fit_at_the_selected_sp(monkeypatch):
    d, cb = _data(1)
    real, state = pen._pirls, {"last": False}

    def fails_at_the_end(*a, **k):
        out = real(*a, **k)
        return (*out[:5], out[5] and not state["last"])

    monkeypatch.setattr(pen, "_pirls", fails_at_the_end)
    real_min = pen.optimize.minimize

    def then_fail(fun, x0, method=None, **kw):
        r = real_min(fun, x0, method=method, **kw)
        if method == "Nelder-Mead":
            state["last"] = True        # every fit after the search reports failure
        return r

    monkeypatch.setattr(pen.optimize, "minimize", then_fail)
    with pytest.warns(pen.ConvergenceWarning):
        res = dl.fit_pgam(_formula(d), d, penalties={"cb": dl.cbpen(cb)}, family="poisson")
    assert res.converged is False


def test_pirls_flags_a_finite_converged_fit():
    rng = np.random.default_rng(3)
    X = np.column_stack([np.ones(200), rng.normal(size=200)])
    y = rng.poisson(np.exp(1 + 0.3 * X[:, 1])).astype(float)
    fam = pen._Family("poisson")
    *_, ok = pen._pirls(y, X, np.zeros((2, 2)), fam, np.ones(200), np.zeros(200))
    assert ok is True
    *_, ok = pen._pirls(y, X, np.zeros((2, 2)), fam, np.ones(200), np.zeros(200), maxit=1)
    assert ok is False


def test_d36_a_nonfinite_fit_never_reports_convergence(monkeypatch):
    # behavioural replacement for the weak D36 test, which partly asserted
    # source text: force the inner fit to come back with NaN coefficients
    d, cb = _data(2)
    real = pen._pirls

    def nan_fit(*a, **k):
        beta, W, dev, mu, eta, ok = real(*a, **k)
        return np.full_like(beta, np.nan), W, np.nan, mu, eta, ok

    monkeypatch.setattr(pen, "_pirls", nan_fit)
    with pytest.warns(pen.ConvergenceWarning, match="did not produce finite estimates"):
        res = dl.fit_pgam(_formula(d), d, penalties={"cb": dl.cbpen(cb)}, family="poisson", sp=[1.0, 1.0])
    assert res.converged is False and res.convergence == "failed"


def test_convergence_records_how_it_was_decided():
    d, cb = _data()
    fixed = dl.fit_pgam(_formula(d), d, penalties={"cb": dl.cbpen(cb)}, family="poisson", sp=[1.0, 1.0])
    assert fixed.convergence == "fixed sp" and "fixed sp" in fixed.summary()
    # this design sends one smoothing parameter towards infinity, where the
    # criterion is flat: scipy >= 1.9 accepts it on the gradient check and
    # scipy 1.8 does not, so only the bookkeeping is asserted here
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", pen.ConvergenceWarning)
        sel = dl.fit_pgam(_formula(d), d, penalties={"cb": dl.cbpen(cb)}, family="poisson")
    assert sel.convergence in ("optimiser", "gradient check", "failed")
    assert sel.converged == (sel.convergence != "failed")


def test_mmt_accepts_a_list_with_from_and_to_given():
    rng = np.random.default_rng(0)
    x = list(15 + 8 * np.sin(np.arange(400) / 58) + rng.normal(0, 2, 400))
    cb = dl.crossbasis(np.asarray(x), lag=2, argvar={"fun": "poly", "degree": 2}, arglag={"fun": "integer"})
    coef = np.array([-0.06, 0.002] * 3)
    r = dl.mmt(cb, coef=coef, vcov=np.eye(6) * 1e-8, x=x, from_=5.0, to=25.0, nsim=50, seed=1)
    assert 5.0 <= r.mmt <= 25.0 and r.percentile is not None


def test_crossbasis_warns_on_a_dated_location_table():
    dates = pd.date_range("2020-01-01", periods=50, freq="D")
    table = pd.DataFrame(np.random.default_rng(0).normal(20, 3, (50, 4)), index=dates)
    with pytest.warns(UserWarning, match="date index"):
        dl.crossbasis(table, lag=3, argvar={"fun": "lin"}, arglag={"fun": "integer"})
