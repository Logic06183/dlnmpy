"""Mistakes a newcomer (or an LLM) makes give a message that says what to do."""

import builtins
import warnings

import numpy as np
import pytest

import dlnmpy as dl

pytest.importorskip("statsmodels")


@pytest.fixture(scope="module")
def chicago():
    return dl.datasets.chicago_nmmaps().iloc[:1500]


def _fit(chicago, **kw):
    args = dict(outcome="death", exposure="temp", lag=3, time="time", df_per_year=4)
    args.update(kw)
    return dl.dlnm(chicago, **args)


@pytest.fixture(scope="module")
def fit(chicago):
    return _fit(chicago)


# 1. mistyped columns ----------------------------------------------------------
@pytest.mark.parametrize("arg, value, close", [
    ("outcome", "deaths", "death"), ("exposure", "tmp", "temp"), ("time", "times", "time"),
    ("dow", "dows", "dow"), ("offset", "deth", "death"), ("group", "yaer", "year"),
])
def test_mistyped_column_names_the_argument_and_a_close_match(chicago, arg, value, close):
    with pytest.raises(KeyError) as e:
        _fit(chicago, **{arg: value})
    msg = str(e.value)
    assert arg in msg and repr(value) in msg and close in msg
    assert "\\n" not in msg and not msg.startswith('"')      # readable, not a quoted repr


def test_mistyped_control_column(chicago):
    with pytest.raises(KeyError, match="controls.*'rhumm'.*rhum"):
        _fit(chicago, controls=["rhumm"])


def test_formula_terms_in_controls_still_work(chicago):
    f = _fit(chicago, controls=["C(month)", "np.log(rhum)", "I(dptp ** 2)"])
    assert "C(month)" in f.formula and "np.log(rhum)" in f.formula


def test_data_that_is_not_a_dataframe():
    with pytest.raises(TypeError, match="DataFrame"):
        dl.dlnm({"death": [1, 2]}, "death", "temp", lag=1)


# 2. controls as a string ------------------------------------------------------
def test_controls_as_a_string_is_one_term(chicago):
    a, b = _fit(chicago, controls="rhum"), _fit(chicago, controls=["rhum"])
    assert a.formula == b.formula
    np.testing.assert_array_equal(a.coef, b.coef)


# 3. unknown keywords ----------------------------------------------------------
def test_penalized_spelling_is_not_swallowed(chicago):
    with pytest.raises(TypeError, match="penalized.*penalised"):
        _fit(chicago, penalized=True)


@pytest.mark.parametrize("kw, hint", [({"df_year": 7}, "df_per_year"), ({"control": ["rhum"]}, "controls")])
def test_unknown_keyword_suggests_the_argument(chicago, kw, hint):
    with pytest.raises(TypeError, match=hint):
        _fit(chicago, **kw)


def test_unknown_keyword_to_fit_glm(chicago):
    with pytest.raises(TypeError, match="weights"):
        dl.fit_glm("death ~ temp", chicago, weights=np.ones(len(chicago)))


def test_real_fit_options_still_pass(chicago):
    assert _fit(chicago, maxiter=50, tol=1e-9).model.converged
    dl.fit_glm("death ~ temp", chicago, family="poisson", cov_type="HC0")


# 4. percentiles given as fractions --------------------------------------------
def test_fractions_where_percentiles_are_expected_warn(fit, chicago):
    with pytest.warns(UserWarning, match="0 to 100"):
        rr = fit.rr_at([0.01, 0.99])
    assert list(rr.percentile) == [0.01, 0.99]            # the result is unchanged
    with pytest.warns(UserWarning, match="0 to 100"):
        fit.predict(percentiles=[0.01, 0.99])
    with pytest.warns(UserWarning, match="0 to 100"):
        dl.percentile_knots(chicago.temp, [0.1, 0.75, 0.9])
    with pytest.warns(UserWarning, match="0 to 100"):
        dl.mmt(fit.cb, fit.model, x=chicago.temp, percentiles=(0.01, 0.99), nsim=5)


def test_real_percentiles_do_not_warn(fit, chicago):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        fit.rr_at([1, 99])
        fit.rr_at([0.5, 99.5])
        fit.rr_at([1])
        dl.percentile_knots(chicago.temp, [10, 75, 90])


# 5. optional packages missing -------------------------------------------------
def _hide(monkeypatch, package):
    real = builtins.__import__

    def fake(name, *a, **k):
        if name == package or name.startswith(package + "."):
            raise ModuleNotFoundError(f"No module named {package!r}", name=package)
        return real(name, *a, **k)
    monkeypatch.setattr(builtins, "__import__", fake)


def test_missing_statsmodels_gives_the_install_line(monkeypatch, chicago):
    _hide(monkeypatch, "statsmodels")
    for call in (lambda: _fit(chicago),
                 lambda: dl.fit_glm("death ~ temp", chicago),
                 lambda: dl.fit_clogit([0, 1], [[1.0], [2.0]], [1, 1]),
                 lambda: dl.fit_pgam("death ~ temp", chicago, {})):
        with pytest.raises(ImportError, match=r'pip install "dlnmpy\[models\]"'):
            call()


def test_missing_matplotlib_gives_the_install_line(monkeypatch, fit):
    pred = fit.predict()
    _hide(monkeypatch, "matplotlib")
    for call in (lambda: pred.plot("overall"), lambda: fit.figure(), lambda: dl.plot.set_theme("journal")):
        with pytest.raises(ImportError, match=r'pip install "dlnmpy\[plot\]"'):
            call()


# 6. a basis given as a string -------------------------------------------------
@pytest.mark.parametrize("arg", ["argvar", "arglag"])
def test_basis_as_a_string_shows_the_dict(chicago, arg):
    with pytest.raises(TypeError, match=arg + r""".*\{"fun": "ns"\}"""):
        dl.crossbasis(chicago.temp, lag=3, **{arg: "ns"})
    with pytest.raises(TypeError, match=arg + r""".*\{"fun": "ns"\}"""):
        _fit(chicago, **{arg: "ns"})


# 7. mistyped family or basis argument -----------------------------------------
def test_mistyped_family_lists_the_choices(chicago):
    for call in (lambda: _fit(chicago, family="quasi-poisson"),
                 lambda: dl.fit_pgam("death ~ temp", chicago, {}, family="quasi-poisson")):
        with pytest.raises(ValueError, match="quasi-poisson.*quasipoisson.*binomial"):
            call()


@pytest.mark.parametrize("spec", [
    {"fun": "ns", "knot": [0, 10]}, {"fun": "bs", "deg": 2}, {"fun": "lin", "df": 3},
    {"fun": "strata", "break": [0]}, {"fun": "thr", "tresh": 20}, {"fun": "ps", "knot": 3},
])
def test_mistyped_basis_argument_lists_the_choices(chicago, spec):
    bad = [k for k in spec if k != "fun"][0]
    with pytest.raises(TypeError) as e:
        dl.crossbasis(chicago.temp, lag=3, argvar=spec)
    msg = str(e.value)
    assert repr(bad) in msg and repr(spec["fun"]) in msg and "intercept" in msg


# 8. wrong name= ---------------------------------------------------------------
def test_wrong_name_lists_the_bases_in_the_model(chicago):
    cb = dl.crossbasis(chicago.temp, lag=3, argvar={"fun": "lin"}, arglag={"fun": "ns", "df": 3})
    X = dl.design_matrix(chicago, ("cb_temp", cb), intercept=False)
    model = dl.fit_glm("death ~ " + " + ".join(X.columns), chicago.join(X))
    for call in (lambda: dl.crosspred(cb, model, cen=21), lambda: dl.crossreduce(cb, model, cen=21)):
        with pytest.raises(ValueError, match="name='cb_temp'"):
            call()


# and two defaults that used to fail one step later --------------------------------
@pytest.mark.parametrize("lag", [0, 1, 2, 3, 4, (1, 3)])
def test_default_lag_basis_works_for_short_lags(chicago, lag):
    f = _fit(chicago, lag=lag)
    assert f.model.aliased == []
    assert f.coef.size == f.cb.ncol and np.isfinite(f.rr_at([1, 99]).rr).all()


def test_collinear_basis_says_so(chicago):
    f = _fit(chicago, lag=2, arglag={"fun": "ns", "df": 5})
    with pytest.raises(ValueError, match="collinear.*fewer df"):
        f.rr_at([99])


def test_column_names_that_are_not_python_names(chicago):
    odd = chicago.rename(columns={"death": "deaths (all)", "temp": "mean temp", "dow": "day.of.week",
                                  "time": "day no", "rhum": "rel hum"})
    a = dl.dlnm(odd, "deaths (all)", "mean temp", lag=3, time="day no", dow="day.of.week",
                controls=["rel hum"], df_per_year=4)
    b = _fit(chicago, dow="dow", controls=["rhum"])
    np.testing.assert_allclose(a.coef, b.coef, rtol=1e-12)


@pytest.mark.parametrize("fmt", ["%Y-%m-%d", "%Y/%m/%d", "%Y%m%d", "%d %b %Y", "%Y-%m-%d %H:%M:%S",
                                 "%Y-%m-%dT%H:%M", "%d %b %Y 00:00"])
def test_clear_text_dates_are_read(chicago, fmt):
    text = chicago.assign(time=chicago.date.dt.strftime(fmt))
    np.testing.assert_allclose(_fit(text).coef, _fit(chicago).coef, rtol=1e-9)


@pytest.mark.parametrize("fmt", ["%d/%m/%Y", "%m/%d/%Y", "%d.%m.%y", "%Y-%d-%m", "%d%m%y",
                                 "%d %m %Y", "%a %d/%m/%Y", "%d-%m-%Y 00:00"])
def test_unclear_text_dates_are_refused(chicago, fmt):
    with pytest.raises(ValueError, match=r"time='time' holds text.*pd.to_datetime\(df\['time'\]"):
        _fit(chicago.assign(time=chicago.date.dt.strftime(fmt)))


@pytest.mark.parametrize("controls, name, close", [
    (["rel hmu"], "rel hmu", "rel hum"), (["np.log(rhumm)"], "rhumm", "rhum"),
    (["C(montth)"], "montth", "month"), ("rhumm + dptp", "rhumm", "rhum"),
])
def test_mistyped_name_inside_a_formula_term(chicago, controls, name, close):
    with pytest.raises(KeyError) as e:
        _fit(chicago.assign(**{"rel hum": chicago.rhum}), controls=controls)
    assert "controls=" in str(e.value) and repr(name) in str(e.value) and repr(close) in str(e.value)


def test_controls_as_index_array_or_none(chicago):
    want = _fit(chicago, controls=["rhum", "dptp"]).formula
    for c in (("rhum", "dptp"), np.array(["rhum", "dptp"]), chicago[["rhum", "dptp"]].columns):
        assert _fit(chicago, controls=c).formula == want
    assert _fit(chicago, controls=None).formula == _fit(chicago).formula
    assert "rhum:dptp" in _fit(chicago, controls=["rhum:dptp"]).formula


def test_options_of_a_penalised_fit(chicago):
    with pytest.raises(TypeError, match="'sp'.*penalised"):
        _fit(chicago, sp=[1, 1])
    with pytest.raises(TypeError, match="'weights'.*var_weights"):
        _fit(chicago, weights=np.ones(len(chicago)))


def test_a_genuine_formula_error_is_not_replaced(chicago):
    with pytest.raises(Exception, match="99"):
        _fit(chicago, controls=["rhum +\n dptp", "C(month, Treatment(99))"])


def test_unpenalised_fit_on_a_penalised_basis_uses_the_short_lag_default(chicago):
    f = _fit(chicago, lag=2, argvar={"fun": "ps", "df": 6}, penalised=False)
    assert f.cb.df[1] == 3 and f.coef.size == f.cb.ncol


def test_penalised_fit_keeps_its_lag_knots(chicago):
    f = _fit(chicago, lag=2, argvar={"fun": "cr", "df": 6}, sp=[1.0])
    assert f.cb.df[1] == 5


def test_fractions_in_the_figure_warn(fit):
    pytest.importorskip("matplotlib").use("Agg")
    with pytest.warns(UserWarning, match="0 to 100"):
        fit.figure(percentiles=(0.01, 0.5, 0.99))


def test_single_stratum_overall_is_the_effect_on_every_lag(chicago):
    """What the crossbasis docstring says about its scale."""
    f = _fit(chicago, argvar={"fun": "lin"}, arglag={"fun": "strata"})
    assert f.coef.size == 1
    np.testing.assert_allclose(f.predict(at=[10], cen=0).allfit[0], f.coef[0] * 10 * 4, rtol=1e-12)
