# AGENTS.md

For coding agents, whether you are using dlnmpy in someone's analysis or changing this repository.

dlnmpy is a Python port of R's `dlnm`: distributed lag non-linear models for exposures with delayed effects, mostly temperature and daily deaths. The whole documentation in one file is at <https://logic06183.github.io/dlnmpy/llms-full.txt>.

## Using dlnmpy

Install with `pip install "dlnmpy[models,plot]"`. Plain `pip install dlnmpy` cannot fit models or plot.

Start from `dlnm()`. Drop to `crossbasis`, `fit_glm` and `crosspred` only for something it does not cover.

```python
import dlnmpy as dl

df = dl.datasets.chicago_nmmaps()     # yours: one row per day, sorted, no missing days
fit = dl.dlnm(df, outcome="death", exposure="temp", lag=21,
              time="date", df_per_year=7, dow="dow", controls=["rhum"])

print(fit.summary())
m = fit.mmt(seed=1)                   # m.mmt, m.low, m.high, m.percentile
rr = fit.rr_at([1, 99])               # columns: percentile, temp (your exposure's name), rr, low, high
tab = fit.attributable(seed=1)        # columns: component, range, an, an_low, an_high, af, af_low, af_high
curve = fit.predict(at=[-10, 30]).overall()        # columns: var, fit, low, high
fit.figure(xlab="Temperature (°C)").figure.savefig("curve.png")
```

Rules that prevent wrong answers:

1. Lags are counted in rows. Make sure the date column holds dates and not text (`pd.to_datetime(df["date"], format="%d/%m/%Y")`), sort by it, and fill missing days with `asfreq("D")` before fitting.
2. Always pass `time=`. Without it season is not controlled and the temperature effect is confounded.
3. Percentile arguments run from 0 to 100: `rr_at([1, 99])`. Only `quantile7` takes 0 to 1.
4. Every RR is relative to a reference, `cen`. The methods of `dlnm()` use the MMT. `crosspred` uses the middle of the range unless you pass `cen=`.
5. `rr` and `overall()` are cumulative: the exposure held at that value on every lag, against `cen` on every lag. For one lag, use `pred.slice_lag(lag)` or `pred.slice_var(value)`.
6. `af` is a proportion. `an` covers the whole series, not a year.
7. Several places in one table need `group=`. For effects that may differ by place, fit one model each and pool with `stack_reduced`, `mixmetapy.mixmeta` and `predict_reduced`.
8. `crosspred(..., name=)` must match the name given to `design_matrix` or `to_dataframe`.
9. If the MMT or its interval sits on the 1st or 99th percentile, tell the user. The data do not identify a minimum there.
10. Tell the user which lag, knots, df per year and reference you chose. They are modelling decisions, and they belong to the user.

Do not write R-style formulas such as `death ~ cb`. `fit_glm` sees only the columns of the data, and `crosspred` finds the coefficients by names such as `cb_v1_l1`. Use `dlnm()`, or `design_matrix` as in [Coming from R](https://logic06183.github.io/dlnmpy/coming-from-r.md).

## Changing this repository

```bash
pip install -e ".[dev,docs]"
pytest                          # about four minutes
ruff check src tests
mkdocs build --strict
```

- Numerical equivalence with R comes first. Do not edit anything in `tests/fixtures/` or `tests/reference/`, and do not loosen a tolerance to make a test pass. The fixtures come from the R scripts in `tools/`.
- `paper/` is the source of a published article. Leave it alone.
- Core dependencies are numpy, scipy and pandas. Import statsmodels and matplotlib inside functions, after `need_statsmodels()` or `need_matplotlib()`.
- Python 3.9 is supported.
- Every public function needs Parameters, Returns and an example that runs. Code blocks in the README, this file and the guides are executed by `tests/test_docs_code.py`.
- Write British English, plainly. Add a line to `CHANGELOG.md` for anything a user would notice, and an entry in `docs/defects.md` for a wrong result.
- Hosted CI does not run for this repository. Run the four commands above yourself.
- `CONTRIBUTING.md` has the layout of the code.
