---
description: One analysis in R's dlnm and in dlnmpy, side by side
---

# Coming from R

If you know `dlnm` in R, you already know dlnmpy. The functions have the same names, take the same arguments and return the same numbers. This page runs one analysis in both languages: example 3 of Gasparrini's vignette *Distributed lag linear and non-linear models for time series data*, a temperature DLNM over lags 0 to 30 in Chicago.

## 1. Load the data

<div class="grid" markdown>

```r title="R"
library(dlnm)
library(splines)

data(chicagoNMMAPS)
```

```python title="Python"
import dlnmpy as dl

chicago = dl.datasets.chicago_nmmaps()
```

</div>

## 2. Build the cross-bases

A B-spline for temperature with equally spaced knots, a natural spline for the lags with knots on the log scale, and PM10 at lags 0 to 1 as a confounder.

<div class="grid" markdown>

```r title="R"
cb3.pm <- crossbasis(chicagoNMMAPS$pm10, lag = 1,
  argvar = list(fun = "lin"),
  arglag = list(fun = "strata"))

varknots <- equalknots(chicagoNMMAPS$temp,
  fun = "bs", df = 5, degree = 2)
lagknots <- logknots(30, 3)

cb3.temp <- crossbasis(chicagoNMMAPS$temp, lag = 30,
  argvar = list(fun = "bs", knots = varknots),
  arglag = list(knots = lagknots))
```

```python title="Python"
cb3_pm = dl.crossbasis(chicago.pm10, lag=1,
    argvar={"fun": "lin"},
    arglag={"fun": "strata"})

varknots = dl.equalknots(chicago.temp,
    fun="bs", df=5, degree=2)
lagknots = dl.logknots(30, 3)

cb3_temp = dl.crossbasis(chicago.temp, lag=30,
    argvar={"fun": "bs", "knots": varknots},
    arglag={"knots": lagknots})
```

</div>

`list(...)` becomes a `dict`, and `$` becomes a dot. Everything else is the same.

As in R, the spline here is cubic: `degree` in `equalknots` only sets the number of knots. For a quadratic spline put the degree in the basis as well, `argvar={"fun": "bs", "degree": 2, "knots": varknots}`.

## 3. Fit the model

<div class="grid" markdown>

```r title="R"
model3 <- glm(
  death ~ cb3.pm + cb3.temp + ns(time, 7 * 14) + dow,
  family = quasipoisson(), chicagoNMMAPS)
```

```python title="Python"
ns_time = dl.onebasis(chicago.time, "ns", df=7 * 14)
X = dl.design_matrix(chicago, ("cb3_pm", cb3_pm),
    ("cb3_temp", cb3_temp), ("ns_time", ns_time),
    intercept=False)

model3 = dl.fit_glm(
    "death ~ " + " + ".join(X.columns) + " + C(dow)",
    chicago.join(X), family="quasipoisson")
```

</div>

This is the one step that reads differently. R's formula expands a cross-basis into its columns by itself. In Python, `design_matrix` names the columns (`cb3_temp_v1_l1`, and so on) and they go into the formula. `fit_glm` reproduces R's `glm`, including how it drops aliased columns, so the coefficients agree to about 1e-14. Any other fitting library works too, since `crosspred` only needs the coefficients and their covariance matrix.

If you do not need the separate steps, `dl.dlnm()` does steps 2 and 3 in one call (see the [Quickstart](quickstart.md)).

## 4. Predict and plot

<div class="grid" markdown>

```r title="R"
pred3.temp <- crosspred(cb3.temp, model3,
  cen = 21, by = 1)

plot(pred3.temp, "overall",
  xlab = "Temperature", ylab = "RR")
plot(pred3.temp, "slices",
  var = c(-20, 33), lag = c(0, 5))

pred3.temp$allRRfit[c("-20", "33")]
```

```python title="Python"
pred3_temp = dl.crosspred(cb3_temp, model3,
    cen=21, by=1, name="cb3_temp")

pred3_temp.plot("overall",
    xlab="Temperature", ylab="RR")
pred3_temp.plot("slices",
    var=[-20, 33], lag=[0, 5])

pred3_temp.overall().query("var in [-20, 33]")
```

</div>

The `name=` argument tells `crosspred` which columns of the model belong to this cross-basis. In R the model object carries that link itself.

## 5. Compare the numbers

The overall cumulative relative risk over lags 0 to 30, relative to 21 °C:

| Temperature | R | dlnmpy |
|---|---|---|
| −20 °C | 1.182796 (1.025958 to 1.363609) | 1.182796 (1.025958 to 1.363609) |
| 33 °C | 1.979095 (1.425493 to 2.747694) | 1.979095 (1.425493 to 2.747694) |

The R values are from `tools/make_fixtures.R` in the repository (stored in `tests/fixtures/cases.json`), and the test suite checks the whole prediction against them to 1e-12.

## What changes, in short

| R | Python |
|---|---|
| `list(fun = "ns", df = 4)` | `{"fun": "ns", "df": 4}` |
| `lag = c(2, 8)` | `lag=(2, 8)` |
| `from = -10` | `from_=-10` |
| `model.link = "log"`, `Boundary.knots = b` | `model_link="log"`, `boundary_knots=b` (the R spellings are accepted too) |
| `pred$allRRfit["33"]` | `pred.overall().query("var == 33")`, or `pred.allRRfit` as an array |
| `plot(pred, "contour")` | `pred.plot("contour")` |
| `attrdl(...)`, `findmin(...)` from Gasparrini's scripts | `dl.attrdl(...)`, `dl.findmin(...)` built in |
| `mixmeta(...)` | `mixmetapy.mixmeta(...)`, with `pip install "dlnmpy[twostage]"` |

The [R to Python mapping](r-to-python.md) lists every function and the few places where behaviour differs.
