---
description: What the table should look like, missing days, model choices, offsets and individual records
---

# Using your own data

dlnmpy needs a pandas data frame with one row per day. Three columns are enough: the date, the daily count and the exposure.

| date | deaths | tmean |
|---|---|---|
| 2010-01-01 | 41 | 23.4 |
| 2010-01-02 | 38 | 25.1 |

The names are up to you, spaces and brackets included, and extra columns do no harm.

## Read it and check the days

Lags are counted in rows, as in R. If a day is missing, every lag after it points at the wrong day, so put the missing days back as empty rows first.

```python
import pandas as pd
import dlnmpy as dl

df = pd.read_csv("mortality.csv", parse_dates=["date"])
df = df.sort_values("date").set_index("date").asfreq("D").reset_index()
df["dow"] = df["date"].dt.day_name()

df[["deaths", "tmean"]].isna().sum()      # days without data
```

If the dates in your file are written 31/01/2010 or 01/31/2010, say which. `parse_dates` leaves a column it cannot read as text, without an error:

```python
raw = pd.read_csv("mortality_dmy.csv")
raw["date"] = pd.to_datetime(raw["date"], format="%d/%m/%Y")
raw["date"].dtype                         # datetime64, not object or str
```

`asfreq("D")` leaves the new rows empty. A day with a missing exposure drops out of the model together with the days whose lag history includes it. A day with a missing count drops out on its own. If no row in your file really means no deaths, fill the count with zero.

## Fit and read the results

```python
fit = dl.dlnm(df, outcome="deaths", exposure="tmean", lag=21,
              time="date", df_per_year=7, dow="dow")

print(fit.summary())
fit.mmt(seed=1)                 # minimum mortality temperature
fit.rr_at([1, 99])              # relative risk at the 1st and 99th percentiles
fit.attributable(seed=1)        # attributable numbers and fractions
ax = fit.figure(xlab="Mean temperature (°C)")
ax.figure.savefig("curve.png", dpi=300)
```

[Reading the results](reading-results.md) explains each of these, and what to check before you trust them.

## Choices you will have to defend

| Choice | Default | When to change it |
|---|---|---|
| `lag` | none, you must give it | 21 days when cold matters, since its effect is slow. 3 to 10 days for heat alone. |
| `argvar` | natural spline, knots at the 10th, 75th and 90th percentiles | Place the knots where you expect the curve to bend. Use fewer with short series or small counts. |
| `arglag` | natural spline, 3 knots equally spaced on the log scale | Rarely. Fewer knots with few deaths. |
| `df_per_year` | 7 | 6 to 10 are common. Try more to see whether season is still confounding the result. |
| `dow` | not included | Include it for deaths and admissions. |
| `controls` | none | Humidity, public holidays, influenza, a policy change. |
| `family` | `"quasipoisson"` | It allows for overdispersion, which daily counts nearly always have. |

Leave out `time` and there is no control for season at all, so a temperature effect will mostly be a winter effect.

```python
fit = dl.dlnm(df, "deaths", "tmean", lag=14,
              argvar={"fun": "ns", "knots": dl.percentile_knots(df["tmean"], [10, 75, 90])},
              arglag={"fun": "ns", "knots": dl.logknots(14, 2)},      # the default is 3 knots
              time="date", df_per_year=8, dow="dow",
              controls=["rhum", "C(holiday)"])
```

`controls` takes column names or formula terms. Inside a formula term, a name with a space needs `Q()`, as in `"np.log(Q('rel hum'))"`. Wrap a category stored as a number in `C()`.

## Records of individual deaths

Count them by day first, and give the days without a death a zero:

```python
people = pd.read_csv("deaths_line_list.csv", parse_dates=["date_of_death"])
counts = people.groupby("date_of_death").size()
daily = counts.reindex(pd.date_range(counts.index.min(), counts.index.max()), fill_value=0)
daily = daily.rename_axis("date").reset_index(name="deaths")
```

Then join the exposure on the date with `daily.merge(weather, on="date", how="left")`. If the analysis has to stay at the level of the person, use a [case-crossover design](recipes.md#time-stratified-case-crossover).

## A population that changes

For a long series, put the log of the population in the model as an offset:

```python
import numpy as np

df["log_pop"] = np.log(df["population"])
fit = dl.dlnm(df, "deaths", "tmean", lag=21, time="date", dow="dow", offset="log_pop")
```

## Several places

Fit one model per place and pool the curves, as in the [two-stage recipe](recipes.md#several-cities-two-stage). Do not stack the places in one data frame without `group=`, or the last days of one become the lags of the next.

If your exposure is a grid (ERA5, CHIRTS, a satellite product), see [from a grid to a daily series](recipes.md#from-a-grid-to-a-daily-series).
