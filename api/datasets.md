# Datasets

The R package's example data ship inside dlnmpy, so nothing from R is needed.

## dl.datasets.chicago_nmmaps

```python
dl.datasets.chicago_nmmaps()
"""Chicago NMMAPS daily time series (5114 days).

Returns
-------
DataFrame
    ``date``, ``time`` (day number), ``year``, ``month``, ``doy``, ``dow``,
    ``death``, ``cvd``, ``resp``, ``temp`` and ``dptp`` (°C), ``rhum``,
    ``pm10`` and ``o3``.

Examples
--------
>>> import dlnmpy as dl
>>> dl.datasets.chicago_nmmaps()[["date", "death", "temp"]].head(2)
        date  death      temp
0 1987-01-01    130 -0.277778
1 1987-01-02    150  0.555556
"""
```

## dl.datasets.drug

```python
dl.datasets.drug()
"""Simulated trial with drug doses that change from week to week.

Returns
-------
DataFrame
    ``id``, ``out`` (the outcome), ``sex`` and the daily dose in each week.

Examples
--------
>>> import dlnmpy as dl
>>> dl.datasets.drug().columns.tolist()
['id', 'out', 'sex', 'day1.7', 'day8.14', 'day15.21', 'day22.28']
"""
```

## dl.datasets.nested

```python
dl.datasets.nested()
"""Simulated nested case-control study with occupational exposure histories.

Returns
-------
DataFrame
    ``id``, ``case``, ``age``, ``riskset`` and the exposure in each 5-year age
    period.

Examples
--------
>>> import dlnmpy as dl
>>> dl.datasets.nested().shape
(600, 14)
"""
```

## dl.datasets.simulate_cities

```python
dl.datasets.simulate_cities(n_cities=12, n_days=2000, seed=1, cen=18.0)
"""Simulate daily temperature and counts for several locations with a
known exposure-lag-response association, for examples and tests.

The true overall cumulative curve is ``slope * (t - cen)^2`` with a
1.6-fold steeper heat side, distributed over lags 0-10 with exponentially
decaying weights; ``slope`` varies with each city's mean temperature so
that a meta-regression on mean temperature explains the heterogeneity.
Returns a DataFrame with columns ``city``, ``time``, ``tmean``, ``y``.

Parameters
----------
n_cities, n_days : int
seed : int
cen : float
    Temperature of minimum risk.

Returns
-------
DataFrame
    One row per city and day.

Examples
--------
>>> import dlnmpy as dl
>>> dl.datasets.simulate_cities(n_cities=2, n_days=100).groupby("city").size().tolist()
[100, 100]
"""
```
