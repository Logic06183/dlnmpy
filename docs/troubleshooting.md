---
description: Error messages and warnings with their fixes, and results that look wrong
---

# Troubleshooting

## Messages

| Message | What it means | What to do |
|---|---|---|
| `fitting a model needs statsmodels` or `plotting needs matplotlib` | Only the core package is installed. | `pip install "dlnmpy[models,plot]"` |
| `... is not a column of the data` | A column name is mistyped, or the column is the index. | Check `df.columns`. If the date is the index, use `df.reset_index()`. |
| `'date' is not equally spaced and increasing` | Days are missing, repeated or out of order, so lags point at the wrong days. | Sort, then fill the gaps with `asfreq("D")`, as in [Using your own data](your-data.md). With several places in one table, pass `group=`. |
| `time='date' holds text, and ... is not a clear date` | The date column was read as text. | `pd.to_datetime(df["date"], format="%d/%m/%Y")`, with the format your file uses. |
| `percentiles run from 0 to 100` | You passed fractions. | `99`, where you had `0.99`. |
| `centering value unspecified` | `crosspred` chose the middle of the exposure range as the reference. | Pass `cen=`, usually the MMT. The methods of `dlnm()` already do this. |
| `found 0 coefficients matching basis 'cb'` | `crosspred` looks for columns called `cb_v1_l1` and the model has another name. | Pass the name you gave to `design_matrix` or `to_dataframe`, as in `name="cb_temp"`. |
| `... were dropped from the model because they are collinear` | The cross-basis has more parameters than the lags or the data can support, or another term repeats it. | Use fewer df. The lag basis cannot have more columns than there are lags. |
| `the seasonal spline ... would need ... degrees of freedom` | The `time` column is not in days. | Pass the date column. |
| `the cross-basis was built with 'group' but attrdl() was not given one` | Several series are stacked and the lags would run across them. | Pass the same `group=`. |
| `'data' has a repeated index` | Data frames were stacked with `pd.concat`. | `df.reset_index(drop=True)` |
| `ConvergenceWarning` | A penalised or conditional logistic fit did not settle. | Check `.converged`, then use a simpler basis. |

## Results that look wrong

**The minimum mortality temperature is at the very edge of the range.** The curve has no minimum inside the 1st to 99th percentiles. Try fewer knots, look at `fit.figure()`, and use a fixed reference if it stays there. [Reading the results](reading-results.md#before-you-believe-it) has an example.

**The numbers differ from R.** Check these in order: the reference (`cen`), the knots (percentiles of the same series), the df of the seasonal spline, and whether both models use the same days. `print(fit.cb.summary())` prints the same information as `summary(cb)` in R. If they still differ, [open an issue](https://github.com/Logic06183/dlnmpy/issues) with both scripts.

**The interval is very wide.** There are too few deaths for that many parameters. The default cross-basis has 4 x 5 = 20. Try a shorter lag, fewer knots, or a `strata` lag basis.

**Fewer days were fitted than you have.** `print(fit.summary())` gives both numbers. The first `lag` days always go, because their history is incomplete, and so does every day with a missing exposure in its lag history.

**The intervals change slightly from run to run.** The MMT and attributable risk intervals are simulated. Pass `seed=`.

**A penalised fit is slow.** It uses numerical derivatives. A few seconds is normal, and an unpenalised spline is much faster.

## Upgrading

Changes in 0.9.0. If `dl.__version__` is 0.8.6 or earlier, upgrade with `pip install -U "dlnmpy[models,plot]"` to get them:

- An unknown keyword to `dlnm()` or `fit_glm()` now raises `TypeError`. It used to be ignored, so `dlnm(..., penalized=True)` fitted an unpenalised model without a word. The spelling is `penalised`.
- A `time` column of text such as 31/12/2015 raises an error, since the order of day and month is a guess. It used to be guessed, and days could end up in the wrong order or missing.
- `dlnm()` with only three or four lags (`lag=2`, `lag=3`) and no `arglag` now uses fewer lag knots, unless the fit is penalised. The old default had more parameters than lags, and `mmt()` and `rr_at()` failed.

From 0.7: `mixmeta` moved to the separate package [mixmetapy](https://github.com/Logic06183/mixmetapy). `dl.mixmeta`, `dl.MixMeta` and `dlnmpy.meta` still work until 1.0, with a `DeprecationWarning`.

## Asking for help

Open an issue at [github.com/Logic06183/dlnmpy](https://github.com/Logic06183/dlnmpy/issues) with the code, the full message and `dl.__version__`. If the data are confidential, try to show the problem on `dl.datasets.chicago_nmmaps()`.
