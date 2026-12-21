# Plotting

Plots are designed for print: neutral sans-serif, thin marks, hairline gridlines, no top or right spines, a light-grey interval band and a dashed null-effect line. The style is applied per figure (`plot.style()` is a context manager every plotting function uses), so a dlnmpy plot looks the same in a notebook, a script or inside someone else's figure, and your global matplotlib settings are left alone. Choose a theme with `plot.set_theme("journal")` (greyscale, the default) or `plot.set_theme("colour")` (a colour-blind-safe palette validated for adjacent-pair separation: blue estimate, blue-to-red diverging surface with a neutral grey midpoint, blue for cold and red for heat, fixed-order hues for overlays).

Besides the four R plot types (`overall`, `slices`, `contour`, `3d`), there are the figures papers actually print: `plot_overall_risk` (the overall cumulative curve with cold and heat sides, the minimum-risk value and its interval, exposure percentiles along the top and the exposure distribution underneath, as in Gasparrini et al. 2015), `plot_attributable` (attributable fractions or numbers by component with intervals), `overlay_slices` (several curves on one axis with a legend, the R `plot()` + `lines()` idiom) and `summary_figure` (the four-panel figure below). All functions return matplotlib axes, so anything can be adjusted. `examples/gallery.py` renders every figure in both themes.

![summary figure](../assets/summary_colour.png)

![attributable](../assets/attributable_colour.png)

## dl.plot.set_theme

```python
dl.plot.set_theme(name='journal', **overrides)
"""Select the plotting theme (``"journal"`` or ``"colour"``) and apply the
matching rcParams. Keyword overrides replace individual entries
(``line``, ``band``, ``ref``, ``grid``, ``series``, ``cmap_div`` ...).

Parameters
----------
name : {"journal", "colour"}
    Greyscale, or a colour-blind-safe palette.
**overrides
    Entries of the theme to change.

Returns
-------
dict
    The theme now in use.

Examples
--------
>>> import dlnmpy as dl
>>> theme = dl.plot.set_theme("colour")
>>> theme = dl.plot.set_theme("journal")     # back to the default
"""
```

## dl.plot.style

```python
dl.plot.style(font_size=9.0)
"""Context manager applying the theme's rcParams to the figures created
inside it. Every plotting function here uses it, so a plot looks the same
whether or not `set_style` was called, and the caller's global
settings are left alone::

    with dl.plot.style():
        fig, axes = plt.subplots(1, 2)

Parameters
----------
font_size : float
    Base size in points.

Returns
-------
context manager

Examples
--------
>>> import matplotlib.pyplot as plt
>>> import dlnmpy as dl
>>> with dl.plot.style():
...     figure, axes = plt.subplots(1, 2)
...
"""
```

## dl.plot.set_style

```python
dl.plot.set_style(font_size=9.0)
"""Apply the journal-figure style (neutral sans-serif, thin axes, hairline
solid gridlines, no top/right spines) to matplotlib's global rcParams, for
figures assembled by hand around the dlnmpy plots.

Parameters
----------
font_size : float
    Base size in points.

Returns
-------
None

Examples
--------
>>> import dlnmpy as dl
>>> dl.plot.set_style(font_size=8)
"""
```

## dl.plot.plot_overall_risk

```python
dl.plot.plot_overall_risk(pred, x=None, mmt=None, percentiles=(1, 10, 50, 90, 99), hist=True, cold_heat=True, ci_level=None, exp=None, ax=None, xlab=None, ylab=None, title=None, mmt_label=True, hist_bins=60, **kwargs)
"""The exposure-response figure of a temperature-mortality paper: the
overall cumulative curve with its interval, the cold side and the heat
side of the minimum-risk value in the theme's two hues, the minimum-risk
value marked, exposure percentiles along the top, and the exposure
distribution below on the same axis.

Parameters
----------
pred : CrossPred
    Overall cumulative predictions, centred at the minimum-risk value.
x : array_like, optional
    The exposure series, for the percentile axis and the histogram.
mmt : float or MMTResult, optional
    Minimum-risk value; an `attribution.MMTResult` also
    draws its interval. Defaults to ``pred.cen``.
percentiles : sequence
    Percentiles of ``x`` to mark on the upper axis.
hist : bool
    Draw the distribution of ``x`` under the curve (needs ``x``).
cold_heat : bool
    Shade the interval in the cold and heat hues either side of ``mmt``.
ax : Axes, optional
    Draw on this axis (then no histogram panel is added).
ci_level : float, optional
exp : bool, optional
    Exponentiate. Default: yes for log and logit links.
xlab, ylab, title : str, optional
mmt_label : bool
    Write the minimum-risk value next to its line.
hist_bins : int
**kwargs
    Passed to matplotlib's ``plot``.

Returns
-------
Axes
    The curve axis. With ``hist``, the histogram axis is available as
    ``ax.hist_ax``.

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
>>> m = fit.mmt(seed=1)
>>> ax = dl.plot.plot_overall_risk(fit.predict(), x=df.temp, mmt=m, xlab="Temperature (°C)")
"""
```

## dl.plot.plot_attributable

```python
dl.plot.plot_attributable(table, kind='af', components=None, ax=None, xlab=None, title=None, percent=True)
"""Attributable fractions (``kind="af"``) or numbers (``"an"``) by
component from `attr_table`, as a dot-and-interval chart:
cold components in the cold hue, heat in the heat hue, total in the line
colour. ``components`` selects and orders the rows (default: all, total
first).

Parameters
----------
table : DataFrame
    From `attr_table` or ``fit.attributable()``.
kind : {"af", "an"}
components : list of str, optional
    Rows to draw, in order.
ax : matplotlib Axes, optional
xlab, title : str, optional
percent : bool
    Show fractions as percentages.

Returns
-------
Axes

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
>>> ax = dl.plot.plot_attributable(fit.attributable(seed=1), components=["total", "cold", "heat"])
"""
```

## dl.plot.plot_crosspred

```python
dl.plot.plot_crosspred(pred, ptype=None, var=None, lag=None, ci='area', ci_level=None, cumul=False, exp=None, ax=None, xlab=None, ylab=None, zlab=None, title=None, **kwargs)
"""Plot a ``CrossPred`` object.

Parameters
----------
ptype : {"overall", "slices", "contour", "3d"}, optional
    Defaults to "slices" if ``var``/``lag`` given, "overall" for
    unlagged bases, otherwise "3d".
var, lag : float or list, optional
    Values at which to cut slices (lag-response at ``var``,
    exposure-response at ``lag``); several values give a panel grid.
ci : {"area", "lines", "bars", "n"}
exp : bool, optional
    Exponentiate (default: yes for log/logit links).
xlab, ylab, zlab : str, optional
    Axis labels, with the same meaning as in R: for "overall" and
    "slices", ``ylab`` is the outcome; for "contour" and "3d", ``ylab``
    is the lag axis and ``zlab`` the outcome (colour bar or z axis).
pred : CrossPred
ci_level : float, optional
    Coverage, if different from that of ``pred``.
cumul : bool
    Plot incremental cumulative effects (needs ``cumul=True`` in
    `crosspred`).
ax : matplotlib Axes, optional
    Axes to draw on.
title : str, optional
**kwargs
    Passed to the matplotlib call that draws the main mark.

Returns
-------
Axes or array of Axes

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
>>> ax = fit.predict(cen=21).plot("overall", xlab="Temperature (°C)", ylab="RR")
>>> axes = fit.predict(at=[-10, 30], cen=21).plot("slices", var=[-10, 30])
"""
```

## dl.plot.overlay_slices

```python
dl.plot.overlay_slices(pred, var=None, lag=None, ci='n', ci_level=None, exp=None, ax=None, xlab=None, ylab=None, title=None, labels=None, legend=True)
"""Several lag-response (``var=[...]``) or exposure-response (``lag=[...]``)
curves on one axis, with fixed-order colours (or line styles in the
journal theme), direct labels at the line ends and a legend, as one would
do in R with ``plot(...)`` followed by ``lines(...)``.

Parameters
----------
pred : CrossPred
var, lag : list of float
    Give one of the two. The values must be in the prediction grid.
ci : {"n", "area", "lines", "bars"}
    How to draw the intervals. ``"n"`` leaves them out.
ci_level : float, optional
exp : bool, optional
    Exponentiate. Default: yes for log and logit links.
ax : matplotlib Axes, optional
    Axes to draw on.
xlab, ylab, title : str, optional
labels : list of str, optional
legend : bool

Returns
-------
Axes

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
>>> ax = dl.plot.overlay_slices(fit.predict(at=[-10, 30], cen=21), var=[-10, 30])
"""
```

## dl.plot.summary_figure

```python
dl.plot.summary_figure(pred, var=None, lag=None, xlab='Var', ylab=None, figsize=(7.2, 5.6), exp=None)
"""The standard four-panel figure: overall cumulative curve, contour of
the exposure-lag-response surface, lag-response curves at ``var`` values
and exposure-response curves at ``lag`` values (overlaid).

Parameters
----------
pred : CrossPred
var, lag : list of float, optional
    Values for the two panels of curves.
xlab, ylab : str, optional
figsize : (float, float)
    Inches.
exp : bool, optional
    Exponentiate. Default: yes for log and logit links.

Returns
-------
tuple (Figure, array of Axes)

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
>>> figure, axes = dl.plot.summary_figure(fit.predict(cen=21), xlab="Temperature (°C)")
"""
```

## dl.plot.plot_crossreduce

```python
dl.plot.plot_crossreduce(red, ci='area', ci_level=None, exp=None, ax=None, xlab=None, ylab=None, title=None, **kwargs)
"""Plot a ``CrossReduce`` object.

Parameters
----------
red : CrossReduce
ci : {"area", "lines", "bars", "n"}
ci_level : float, optional
exp : bool, optional
    Exponentiate. Default: yes for log and logit links.
ax : matplotlib Axes, optional
    Axes to draw on.
xlab, ylab, title : str, optional
**kwargs
    Passed to matplotlib's ``plot``.

Returns
-------
Axes

Examples
--------
>>> import dlnmpy as dl
>>> df = dl.datasets.chicago_nmmaps()
>>> fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
>>> ax = fit.reduce(cen=21).plot(xlab="Temperature (°C)")
"""
```
