---
description: The figures, the two themes and how to adjust them
---

# Plotting

Plots are designed for print: neutral sans-serif, thin marks, hairline gridlines, no top or right spines, a light-grey interval band and a dashed null-effect line. The style is applied per figure (`plot.style()` is a context manager every plotting function uses), so a dlnmpy plot looks the same in a notebook, a script or inside someone else's figure, and your global matplotlib settings are left alone. Choose a theme with `plot.set_theme("journal")` (greyscale, the default) or `plot.set_theme("colour")` (a colour-blind-safe palette validated for adjacent-pair separation: blue estimate, blue-to-red diverging surface with a neutral grey midpoint, blue for cold and red for heat, fixed-order hues for overlays).

Besides the four R plot types (`overall`, `slices`, `contour`, `3d`), there are the figures papers actually print: `plot_overall_risk` (the overall cumulative curve with cold and heat sides, the minimum-risk value and its interval, exposure percentiles along the top and the exposure distribution underneath, as in Gasparrini et al. 2015), `plot_attributable` (attributable fractions or numbers by component with intervals), `overlay_slices` (several curves on one axis with a legend, the R `plot()` + `lines()` idiom) and `summary_figure` (the four-panel figure below). All functions return matplotlib axes, so anything can be adjusted. `examples/gallery.py` renders every figure in both themes.

![summary figure](../assets/summary_colour.png)

![attributable](../assets/attributable_colour.png)

::: dlnmpy.plot
    options:
      show_root_heading: false
      members: [set_theme, style, set_style, plot_overall_risk, plot_attributable, plot_crosspred, overlay_slices, summary_figure, plot_crossreduce]
