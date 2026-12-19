# Plotting

All plotting functions return matplotlib axes. The style is applied per figure, so your own matplotlib settings are left alone. Choose `plot.set_theme("journal")` (greyscale, the default) or `plot.set_theme("colour")`.

::: dlnmpy.plot
    options:
      show_root_heading: false
      members: [set_theme, style, set_style, plot_overall_risk, plot_attributable, plot_crosspred, overlay_slices, summary_figure, plot_crossreduce]
