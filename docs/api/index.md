---
description: Which function to start with
---

# API reference

Everything below is importable from the top level, so `import dlnmpy as dl` and then `dl.crossbasis(...)`, `dl.dlnm(...)` and so on. The pages are generated from the docstrings in the source, so they always match the installed version.

| If you want to | Start with |
|---|---|
| Go from a data frame to the MMT, relative risks and attributable fractions in one call | [`dlnm`](workflow.md) |
| Build a cross-basis and fit your own model, as in R | [`crossbasis`](bases.md), [`fit_glm`](models.md), [`crosspred`](predict.md) |
| Reduce a DLNM for a second-stage meta-analysis | [`crossreduce`](predict.md), [`stack_reduced`](twostage.md) |
| Attributable numbers and fractions, minimum mortality temperature | [`attrdl`](attribution.md), [`mmt`](attribution.md), [`attr_table`](attribution.md) |
| Penalised DLNMs | [`cbpen`, `fit_pgam`](models.md) |
| Figures | [`dlnmpy.plot`](plot.md) |

The names follow the R package `dlnm`. Where R uses a dot or a reserved word, dlnmpy uses an underscore (`from_` for `from`, `model_link` for `model.link`). The [R to Python mapping](../r-to-python.md) lists every difference.
