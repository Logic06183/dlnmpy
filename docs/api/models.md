---
description: fit_glm, fit_clogit, design_matrix and the penalised fitters
---

# Model fitting

`crosspred` and `crossreduce` only need the cross-basis coefficients and their covariance matrix, so any fitting library works. These helpers reproduce R's `glm`, `survival::clogit` and `mgcv::gam(paraPen=)` closely enough that the results match R to the precision given on the [validation](../validation.md) page.

::: dlnmpy.model
    options:
      show_root_heading: false
      members: [design_matrix, fit_glm, fit_clogit, extract_coef_vcov, get_link]

## Penalised DLNMs

See also the [penalised DLNMs guide](../penalized.md).

::: dlnmpy.penalty.cbpen
    options:
      heading_level: 3

::: dlnmpy.penalized.fit_pgam
    options:
      heading_level: 3

::: dlnmpy.penalized.fit_pglm
    options:
      heading_level: 3

::: dlnmpy.penalized.PenalizedGLMResults
    options:
      heading_level: 3
