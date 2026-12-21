---
description: crossbasis, onebasis, the basis functions, knots, lags and exposure histories
---

# Bases and cross-bases

The building blocks, as in R: a one-dimensional basis for the exposure or the lags, and the cross-basis that combines the two.

::: dlnmpy.core.crossbasis

::: dlnmpy.core.CrossBasis

::: dlnmpy.core.onebasis

::: dlnmpy.core.OneBasis

## Basis functions

The functions in `dlnmpy.basis`. Their names are the values of `fun` in `argvar` and `arglag`.

::: dlnmpy.basis
    options:
      show_root_heading: false
      heading_level: 3
      members: [lin, poly, strata, thr, integer, ns, bs, ps, cr]

## Knots

::: dlnmpy.knots
    options:
      show_root_heading: false
      heading_level: 3
      members: [logknots, equalknots]

## Lags and exposure histories

::: dlnmpy.lag
    options:
      show_root_heading: false
      heading_level: 3
      members: [exphist, lag_matrix, mklag, seqlag]

## Small helpers from R

::: dlnmpy._rcompat
    options:
      show_root_heading: false
      heading_level: 3
      members: [quantile7, pretty]
