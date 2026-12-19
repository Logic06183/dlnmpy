# Bases and cross-bases

The building blocks, as in R: a one-dimensional basis for the exposure or the lags, and the cross-basis that combines the two.

::: dlnmpy.core.crossbasis

::: dlnmpy.core.CrossBasis

::: dlnmpy.core.onebasis

::: dlnmpy.core.OneBasis

## Basis functions

These are the values of `fun` in `argvar` and `arglag`.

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
