---
description: dlnm(), the one-call workflow, and the DLNM object it returns
---

# One-call workflow

`dlnm()`, in `dlnmpy.workflow`, builds the cross-basis, adds the seasonal spline and day of the week, fits the model and returns a `DLNM` object that knows its own data. The MMT, relative risks, attributable fractions and the standard figure are then methods on that object.

::: dlnmpy.workflow.dlnm

::: dlnmpy.workflow.DLNM

::: dlnmpy.workflow.percentile_knots

::: dlnmpy.workflow.percentile_of
