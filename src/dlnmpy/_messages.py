"""Checks whose only job is to say plainly what went wrong and what to do.

None of these changes a result. They turn a mistyped column, keyword or
percentile into a message that names the input and the fix.
"""

from __future__ import annotations

import difflib
import re
import warnings

import numpy as np

FAMILIES = ("quasipoisson", "poisson", "gaussian", "binomial", "quasibinomial")

# what statsmodels' GLM.fit reads when it fits by IRLS; it accepts any other
# keyword too, and discards it without a word
GLM_FIT_OPTIONS = frozenset({
    "start_params", "maxiter", "method", "tol", "scale", "cov_type", "cov_kwds", "use_t",
    "full_output", "disp", "max_start_irls", "wls_method", "tol_criterion", "atol", "rtol",
    "attach_wls",
})


class ColumnNotFoundError(KeyError):
    """A column named in a call is not in the data frame."""

    def __str__(self):                      # KeyError shows the repr of its message
        return str(self.args[0]) if self.args else ""


def did_you_mean(name, options) -> str:
    """``" Did you mean 'a' or 'b'?"``, or an empty string."""
    options = [str(o) for o in options]
    lower = {o.lower(): o for o in reversed(options)}
    near = difflib.get_close_matches(str(name).lower(), list(lower), n=3, cutoff=0.6)
    return f" Did you mean {' or '.join(repr(lower[n]) for n in near)}?" if near else ""


def check_columns(data, **named):
    """Raise :class:`ColumnNotFoundError` for the first of ``named``
    (argument name to column name) that is not a column of ``data``."""
    for arg, col in named.items():
        if col is not None and col not in data.columns:
            raise ColumnNotFoundError(
                f"{arg}={col!r} is not a column of the data.{did_you_mean(col, data.columns)} "
                f"Columns: {', '.join(map(str, data.columns))}")


def explain_formula_error(error, controls, columns) -> None:
    """Raise :class:`ColumnNotFoundError` when ``error`` comes from a formula
    term in ``controls`` that uses a name the data do not have, or that is a
    mistyped column name and not a formula at all. Otherwise do nothing."""
    m = re.search(r"NameError: name '([^']+)' is not defined", str(error))
    if m:
        name = m.group(1)
        used = [str(c) for c in controls if re.search(rf"\b{re.escape(name)}\b", str(c))]
        if used:
            raise ColumnNotFoundError(
                f"controls={used[0]!r} uses {name!r}, which is neither a column of the data nor a "
                "function that formulas know."
                f"{did_you_mean(name, columns)} Columns: {', '.join(map(str, columns))}") from None
    if isinstance(error, SyntaxError) or type(error).__name__ == "PatsyError":
        for c in map(str, controls):
            if c in columns:
                continue
            try:                                # ":" is patsy's interaction, not Python
                compile("(" + c.replace(":", "+") + ")", "<control>", "eval")
            except SyntaxError:
                raise ColumnNotFoundError(
                    f"controls={c!r} is neither a column of the data nor a formula term."
                    f"{did_you_mean(c, columns)} Columns: {', '.join(map(str, columns))}") from None


def check_percentiles(percentiles, stacklevel: int = 3) -> None:
    """Warn when percentiles look like fractions."""
    p = np.atleast_1d(np.asarray(percentiles, dtype=float))
    if p.size and p.max() <= 1 and np.any((p > 0) & (p < 1)):
        want = ", ".join(f"{100 * v:g}" for v in p)
        warnings.warn(f"percentiles run from 0 to 100, and these are all 1 or less: "
                      f"{', '.join(f'{v:g}' for v in p)}. If they are fractions, pass {want} instead.",
                      UserWarning, stacklevel=stacklevel + 1)


def check_keywords(kwargs, allowed, suggest, where: str) -> None:
    """Raise ``TypeError`` for keywords that would be ignored."""
    for k in kwargs:
        if k not in allowed:
            raise TypeError(f"{where} got an unexpected keyword argument {k!r}."
                            f"{did_you_mean(k, suggest)}")


def unknown_family(family) -> ValueError:
    return ValueError(f"unknown family {family!r}. Choose from: {', '.join(FAMILIES)}")


def bases_in(names) -> dict:
    """Names and column counts of the cross-bases and bases among the
    coefficient names of a model."""
    found: dict = {}
    for n in names:
        m = re.match(r"^(.+?)[._]?(?:v\d+[._]l\d+|b\d+)$", str(n))
        if m:
            found[m.group(1)] = found.get(m.group(1), 0) + 1
    return found


def need_statsmodels() -> None:
    try:
        import statsmodels.formula.api  # noqa: F401
    except ModuleNotFoundError as e:
        if (e.name or "").split(".")[0] not in ("statsmodels", "patsy"):
            raise
        raise ImportError('fitting a model needs statsmodels: pip install "dlnmpy[models]"') from e


def need_matplotlib() -> None:
    try:
        import matplotlib.pyplot  # noqa: F401
    except ModuleNotFoundError as e:
        if (e.name or "").split(".")[0] != "matplotlib":
            raise
        raise ImportError('plotting needs matplotlib: pip install "dlnmpy[plot]"') from e
