"""Which public functions of dlnmpy each kind of check calls directly.

Independent checks are the six translations of the authors' published R code
and the CHAP-EWARS comparison (Sections 5.3 and 5.4 of the paper). The
side-by-side analyses and the unit fixtures were written in the same process
as the port. A function counts as exercised by a script when the script calls
it, imports it, or names it as a basis (``"fun": "ns"``). A function reached
only from inside another one, for example ``pretty`` inside ``crosspred``, is
listed as "internal" when an independently checked function reaches it.

Run from the repository root: ``python tools/api_coverage.py``.
"""

import ast
import re
from pathlib import Path

import dlnmpy as dl

ROOT = Path(__file__).resolve().parents[1]
INDEPENDENT = ["lancet_2015.py", "lancet2015_vs_r.py", "bmcmrm_2013.py", "bmcmrm2013_vs_r.py",
               "statmed2014.py", "leone2014.py", "vicedo2019.py", "biomet2017.py",
               "chap_ewars_vs_r.py"]


def _called(text, name):
    pat = (rf"\b(dl|dlnmpy)\.{name}\b|\bimport[^\n]*\b{name}\b"
           rf"|[\"']fun[\"']\s*:\s*[\"']{name}[\"']|\b{name}\(")
    return re.search(pat, text) is not None


def _reached_from(src_dir, roots):
    """Every function name reached, directly or through private helpers, from
    the functions named in ``roots``. A call graph by name over the package
    source; names shared between modules are merged, which can only add
    reach, so the "internal" list is an upper bound."""
    graph = {}
    for path in src_dir.glob("*.py"):
        text = path.read_text()
        for fn in ast.walk(ast.parse(text)):
            if isinstance(fn, ast.FunctionDef):
                body = ast.get_source_segment(text, fn) or ""
                graph.setdefault(fn.name, set()).update(re.findall(r"\b([A-Za-z_]\w*)\(", body))
    seen, stack = set(), list(roots)
    while stack:
        f = stack.pop()
        for g in graph.get(f, ()):
            if g not in seen and g in graph:
                seen.add(g)
                stack.append(g)
    return seen


def classify():
    public = [n for n in dl.__all__ if callable(getattr(dl, n)) and not isinstance(getattr(dl, n), type)]
    indep_text = "".join((ROOT / "examples" / f).read_text() for f in INDEPENDENT)
    sbs_text = (ROOT / "tools" / "side_by_side.py").read_text()
    independent = [n for n in public if _called(indep_text, n)]
    side = [n for n in public if n not in independent and _called(sbs_text, n)]
    rest = [n for n in public if n not in independent and n not in side]
    reached = _reached_from(ROOT / "src" / "dlnmpy", independent)
    internal = [n for n in rest if n in reached]
    tests_only = [n for n in rest if n not in internal]
    return dict(public=public, independent=independent, side_by_side=side,
                internal=internal, tests_only=tests_only)


if __name__ == "__main__":
    c = classify()
    print(f"{len(c['public'])} public functions")
    for k in ("independent", "side_by_side", "internal", "tests_only"):
        print(f"  {k:13s} {len(c[k]):3d}  {', '.join(c[k])}")
