"""Every public function and class is documented, with an example that runs."""

import doctest
import inspect
import re
import warnings

import pytest

import dlnmpy as dl

pytest.importorskip("statsmodels")
matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")

TOP = {n: getattr(dl, n) for n in dl.__all__ if not inspect.ismodule(getattr(dl, n))}
MODULES = {f"datasets.{n}": getattr(dl.datasets, n) for n in dl.datasets.__all__}
MODULES.update({f"plot.{n}": getattr(dl.plot, n) for n in dl.plot.__all__ if callable(getattr(dl.plot, n))})
PUBLIC = {**TOP, **MODULES}


def _section(doc, name):
    m = re.search(rf"^{name}\n-+\n(.*?)(?=^\w[\w ]*\n-+\n|\Z)", doc, re.M | re.S)
    return m.group(1) if m else None


@pytest.mark.parametrize("name", sorted(PUBLIC))
def test_docstring_is_complete(name):
    obj = PUBLIC[name]
    doc = inspect.getdoc(obj) or ""
    assert len(doc.split("\n\n")[0]) > 15, "no summary"
    assert ">>> " in (_section(doc, "Examples") or ""), "no example"
    if inspect.isclass(obj):
        undocumented = [k for k, v in vars(obj).items() if not k.startswith("_")
                        and (inspect.isfunction(v) or isinstance(v, property)) and not inspect.getdoc(v)]
        assert not undocumented
        return
    assert _section(doc, "Returns"), "no Returns section"
    params = [("**" if p.kind is p.VAR_KEYWORD else "*" if p.kind is p.VAR_POSITIONAL else "") + p.name
              for p in inspect.signature(obj).parameters.values()]
    text = _section(doc, "Parameters") or ""
    headers = {h.strip() for line in text.split("\n") if line and not line.startswith(" ")
               for h in line.split(" : ")[0].split(",")}
    # ns and bs take **kw only to accept other spellings of Boundary_knots
    missing = [p for p in params if p not in headers and p != "**kw"]
    assert not missing, f"undocumented parameters: {missing}"


@pytest.mark.parametrize("name", sorted(PUBLIC))
def test_example_runs(name):
    import matplotlib.pyplot as plt
    tests = [t for t in doctest.DocTestFinder(recurse=False).find(inspect.unwrap(PUBLIC[name]), name, globs={})
             if t.examples]
    assert tests
    out = []
    # a warning in an example would be copied along with it
    with warnings.catch_warnings(), matplotlib.rc_context():
        warnings.simplefilter("error", UserWarning)
        for t in tests:
            doctest.DocTestRunner(optionflags=doctest.NORMALIZE_WHITESPACE).run(t, out=out.append)
    plt.close("all")
    assert not out, "\n".join(out)
