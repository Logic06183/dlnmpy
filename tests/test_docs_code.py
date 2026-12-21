"""The code in the README, AGENTS.md and the documentation runs.

The Python blocks of a page run in order in one namespace. Comment lines
directly under an expression are read as its output and compared. A comment
after a blank line, or above a statement, is only a comment.
"""

import ast
import contextlib
import io
import re
import warnings
from pathlib import Path

import pytest

import dlnmpy as dl

pytest.importorskip("statsmodels")
matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")

ROOT = Path(__file__).resolve().parents[1]
PAGES = ["README.md", "AGENTS.md", *(str(p.relative_to(ROOT)) for p in sorted((ROOT / "docs").rglob("*.md")))]
BLOCK = re.compile(r"^```python[^\n]*\n(.*?)^```", re.M | re.S)
FENCES = {p: BLOCK.findall((ROOT / p).read_text(encoding="utf-8")) for p in PAGES if (ROOT / p).exists()}


def _quoted_output(lines, end):
    """Comment lines straight after line ``end`` (1-based)."""
    out = []
    for line in lines[end:]:
        if not line.startswith("#"):
            break
        out.append(line[2:])
    return "\n".join(out)


def _squash(s):
    return re.sub(r"\s+", " ", s).strip()


def run_block(code, ns):
    lines = code.split("\n")
    compared = 0
    for st in ast.parse(code).body:
        src = "\n".join(lines[st.lineno - 1:st.end_lineno])
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            exec(compile(src + "\n", "<docs>", "single"), ns)
        want = _quoted_output(lines, st.end_lineno) if isinstance(st, ast.Expr) else ""
        if want:
            assert _squash(buf.getvalue()) == _squash(want), f"output of: {src}"
            compared += 1
    return compared


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    """The files that "Using your own data" reads."""
    df = dl.datasets.chicago_nmmaps().iloc[:1500]
    out = df[["date", "rhum"]].assign(deaths=df.death, tmean=df.temp, population=2_700_000,
                                      holiday=(df.doy == 1).astype(int))
    out.drop(index=[400, 401]).to_csv(tmp_path / "mortality.csv", index=False)     # two missing days
    out.assign(date=out.date.dt.strftime("%d/%m/%Y")).to_csv(tmp_path / "mortality_dmy.csv", index=False)
    df[["date"]].sample(300, random_state=1).rename(columns={"date": "date_of_death"}).to_csv(
        tmp_path / "deaths_line_list.csv", index=False)
    monkeypatch.chdir(tmp_path)


@pytest.mark.parametrize("page", [p for p, blocks in FENCES.items() if blocks])
def test_code_runs_and_quoted_output_matches(page, workdir):
    import matplotlib.pyplot as plt
    if page.endswith("recipes.md"):
        pytest.importorskip("mixmetapy")
    ns = {}
    with warnings.catch_warnings(), matplotlib.rc_context():
        warnings.simplefilter("error", UserWarning)
        warnings.filterwarnings("ignore", message=".*no within-group variance.*")
        for block in FENCES[page]:
            run_block(block, ns)
            plt.close("all")
    dl.plot.set_theme("journal")


def test_the_pages_people_copy_from_have_code():
    assert len(FENCES) >= 20
    for page in ("README.md", "AGENTS.md", "docs/quickstart.md", "docs/your-data.md",
                 "docs/reading-results.md", "docs/recipes.md", "docs/coming-from-r.md"):
        assert FENCES[page], page


def test_a_wrong_quoted_output_is_caught():
    with pytest.raises(AssertionError):
        run_block("1 + 1\n# 3\n", {})
    assert run_block("1 + 1\n# 2\n\n# a comment\nx = 1\n", {}) == 1
