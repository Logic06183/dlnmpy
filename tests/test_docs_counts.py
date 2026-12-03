"""The fixture counts quoted in the README and the manuscript match tests/fixtures.

The README of release 0.8.5 still gave the counts of an earlier fixture set
(32 basis specifications, 9 cross-bases) while the paper gave 36 and 12.
"""

import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
FIX = ROOT / "tests" / "fixtures"


def _counts():
    n_basis = len(json.loads((FIX / "onebasis.json").read_text()))
    # cb1 to cb3 have two cross-bases each (cb1_pm, cb1_temp, ...), the rest one
    n_cb = len([p for p in FIX.glob("cb*.csv")])
    return n_basis, n_cb


@pytest.mark.parametrize("doc", ["README.md", "paper/manuscript.qmd"])
def test_fixture_counts_quoted_in_docs(doc):
    path = ROOT / doc
    if not path.exists():  # sdist without the paper
        pytest.skip(f"{doc} not present")
    text = path.read_text()
    n_basis, n_cb = _counts()
    basis = [int(m) for m in re.findall(r"(\d+) basis(?:-function)? spec", text)]
    cb = [int(m) for m in re.findall(r"(\d+) cross-bases", text)]
    assert basis and all(b == n_basis for b in basis), (doc, basis, n_basis)
    assert cb and all(c == n_cb for c in cb), (doc, cb, n_cb)
