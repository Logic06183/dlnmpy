"""Check dlnmpy's cross-basis inside CHAP-EWARS against the R model.

CHAP-EWARS (chap-models/chapkit_ewars_model) is a cleaned-up version, run on
the Chap platform, of the WHO EWARS-csd early-warning model for
climate-sensitive disease. Its predict.R builds one dlnm cross-basis per
climate covariate and fits a negative binomial model with R-INLA:

    crossbasis(x, lag = c(1, nlag),
               argvar = list(fun = "ns", knots = equalknots(x, 2)),
               arglag = list(fun = "ns", df = min(nlag, round(nlag / 2) + 2)),
               group = ID_spat)

Geir Kjetil Sandve ported the model to Python
(https://github.com/sandvelab/DevelopPythonVersionOfChapEwars), using dlnmpy
for the cross-basis. His repository stores the model frame that the R model
builds and hands to inla(), with R's cross-basis columns, from a seeded,
instrumented run of the unmodified predict.R (chapkit_ewars_model @ 964eea8b,
dlnm 2.4.10, R-INLA 25.10.19). That R run was set up independently of the
dlnmpy project.

This script downloads four of those frames from commit
bac93876bbf7d3a984ed387c7cccf214244401f5 (two datasets: the EWARS monthly
example, 23 locations, and weekly Nicaragua, 10 locations; two lag
specifications: nlag = 3 for both covariates, and nlag = 3 for rainfall with
nlag = 6 for temperature), checks each against a hardcoded SHA-256, rebuilds
every cross-basis with dlnmpy from the frame's own covariate and location
columns, and compares it with R's columns. The other two specifications in
that repository (no covariates, and a region-specific seasonal term) use the
same cross-bases as the first.

That gives six distinct cross-bases. Pass: identical column names, identical
missing-value pattern (the first nlag rows of each location, where the lag
reaches before the series starts) and |python - R| <= 1e-12 everywhere else.
The R values are read back from the stored CSV frames, so the differences
include CSV rounding of R's doubles. Sandve's own comparison, made in memory,
found at most 4.4e-16. The frames are cached in
examples/chap_ewars/ and are not redistributed with dlnmpy.
"""

import hashlib
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

import dlnmpy as dl

COMMIT = "bac93876bbf7d3a984ed387c7cccf214244401f5"
BASE = (f"https://raw.githubusercontent.com/sandvelab/DevelopPythonVersionOfChapEwars/{COMMIT}/"
        "analysis/03_referenceHarness/results/fits")
FRAMES = {
    ("monthly_ewars", "default"): "186f011ecf05e1f7d8022241412245b61d03955035b100b09f650a1865a348e7",
    ("monthly_ewars", "nlags_3_6"): "9349d0c3b2c66692a857f66e7529feaaefd667bc5c2a4dbf8dbe0a6856eee523",
    ("weekly_nicaragua", "default"): "dc814504e26a400148bc22ae7ac134a1442c6fa3de3adf1e002a8ce2eb8666db",
    ("weekly_nicaragua", "nlags_3_6"): "a6142ac4f5915c3a237c0bd0173f0083b4b79573dd60b4ccf2acfb99714e0992",
}
NLAG = {"default": {"rainfall": 3, "mean_temperature": 3},
        "nlags_3_6": {"mean_temperature": 6}}  # its rainfall basis is the default's
CACHE = Path(__file__).with_name("chap_ewars")
ATOL = 1e-12


def load(dataset: str, variant: str) -> pd.DataFrame:
    """Download (once) and verify one R model frame."""
    path = CACHE / f"{dataset}__{variant}__model_frame.csv.gz"
    if not path.exists():
        CACHE.mkdir(exist_ok=True)
        url = f"{BASE}/{dataset}/{variant}/rep1/model_frame.csv.gz"
        path.write_bytes(urllib.request.urlopen(url).read())
    if hashlib.sha256(path.read_bytes()).hexdigest() != FRAMES[(dataset, variant)]:
        raise SystemExit(f"{path.name}: SHA-256 does not match the pinned commit")
    return pd.read_csv(path)


def r_round(v: float) -> int:
    """R's round() rounds half to even, as Python's does."""
    return int(round(v))


def python_basis(frame: pd.DataFrame, covariate: str, nlag: int):
    """predict.R's cross-basis for one covariate, built with dlnmpy."""
    x = frame[covariate].to_numpy(dtype=float)
    cb = dl.crossbasis(
        x,
        lag=(1, nlag),
        argvar={"fun": "ns", "knots": dl.equalknots(x, 2)},
        arglag={"fun": "ns", "df": min(nlag, r_round(nlag / 2) + 2)},
        group=frame["ID_spat"].to_numpy(),
    )
    return cb.matrix, [f"basis_{covariate}.{c}" for c in cb.colnames]


def main() -> int:
    failures, compared, worst = 0, 0, 0.0
    for (dataset, variant) in FRAMES:
        frame = load(dataset, variant)
        for covariate, nlag in NLAG[variant].items():
            py, names = python_basis(frame, covariate, nlag)
            r_names = [c for c in frame.columns if c.startswith(f"basis_{covariate}.")]
            r = frame[r_names].to_numpy(dtype=float)
            ok_names = names == r_names
            ok_na = py.shape == r.shape and bool(np.array_equal(np.isnan(py), np.isnan(r)))
            both = ~np.isnan(r) & ~np.isnan(py) if ok_na else np.zeros(r.shape, bool)
            diff = float(np.max(np.abs(py[both] - r[both]))) if both.any() else np.inf
            ok = ok_names and ok_na and diff <= ATOL
            failures += not ok
            compared += int(both.sum())
            worst = max(worst, diff)
            print(f"{'ok  ' if ok else 'FAIL'} {dataset:17s} {covariate:17s} lag 1-{nlag}: "
                  f"{r.shape[0]} rows x {r.shape[1]} columns, "
                  f"{int(np.isnan(r).any(axis=1).sum())} rows missing in both, max |diff| {diff:.1e}")
    print(f"CHAP-EWARS cross-bases: {compared} values compared with R dlnm 2.4.10, "
          f"max |diff| {worst:.1e}, {failures} failures")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
