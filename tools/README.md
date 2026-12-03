# tools

Scripts that produce or check the R side of the comparisons, and the test log. Run from the repository root.

- `make_fixtures.R` and `make_fixtures_{attr,meta,pen,qaic}.R`: run dlnm, mgcv, mixmeta, survival and the published `attrdl.R` and `findmin.R` on the vignette examples and write the unit fixtures to `tests/fixtures/` (`Rscript tools/make_fixtures.R`). See `docs/porting-guide.md` for the file formats.
- `side_by_side.R` and `side_by_side.py`: five complete analyses in both languages. The R results are stored in `tests/side_by_side/`, so `python tools/side_by_side.py` runs without R.
- `reproduce_*.R`: the R side of the six published reproductions. Each runs the authors' code from a pinned commit and writes `tests/reference/*.json`, which the scripts in `examples/` compare against.
- `test_matrix.sh`: the test suite in fresh environments for Python 3.9 to 3.13, at the minimum versions in `pyproject.toml`, and with the core dependencies only (`bash tools/test_matrix.sh > docs/test-matrix.log 2>&1`).
- `api_coverage.py`: which public functions the independent checks call.
- `check_dois.py`: checks the DOIs in `paper/references.bib`.
