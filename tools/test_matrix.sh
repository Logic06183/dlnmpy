#!/usr/bin/env bash
# Run the default test suite in fresh virtual environments, one per Python
# version, plus one at the minimum versions that pyproject.toml declares and
# one with the core dependencies only. Written because GitHub Actions does not
# run for this repository at present; the log stands in for the CI matrix.
#
# Needs uv (https://docs.astral.sh/uv/). Usage, from the repository root:
#   bash tools/test_matrix.sh > docs/test-matrix.log 2>&1
#   ONLY="minimum" bash tools/test_matrix.sh     # one leg
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$ROOT"

echo "dlnmpy test matrix, $(date -u +%Y-%m-%dT%H:%MZ)"
echo "commit $(git rev-parse --short HEAD)$(git diff --quiet || echo ' (uncommitted changes)')"
echo "host $(uname -srm)"
echo

run() {  # name python pip-args... ; then the pytest arguments in PYTEST
  local name="$1" py="$2"; shift 2
  # ONLY="minimum core-only" runs just those legs
  if [ -n "${ONLY:-}" ] && [[ " $ONLY " != *" $name "* ]]; then return; fi
  local env="$WORK/$name"
  echo "=== $name"
  uv venv -q -p "$py" "$env"
  uv pip install -q -p "$env/bin/python" "$@" pytest || { echo "install failed"; return; }
  uv pip install -q -p "$env/bin/python" --no-deps -e "$ROOT"
  "$env/bin/python" -c 'import sys, numpy, scipy, pandas, dlnmpy
mods = []
for m in ("statsmodels", "matplotlib", "mixmetapy"):
    try:
        mods.append(f"{m} {__import__(m).__version__}")
    except ImportError:
        mods.append(f"{m} absent")
print(f"Python {sys.version.split()[0]}, numpy {numpy.__version__}, scipy {scipy.__version__}, "
      f"pandas {pandas.__version__}, " + ", ".join(mods) + f", dlnmpy {dlnmpy.__version__}")'
  (cd "$ROOT" && "$env/bin/python" -m pytest -q -p no:cacheprovider $PYTEST 2>&1 | tail -n 1)
  echo
}

PYTEST=""
for v in 3.9 3.10 3.11 3.12 3.13; do
  run "py$v" "$v" "numpy" "scipy" "pandas" "statsmodels" "matplotlib" "mixmetapy"
done

# the lower bounds in pyproject.toml, with the oldest Python they support
run "minimum" 3.9 "numpy==1.22.*" "scipy==1.8.*" "pandas==1.4.*" "statsmodels==0.13.*" \
    "matplotlib==3.6.*" "mixmetapy==0.1.0" "patsy<1"

# core only: statsmodels, matplotlib and mixmetapy are optional
PYTEST="tests/test_basis.py tests/test_crossbasis.py tests/test_predict.py tests/test_attribution.py tests/test_twostage.py"
run "core-only" 3.12 "numpy" "scipy" "pandas"
