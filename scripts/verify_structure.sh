#!/usr/bin/env bash
# Run scientific, component and pipeline checks using existing local environments.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p .work/tmp
export TMPDIR="$PWD/.work/tmp"
"${PYTHON:-python}" -m unittest discover -s tests/local -v
scripts/run_nf_test.sh "$@"
