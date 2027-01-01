#!/usr/bin/env bash
# Lightweight lint for CI: required files, Python syntax, Nextflow lint, shell syntax.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

fail=0
need=(
  main.nf nextflow.config nextflow_schema.json README.md CITATIONS.md LICENSE .gitignore
  conf/base.config conf/modules.config conf/test.config
  workflows/species_id.nf
)
for f in "${need[@]}"; do
  if [[ ! -f "$f" ]]; then
    echo "MISSING: $f"
    fail=1
  fi
done

python3 -m py_compile bin/*.py
python3 bin/test_download_failure_regression.py
python3 bin/test_tygs_advice.py

bash -n bin/setup_databases.sh
bash -n bin/lint_pipeline.sh

if command -v nextflow >/dev/null 2>&1; then
  nextflow lint . || fail=1
else
  echo "nextflow not installed; skipped nextflow lint"
fi

# rMLST database must never be vendored
if find . -iname '*rmlst*' -name '*.fasta' -o -iname '*pubmlst_rmlst*' | grep -v assets/test | grep -q .; then
  echo "ERROR: possible vendored rMLST database files detected"
  fail=1
fi

if [[ "$fail" -ne 0 ]]; then
  echo "Lint failed"
  exit 1
fi
echo "Lint passed"
