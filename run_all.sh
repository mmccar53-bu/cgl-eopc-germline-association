#!/usr/bin/env bash
# Runs the three steps in order:  ./run_all.sh VCF PHENOTYPES
# Stops at the first error so later steps never use incomplete results
set -euo pipefail
VCF=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
PHENO=$(cd "$(dirname "$2")" && pwd)/$(basename "$2")
cd "$(dirname "$0")"
mkdir -p work results
Rscript scripts/01_quality_control.R "$VCF" "$PHENO"
Rscript scripts/02_association.R
Rscript scripts/03_figure.R
