#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# copy_vc_blockD.sh -- copies the cell-volume field 0/Vc (OpenFOAM 14 name) of every block-D run from the WSL
# case folders back to kod/case_14_regime_stage2b/runs/<name>/0/ (run_stage2b.sh copied only 0/V, which
# OpenFOAM 14 does not write). File copy only, no computation.
S="$KOD/case_14_regime_stage2b/runs"
for d in ~/of_runs/case_14_regime_stage2b/D_*; do
  n=$(basename "$d")
  [ -d "$S/$n/0" ] && cp "$d/0/Vc" "$S/$n/0/" && echo "ok $n"
done
