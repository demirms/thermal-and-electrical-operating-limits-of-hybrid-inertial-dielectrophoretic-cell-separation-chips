#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# Run driver for case_02b (Seki & Tada 2024 CHT validation) inside WSL.
# Usage:
#   bash run_case02b.sh electric <name> <dx_um>
#   bash run_case02b.sh cht <name> <M1|M2> <sigma> <Q_mLh> <electricName> [hFixed [hTop hBot]]
# Cases are built in ~/of_runs/case_02b/<name> (path without spaces) and the
# logs and results are copied back to kod/case_02b_seki2024_cht/runs/<name>.
set -e
. /opt/openfoam14/etc/bashrc
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
SRC="$KOD/case_02b_seki2024_cht"
BASE=~/of_runs/case_02b
mkdir -p "$BASE"
cp "$SRC/setup_case02b.py" "$BASE/"
mode=$1; name=$2; dir="$BASE/$name"
rm -rf "$dir"
if [ "$mode" = electric ]; then
    python3 "$BASE/setup_case02b.py" electric "$dir" "$3"
    cd "$dir"
    blockMesh > log.blockMesh 2>&1
    foamPostProcess -func writeCellCentres -time 0 > log.cellCentres 2>&1
    /usr/bin/time -v electroThermalDEPFoam > log.run 2> log.time
elif [ "$mode" = cht ]; then
    python3 "$BASE/setup_case02b.py" cht "$dir" "$3" "$4" "$5" "${7:-0}" $8 $9
    cd "$dir"
    blockMesh > log.blockMesh 2>&1
    checkMesh > log.checkMesh 2>&1 || true
    foamPostProcess -func writeCellCentres -time 0 > log.cellCentres 2>&1
    python3 "$BASE/setup_case02b.py" fields "$dir" "$BASE/$6" "$5" > log.fields 2>&1
    /usr/bin/time -v electroThermalCHTFoam > log.run 2> log.time
fi
mkdir -p "$SRC/runs/$name"
cp -r "$dir"/system "$dir"/constant "$dir"/log.* "$SRC/runs/$name/"
rm -rf "$SRC/runs/$name/constant/polyMesh"
last=$(ls -d "$dir"/[0-9]* | sort -V | tail -1)
mkdir -p "$SRC/runs/$name/$(basename "$last")"
cp "$last"/T "$last"/E2 "$last"/qJoule "$SRC/runs/$name/$(basename "$last")/" 2>/dev/null || true
cp "$dir"/0/C "$SRC/runs/$name/C_cellCentres" 2>/dev/null || true
if [ "$mode" = cht ]; then cp "$dir"/0/fluidIndicator "$SRC/runs/$name/"; fi
tail -3 log.run; grep -E "Elapsed|Maximum resident" log.time
