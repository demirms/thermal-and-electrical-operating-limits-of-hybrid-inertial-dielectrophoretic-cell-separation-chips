#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# run_case07.sh -- builds and runs the 2D electric cross-section of the tilted electrode pair
# of Dalili et al. (2020) with electroThermalDEPFoam_v2 (isothermal, no flow) in WSL
# (~/of_runs/case_07_dalili2020/<name>) and copies logs, cell centres and the final
# phiE, E, E2, gradE2, gradE2Alt back to kod/case_07_dalili2020/runs/<name>.
# Usage: bash run_case07.sh "<name> <h_um> <M1|M2|M3>" ["..."]
source /opt/openfoam14/etc/bashrc
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
SRC="$KOD/case_07_dalili2020"
BASE=~/of_runs/case_07_dalili2020
mkdir -p $BASE
cp "$SRC"/setup_case07.py $BASE/
for spec in "$@"; do
  set -- $spec
  name=$1; h=$2; level=$3
  c=$BASE/$name
  rm -rf $c; mkdir -p $c/0
  python3 $BASE/setup_case07.py mesh $c $h $level > $c/log.setup 2>&1
  (cd $c && blockMesh > log.blockMesh 2>&1 && checkMesh > log.checkMesh 2>&1 \
     && foamPostProcess -func writeCellCentres -time 0 > log.centres 2>&1)
  python3 $BASE/setup_case07.py fields $c >> $c/log.setup 2>&1
  start=$(date +%s)
  (cd $c && timeout 840 electroThermalDEPFoam_v2 > log.run 2>&1)
  echo "v2 wall $(( $(date +%s) - start )) s" > $c/log.walltime
  last=$(cd $c && foamListTimes -latestTime 2>/dev/null | tail -1)
  out="$SRC/runs/$name"; rm -rf "$out"; mkdir -p "$out/0" "$out/final"
  cp $c/log.* $c/case_params.json "$out"/ 2>/dev/null
  cp -r $c/system "$out"/
  cp $c/constant/polyMesh/boundary "$out"/ 2>/dev/null
  cp $c/0/C "$out/0/" 2>/dev/null
  [ -n "$last" ] && for f in phiE E E2 gradE2 gradE2Alt T; do cp $c/$last/$f "$out/final/" 2>/dev/null; done
  [ -n "$last" ] && echo "$last" > "$out/final/TIME"
  echo "== $name (h=$h $level): $(cat $c/log.walltime), latest time $last"
  grep -iE "FOAM FATAL|nan" $c/log.run $c/log.blockMesh | head -5
  grep -E "Mesh OK|Failed|cells:|non-orth|skewness" $c/log.checkMesh | head -6
  grep -E "Solving for phiE" $c/log.run | tail -2
done
