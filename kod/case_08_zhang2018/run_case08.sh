#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# run_case08.sh -- runs the Zhang (2018) IDE unit-cell electric cases serially in WSL
# (~/of_runs/case_08_zhang2018/<name>) and copies logs and final fields back to
# kod/case_08_zhang2018/runs/<name>.  Usage: bash run_case08.sh "<name> <level>" ["..."]
source /opt/openfoam14/etc/bashrc
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
SRC="$KOD/case_08_zhang2018"
BASE=~/of_runs/case_08_zhang2018
mkdir -p $BASE
cp "$SRC"/setup_case08.py $BASE/
for spec in "$@"; do
  set -- $spec
  name=$1; level=$2
  c=$BASE/$name
  rm -rf $c; mkdir -p $c/0
  python3 $BASE/setup_case08.py mesh $c $level
  (cd $c && blockMesh > log.blockMesh 2>&1 && checkMesh > log.checkMesh 2>&1 \
     && foamPostProcess -func writeCellCentres -time 0 > log.centres 2>&1 \
     && foamPostProcess -func writeCellVolumes -time 0 > log.volumes 2>&1)
  python3 $BASE/setup_case08.py fields $c > $c/log.fields 2>&1
  start=$(date +%s)
  (cd $c && timeout 900 electroThermalDEPFoam_v2 > log.run 2>&1)
  echo "exit $? wall $(( $(date +%s) - start )) s" > $c/log.walltime
  last=$(cd $c && foamListTimes -latestTime 2>/dev/null | tail -1)
  out="$SRC/runs/$name"; rm -rf "$out"; mkdir -p "$out/0" "$out/final"
  cp $c/log.* $c/case_params.json "$out"/ 2>/dev/null
  cp -r $c/system "$out"/
  cp $c/0/C $c/0/Vc "$out/0/" 2>/dev/null
  [ -n "$last" ] && cp $c/$last/* "$out/final/" 2>/dev/null && echo "$last" > "$out/final/TIME"
  echo "== $name: $(cat $c/log.walltime), latest time $last"
  grep -iE "FOAM FATAL" $c/log.run | head -5
  grep -E "Mesh OK|cells:" $c/log.checkMesh | head -3
done
