#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# j21_m2_continue.sh -- continue D_P2_48_full_M2 from its written 4000 time to residualControl convergence.
# Original WSL case is only read (copied); results go to kod/case_20_q600_checks/runs/D_P2_48_full_M2c
source /opt/openfoam14/etc/bashrc
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
K="$KOD"
SRC="$K/case_14_regime_stage2b/runs/D_P2_48_full_M2"
ORIG=~/of_runs/case_14_regime_stage2b/D_P2_48_full_M2
BASE=~/of_runs/case_20_j21
TOUT=${TOUT:-2400}
name=D_P2_48_full_M2c
c=$BASE/$name
[ -d $ORIG/4000 ] || { echo "no 4000 in original"; exit 2; }
mkdir -p $BASE; rm -rf $c; cp -r $ORIG $c
cd $c
sed -i 's/^startFrom startTime; startTime 0;/startFrom latestTime; startTime 0;/; s/writeInterval 1000/writeInterval 500/; s/endTime 20000/endTime 20000/' system/controlDict
grep -E "startFrom|application" system/controlDict
start=$(date +%s)
/usr/bin/time -v timeout $TOUT electroThermalDEPFoam_v3 > log.run 2> log.time
echo "exit $? wall $(( $(date +%s) - start )) s" > log.walltime
last=$(foamListTimes -latestTime 2>/dev/null | tail -1)
out="$K/case_20_q600_checks/runs/$name"; rm -rf "$out"; mkdir -p "$out/0" "$out/final"
cp log.* case_params.json cells.npy "$out"/ 2>/dev/null
cp -r system constant "$out"/; rm -rf "$out/constant/polyMesh"
cp "$SRC"/0/* "$out/0/" 2>/dev/null
[ -n "$last" ] && cp $last/* "$out/final/" 2>/dev/null && echo "$last" > "$out/final/TIME"
echo "== $name: $(cat log.walltime), latest time $last"
grep -E "converged in" log.run | tail -1
grep -E "Maximum resident" log.time
tail -4 log.run
