#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# j23_run.sh -- runs, one at a time, in WSL ~/of_runs/case_20_j23/<name>; logs, parameters and final fields are
# copied back to kod/case_20_q600_checks/runs/<name> (same layout as case_13 runs, so post_stage2_macro.run works).
# Usage: bash j23_run.sh <name> <level> <sigma> <Vpp> <hBot> <Q> <Le_mm> <model> <alpha> <off|fix|fixfull> <dTamb>
source /opt/openfoam14/etc/bashrc
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
K="$KOD"
SRC="$K/case_20_q600_checks"
BASE=~/of_runs/case_20_j23
mkdir -p $BASE
cp "$K"/case_10_thermal_pilot/params_case10.py "$K"/case_10_thermal_pilot/setup_case10_macro.py \
   "$K"/case_10_thermal_pilot/profiles_case08.npz "$K"/case_13_regime_stage2/setup_stage2_macro.py \
   "$SRC"/j11_setup_v3.py $BASE/
name=$1; shift
c=$BASE/$name
rm -rf $c; mkdir -p $c/0
python3 $BASE/j11_setup_v3.py $c "$@" > $c/log.setup 2>&1 || { echo "setup failed"; tail $c/log.setup; exit 1; }
(cd $c && blockMesh > log.blockMesh 2>&1 && checkMesh > log.checkMesh 2>&1; \
  foamPostProcess -func writeCellCentres -time 0 > log.centres 2>&1; \
  foamPostProcess -func writeCellVolumes -time 0 > log.volumes 2>&1)
start=$(date +%s)
(cd $c && /usr/bin/time -v timeout 2400 electroThermalCHTFoam_v3 > log.run 2> log.time)
echo "exit $? wall $(( $(date +%s) - start )) s" > $c/log.walltime
last=$(cd $c && foamListTimes -latestTime 2>/dev/null | tail -1)
out="$SRC/runs/$name"; rm -rf "$out"; mkdir -p "$out/0" "$out/final"
cp $c/log.* $c/case_params.json $c/cells.npy "$out"/ 2>/dev/null
cp -r $c/system $c/constant "$out"/; rm -rf "$out/constant/polyMesh"
cp $c/0/C $c/0/V $c/0/capIndicator "$out/0/" 2>/dev/null
[ -n "$last" ] && cp $c/$last/* "$out/final/" 2>/dev/null && echo "$last" > "$out/final/TIME"
rm -rf $c
echo "== $name: $(cat "$out"/log.walltime), latest $last, $(grep -E 'Maximum resident' "$out"/log.time | awk '{print $NF" kB"}'), $(grep -c 'FOAM FATAL' "$out"/log.run) fatal, $(grep -m1 'v3 cap' "$out"/log.run)"
grep "Converged" "$out"/log.run | tail -1
