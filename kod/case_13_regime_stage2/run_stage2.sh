#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# run_stage2.sh -- one stage-2 run in WSL ~/of_runs/case_13_regime_stage2/<name>;
# logs, parameters and final fields are copied back to kod/case_13_regime_stage2/runs/<name>.
# Usage: bash run_stage2.sh <name> <solver> <setupScript.py> [setup args...]
#   (the setup script is called as: python3 <script> <caseDir> [args...])
source /opt/openfoam14/etc/bashrc
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
K="$KOD"
SRC="$K/case_13_regime_stage2"
BASE=~/of_runs/case_13_regime_stage2
mkdir -p $BASE
cp "$K"/case_12_regime_stage1/setup_g2_adiabatic.py "$K"/case_12_regime_stage1/setup_delrosal.py "$K"/case_10_thermal_pilot/params_case10.py "$K"/case_10_thermal_pilot/setup_case10_macro.py \
   "$K"/case_10_thermal_pilot/setup_case10_micro.py "$K"/case_10_thermal_pilot/profiles_case08.npz \
   "$K"/case_08_zhang2018/setup_case08.py "$SRC"/*.py $BASE/
name=$1; solver=$2; script=$3; shift 3
c=$BASE/$name
rm -rf $c; mkdir -p $c/0
python3 $BASE/$script $c "$@" > $c/log.setup 2>&1 || { echo "setup failed"; tail $c/log.setup; exit 1; }
[ -f $c/extraProps ] && cat $c/extraProps >> $c/constant/$(cat $c/extraPropsFile)
(cd $c && blockMesh > log.blockMesh 2>&1 && checkMesh > log.checkMesh 2>&1; \
  foamPostProcess -func writeCellCentres -time 0 > log.centres 2>&1; \
  foamPostProcess -func writeCellVolumes -time 0 > log.volumes 2>&1)
start=$(date +%s)
(cd $c && /usr/bin/time -v timeout 900 $solver > log.run 2> log.time)
echo "exit $? wall $(( $(date +%s) - start )) s" > $c/log.walltime
last=$(cd $c && foamListTimes -latestTime 2>/dev/null | tail -1)
out="$SRC/runs/$name"; rm -rf "$out"; mkdir -p "$out/0" "$out/final"
cp $c/log.* $c/case_params.json "$out"/ 2>/dev/null
cp $c/cells.npy "$out"/ 2>/dev/null
cp -r $c/system $c/constant "$out"/; rm -rf "$out/constant/polyMesh"
cp $c/0/C $c/0/V $c/0/E2 $c/0/fluidIndicator $c/0/kLocal "$out/0/" 2>/dev/null
[ -n "$last" ] && cp $c/$last/* "$out/final/" 2>/dev/null && echo "$last" > "$out/final/TIME"
echo "== $name: $(cat $c/log.walltime), latest time $last"
grep -iE "FOAM FATAL" -A5 $c/log.run | head -8
grep -E "Mesh OK|cells:" $c/log.checkMesh | head -3
grep -E "Maximum resident" $c/log.time
tail -6 $c/log.run
