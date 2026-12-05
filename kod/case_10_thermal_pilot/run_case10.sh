#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# run_case10.sh -- one run of the thermal pilot (case_10) in WSL, ~/of_runs/case_10_thermal_pilot/<name>;
# logs and final fields are copied back to kod/case_10_thermal_pilot/runs/<name>.
# Usage:
#   bash run_case10.sh macro <name> <level> <sigma> <Vpp> <hBot>
#   bash run_case10.sh micro <name> <level> <sigma> <Vpp>
source /opt/openfoam14/etc/bashrc
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
SRC="$KOD/case_10_thermal_pilot"
BASE=~/of_runs/case_10_thermal_pilot
mkdir -p $BASE
cp "$SRC"/params_case10.py "$SRC"/setup_case10_macro.py "$SRC"/setup_case10_micro.py "$SRC"/profiles_case08.npz $BASE/
cp "$SRC"/../case_08_zhang2018/setup_case08.py $BASE/
mode=$1; name=$2; shift 2
c=$BASE/$name
rm -rf $c; mkdir -p $c/0
if [ "$mode" = macro ]; then
  python3 $BASE/setup_case10_macro.py $c "$@" > $c/log.setup 2>&1
  solver=electroThermalCHTFoam
else
  python3 $BASE/setup_case10_micro.py $c "$@" > $c/log.setup 2>&1
  solver=electroThermalDEPFoam_v2
fi
(cd $c && blockMesh > log.blockMesh 2>&1 && checkMesh > log.checkMesh 2>&1; \
  foamPostProcess -func writeCellCentres -time 0 > log.centres 2>&1; \
  foamPostProcess -func writeCellVolumes -time 0 > log.volumes 2>&1)
start=$(date +%s)
(cd $c && /usr/bin/time -v timeout 1800 $solver > log.run 2> log.time)
echo "exit $? wall $(( $(date +%s) - start )) s" > $c/log.walltime
last=$(cd $c && foamListTimes -latestTime 2>/dev/null | tail -1)
out="$SRC/runs/$name"; rm -rf "$out"; mkdir -p "$out/0" "$out/final"
cp $c/log.* $c/case_params.json "$out"/ 2>/dev/null
cp $c/cells.npy "$out"/ 2>/dev/null
cp -r $c/system $c/constant "$out"/; rm -rf "$out/constant/polyMesh"
cp $c/0/C $c/0/V $c/0/Vc $c/0/E2 $c/0/fluidIndicator "$out/0/" 2>/dev/null
[ -n "$last" ] && cp $c/$last/* "$out/final/" 2>/dev/null && echo "$last" > "$out/final/TIME"
echo "== $name: $(cat $c/log.walltime), latest time $last"
grep -iE "FOAM FATAL" -A5 $c/log.run | head -8
grep -E "Mesh OK|cells:" $c/log.checkMesh | head -3
grep -E "Maximum resident" $c/log.time
tail -4 $c/log.run
