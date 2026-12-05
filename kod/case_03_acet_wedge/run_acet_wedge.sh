#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# run_acet_wedge.sh -- builds and runs ACET wedge verification cases in WSL
# (~/of_runs/case_03_acet_wedge/<name>), serially, and copies logs/results back.
# Usage: bash run_acet_wedge.sh "<name> <Ntheta> <Nr> <V> [exactInit]" ["<name> ..."]
source /opt/openfoam14/etc/bashrc
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
SRC="$KOD/case_03_acet_wedge"
BASE=~/of_runs/case_03_acet_wedge
mkdir -p $BASE
cp "$SRC"/*.py $BASE/
bash "$SRC/../solver_electroThermalDEP_v2/build_v2.sh" | grep -E "rror|_v2$"
for spec in "$@"; do
  set -- $spec
  name=$1; nth=$2; nr=$3; V=$4; init=$5
  c=$BASE/$name
  rm -rf $c; mkdir -p $c/0
  python3 $BASE/setup_acet_wedge.py mesh $c $nth $nr $V
  (cd $c && blockMesh > log.blockMesh 2>&1 && checkMesh > log.checkMesh 2>&1 \
     && foamPostProcess -func writeCellCentres -time 0 > log.centres 2>&1 \
     && foamPostProcess -func writeCellVolumes -time 0 > log.volumes 2>&1)
  python3 $BASE/setup_acet_wedge.py fields $c $V $init
  start=$(date +%s)
  (cd $c && timeout 840 electroThermalDEPFoam_v2 > log.run 2>&1)
  echo "exit $? wall $(( $(date +%s) - start )) s" > $c/log.walltime
  last=$(cd $c && foamListTimes -latestTime 2>/dev/null | tail -1)
  python3 $BASE/post_acet_wedge.py $c $last > $c/log.post 2>&1
  out="$SRC/runs/$name"; mkdir -p "$out"
  cp $c/log.* $c/errors.json $c/profile.csv $c/case_params.json "$out"/ 2>/dev/null
  cp -r $c/system "$out"/
  echo "== $name: $(cat $c/log.walltime), latest time $last"
  grep -E '"(eT|eU_L2|eU_L2_core|eQ|egradE2_core|egradE2Alt_core)"' $c/errors.json
done
