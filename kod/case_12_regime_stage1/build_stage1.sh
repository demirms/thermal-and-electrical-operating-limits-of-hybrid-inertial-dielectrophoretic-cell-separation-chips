#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# build_stage1.sh -- builds electroThermalDEPFoam_v3 and electroThermalCHTFoam_v2 in WSL (~/of_src).
source /opt/openfoam14/etc/bashrc
K="$KOD"
for s in solver_electroThermalDEP_v3 solver_electroThermalCHT_v2; do
  rm -rf ~/of_src/$s; mkdir -p ~/of_src/$s
  cp -r "$K/$s"/* ~/of_src/$s/
  (cd ~/of_src/$s && rm -rf Make/linux64* && wmake 2>&1 | grep -iE "error|warning|^g\+\+|->" | head -30)
done
ls -la $FOAM_USER_APPBIN
