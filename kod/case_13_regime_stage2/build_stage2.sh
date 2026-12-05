#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# build_stage2.sh -- rebuilds electroThermalCHTFoam_v2 (outer-face Robin fix) in WSL (~/of_src).
source /opt/openfoam14/etc/bashrc
K="$KOD"
s=solver_electroThermalCHT_v2
rm -rf ~/of_src/$s; mkdir -p ~/of_src/$s
cp -r "$K/$s"/* ~/of_src/$s/
(cd ~/of_src/$s && rm -rf Make/linux64* && wmake 2>&1 | grep -iE "error|warning|->" | head -30)
ls -la $FOAM_USER_APPBIN/electroThermalCHTFoam_v2
