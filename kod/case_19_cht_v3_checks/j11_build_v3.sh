#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# j11_build_v3.sh -- builds electroThermalCHTFoam_v3 in WSL from kod/solver_electroThermalCHT_v3.
source /opt/openfoam14/etc/bashrc
K="$KOD"
B=~/of_solvers/electroThermalCHTFoam_v3
rm -rf $B; mkdir -p $B; cp -r "$K"/solver_electroThermalCHT_v3/* $B/
cd $B && wmake 2>&1 | tail -15
ls -la $FOAM_USER_APPBIN/electroThermalCHTFoam_v3
