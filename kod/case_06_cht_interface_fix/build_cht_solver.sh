#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# build_cht_solver.sh -- keeps the old electroThermalCHTFoam binary as
# electroThermalCHTFoam_oldkf, copies the corrected source to ~/of_src and rebuilds with wmake.
. /opt/openfoam14/etc/bashrc
SRC="$KOD/solver_electroThermalCHT"
[ -f $FOAM_USER_APPBIN/electroThermalCHTFoam_oldkf ] || cp $FOAM_USER_APPBIN/electroThermalCHTFoam $FOAM_USER_APPBIN/electroThermalCHTFoam_oldkf
cp "$SRC/electroThermalCHTFoam.C" ~/of_src/solver_electroThermalCHT/
cd ~/of_src/solver_electroThermalCHT && wmake 2>&1 | tail -15
ls -la $FOAM_USER_APPBIN
