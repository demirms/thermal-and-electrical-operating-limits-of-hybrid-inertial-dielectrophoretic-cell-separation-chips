#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# Build electroThermalDEPFoam_v2 in WSL: copies the source to ~/of_src and runs wmake.
source /opt/openfoam14/etc/bashrc
SRC="$KOD/solver_electroThermalDEP_v2"
mkdir -p ~/of_src/solver_electroThermalDEP_v2
cp -r "$SRC"/*.C "$SRC"/*.H "$SRC"/Make ~/of_src/solver_electroThermalDEP_v2/
cd ~/of_src/solver_electroThermalDEP_v2 && rm -rf Make/linux64* && wmake 2>&1 | tail -30
ls -la $FOAM_USER_APPBIN
