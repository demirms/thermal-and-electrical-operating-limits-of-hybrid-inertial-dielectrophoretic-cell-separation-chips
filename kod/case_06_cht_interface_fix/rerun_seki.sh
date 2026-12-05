#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# rerun_seki.sh -- re-runs the quoted case_02b (Seki & Tada 2024) CHT runs with the corrected
# electroThermalCHTFoam; setups unchanged (same arguments as run_batch1/2/3.sh and the
# paper-h M1 run). The old results are kept in case_02b_seki2024_cht/runs_eski_kf/.
# Usage: bash rerun_seki.sh M1   (ten M1 runs)   |   bash rerun_seki.sh M2   (M2 paper-h run)
C="$KOD/case_02b_seki2024_cht"
S="$C/run_case02b.sh"
[ -f ~/of_runs/case_02b/elec_d05/0/E2 ] || ls ~/of_runs/case_02b/elec_d05
run() { rm -rf "$C/runs/$2"; bash "$S" "$@"; grep -A2 "kappaf: min" ~/of_runs/case_02b/$2/log.run; }
if [ "$1" = M1 ]; then
run cht M1_s1e-2_Q10      M1 0.01 10 elec_d05
run cht M1_s4e-2_Q5       M1 0.04 5  elec_d05
run cht M1_h60_s1e-2_Q10  M1 0.01 10 elec_d05 60
run cht M1_h60_s1e-2_Q5   M1 0.01 5  elec_d05 60
run cht HP_low_s1e-2_Q10  M1 0.01 10 elec_d05 0 34.79 26.48
run cht HP_low_s1e-2_Q5   M1 0.01 5  elec_d05 0 34.79 26.48
run cht HP_nom_s1e-2_Q10  M1 0.01 10 elec_d05 0 27.54 35.98
run cht HP_nom_s1e-2_Q5   M1 0.01 5  elec_d05 0 27.54 35.98
run cht HP_high_s1e-2_Q10 M1 0.01 10 elec_d05 0 12.59 1224
run cht HP_high_s1e-2_Q5  M1 0.01 5  elec_d05 0 12.59 1224
elif [ "$1" = M2 ]; then
run cht M2_s1e-2_Q10      M2 0.01 10 elec_d05
fi
