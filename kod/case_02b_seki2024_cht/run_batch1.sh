#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# Batch 1 of case_02b (serial): stated natural-convection h (faithful) and
# constant h = 60 W/m2K sensitivity runs. Batch stopped after the first three
# runs (M1_s4e-2_Q5, M1_h60_s1e-2_Q10, M1_h60_s1e-2_Q5); the rest were not run.
S="$KOD/case_02b_seki2024_cht/run_case02b.sh"
bash "$S" cht M1_s4e-2_Q5  M1 0.04 5 elec_d05
bash "$S" cht M1_h60_s1e-2_Q10 M1 0.01 10 elec_d05 60
bash "$S" cht M1_h60_s1e-2_Q5  M1 0.01 5  elec_d05 60
bash "$S" cht M1_h60_s1e-2_Q20 M1 0.01 20 elec_d05 60
bash "$S" cht M1_h60_s1e-1_Q10 M1 0.1 10 elec_d05 60
bash "$S" cht M1_h60_s10m1.5_Q10 M1 0.0316227766 10 elec_d05 60
bash "$S" cht M1_h60_s4e-2_Q5  M1 0.04 5 elec_d05 60
