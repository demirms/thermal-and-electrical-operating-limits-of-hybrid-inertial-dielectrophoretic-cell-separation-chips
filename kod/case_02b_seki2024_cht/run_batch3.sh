#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# Batch 3 of case_02b (serial): heat-path model.
# Face-specific constant h from heat_path_fin_model.py (dx = 0.25 mm), three
# scenarios of the uncertainty band, sigma = 1e-2 S/m, Q = 10 and 5 mL/h, mesh M1.
S="$KOD/case_02b_seki2024_cht/run_case02b.sh"
#                 name                 mesh sigma Q  elec   hFixed hTop  hBot
bash "$S" cht HP_low_s1e-2_Q10     M1 0.01 10 elec_d05 0 34.79 26.48
bash "$S" cht HP_low_s1e-2_Q5      M1 0.01 5  elec_d05 0 34.79 26.48
bash "$S" cht HP_nom_s1e-2_Q10     M1 0.01 10 elec_d05 0 27.54 35.98
bash "$S" cht HP_nom_s1e-2_Q5      M1 0.01 5  elec_d05 0 27.54 35.98
bash "$S" cht HP_high_s1e-2_Q10    M1 0.01 10 elec_d05 0 12.59 1224
bash "$S" cht HP_high_s1e-2_Q5     M1 0.01 5  elec_d05 0 12.59 1224
