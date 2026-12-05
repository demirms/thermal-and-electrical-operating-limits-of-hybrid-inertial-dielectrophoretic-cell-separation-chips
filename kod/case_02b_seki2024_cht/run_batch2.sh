#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# Batch 2 of case_02b (serial): mesh-independence check on mesh M2 (~277k cells)
# for the stated-h case only (sigma = 1e-2 S/m, Q = 10 mL/h).
S="$KOD/case_02b_seki2024_cht/run_case02b.sh"
bash "$S" cht M2_s1e-2_Q10 M2 0.01 10 elec_d05
