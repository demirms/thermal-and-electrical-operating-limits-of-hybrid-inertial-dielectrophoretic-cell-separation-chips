#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# batch2.sh -- mesh study at h = 25 um (M2, M3) and the other channel heights on M1
bash "$KOD/case_07_dalili2020/run_case07.sh" "h25_M2 25 M2" "h25_M3 25 M3" "h40_M1 40 M1" "h60_M1 60 M1" "h75_M1 75 M1"
