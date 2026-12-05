#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# batch1.sh -- first test run: h = 25 um, mesh M1
bash "$KOD/case_07_dalili2020/run_case07.sh" "h25_M1 25 M1"
