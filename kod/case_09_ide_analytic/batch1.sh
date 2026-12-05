#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# batch1.sh -- three mesh levels of the IDE unit cell (w = g = 20 um, h = 60 um)
bash "$KOD/case_09_ide_analytic/run_case09.sh" "scM1 1" "scM2 2" "scM4 4"
