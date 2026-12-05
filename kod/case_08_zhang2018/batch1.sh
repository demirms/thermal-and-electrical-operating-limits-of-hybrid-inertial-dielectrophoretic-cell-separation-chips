#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# batch1.sh -- the three mesh levels of the IDE unit cell used
bash "$KOD/case_08_zhang2018/run_case08.sh" "ideM1 1" "ideM2 2" "ideM4 4"
