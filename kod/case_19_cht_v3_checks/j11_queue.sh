#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# j11_queue.sh -- runs the run list file (one line per run: name and j11_run.sh arguments) sequentially.
# Usage: bash j11_queue.sh <listfile>
SRC="$KOD/case_19_cht_v3_checks"
while read -r line; do
  [ -z "$line" ] && continue; [[ "$line" =~ ^# ]] && continue
  if [ -f "$SRC/runs/$(echo $line | awk '{print $1}')/final/TIME" ]; then echo "skip $line"; continue; fi
  bash "$SRC/j11_run.sh" $line
done < "$1"
