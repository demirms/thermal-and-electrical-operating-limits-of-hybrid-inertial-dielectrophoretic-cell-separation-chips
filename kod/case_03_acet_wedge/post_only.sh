#!/bin/bash
KOD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"  # repository kod/ folder (portable)
# post_only.sh -- re-runs post_acet_wedge.py on existing WSL runs and copies results back
# Usage: bash post_only.sh <name> [<name> ...]
source /opt/openfoam14/etc/bashrc
SRC="$KOD/case_03_acet_wedge"
BASE=~/of_runs/case_03_acet_wedge; cp "$SRC"/*.py $BASE/
for name in "$@"; do c=$BASE/$name; last=$(cd $c && foamListTimes -latestTime | tail -1)
  python3 $BASE/post_acet_wedge.py $c $last > $c/log.post 2>&1; tail -3 $c/log.post
  cp $c/log.* $c/errors.json $c/profile.csv "$SRC/runs/$name/"; cat $c/errors.json; done
