#!/usr/bin/env bash
# Stop the docking run that this task started: the process id in logs/run_docking.pid and all of its descendants (found by parent-child ids).
# No pattern-based killing: only process ids that belong to the tree of the recorded pid are signalled.
set -u
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
main="$(cat "$ROOT/logs/run_docking.pid")"
snap="$ROOT/logs/ps_snapshot.txt"
ps -axo pid=,ppid= > "$snap"
all="$main"
frontier="$main"
while [ -n "$frontier" ]; do
  next=""
  for f in $frontier; do
    kids="$(awk -v m="$f" '$2==m {print $1}' "$snap")"
    next="$next $kids"
  done
  frontier="$(echo $next | xargs)"
  all="$all $frontier"
done
echo "stopping process ids: $all"
kill $all 2>/dev/null
sleep 2
# a second pass catches Vina processes that were started between the first scan and the kill
ps -axo pid=,ppid= > "$snap"
for p in $all; do
  for k in $(awk -v m="$p" '$2==m {print $1}' "$snap"); do kill "$k" 2>/dev/null; done
done
sleep 1
for p in $all; do ps -p "$p" > /dev/null 2>&1 && echo "still alive: $p"; done
echo "done"
