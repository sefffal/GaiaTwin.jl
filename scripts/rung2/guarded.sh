#!/bin/sh
# Run a command in the background with a memory watchdog: the whole process group is killed when
# its resident memory passes LIMIT_GB (default 12). The notebook containers have a 32 GB limit and
# an out-of-memory kill takes the whole container down.
#   scripts/rung2/guarded.sh <log file> <done sentinel> <command ...>
LOG=$1; DONE=$2; shift 2
LIMIT_KB=$(( ${LIMIT_GB:-12} * 1000000 ))
rm -f "$DONE"
setsid sh -c 'L=$0; D=$1; shift; "$@" > "$L" 2>&1; echo "exit $?" > "$D"' "$LOG" "$DONE" "$@" &
PG=$!
sleep 3
while kill -0 "$PG" 2>/dev/null; do
    KB=$(ps -o rss= -g "$PG" 2>/dev/null | awk '{s += $1} END {print s + 0}')
    if [ "$KB" -gt "$LIMIT_KB" ]; then
        kill -9 -- "-$PG" 2>/dev/null
        echo "KILLED BY MEMORY WATCHDOG at ${KB} kB" >> "$LOG"; echo "killed" > "$DONE"
        break
    fi
    sleep 5
done
