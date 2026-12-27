#!/usr/bin/env bash
# Runs a command and stops it (with everything it started) as soon as the owner's game starts. Ends when the command ends.
#   bash engine/tools/unless_gaming.sh LOGFILE command args...        exit 75: a game is running or started; run it again later
# GAME can be set for a test.
game=${GAME:-cs2.exe}; log=$1; shift
playing() { tasklist //FI "IMAGENAME eq $game" //NH 2>/dev/null | grep -qi "$game"; }
if playing; then echo "$game is running, not started"; exit 75; fi
"$@" >> "$log" 2>&1 &
child=$!; win=$(cat /proc/$child/winpid)
while kill -0 $child 2>/dev/null; do
  if playing; then
    taskkill //PID "$win" //T //F > /dev/null 2>&1
    echo "$(date '+%Y-%m-%d %H:%M:%S') $game started, stopped" | tee -a "$log"; exit 75
  fi
  sleep 10
done
wait $child; code=$?; tail -2 "$log" | cut -c1-200; echo "exit $code"; exit $code
