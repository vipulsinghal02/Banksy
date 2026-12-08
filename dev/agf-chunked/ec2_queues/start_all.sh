#!/usr/bin/env bash
# Start the 2M run, then Joseph's comparison, in one tmux session "r2M",
# and the watchdog that stops the box when that session ends.
tmux new -d -s r2M "bash ~/runs/run_2M.sh > ~/runs/r2M.log 2>&1; bash ~/runs/run_joseph.sh > ~/runs/joseph.log 2>&1"
tmux new -d -s watchdog "bash ~/runs/watchdog_2M.sh > ~/runs/watchdog_2M.log 2>&1"
tmux ls
