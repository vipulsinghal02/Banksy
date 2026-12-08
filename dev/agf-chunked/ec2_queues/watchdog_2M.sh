#!/usr/bin/env bash
# Stop the box when run_2M.sh's tmux session ("r2M") has ended, or at a 10 h
# deadline. Keys only on that session (see unattended-runs-failure-modes.md).
deadline=$(( $(date +%s) + 10*3600 ))
sleep 60
while tmux has-session -t r2M 2>/dev/null && [ $(date +%s) -lt $deadline ]; do sleep 60; done
echo "r2M ended or deadline reached $(date)"; sleep 600
sudo shutdown -h now
