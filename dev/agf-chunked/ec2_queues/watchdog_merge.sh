#!/usr/bin/env bash
# Stop the box when run_merge.sh's tmux session ("merge") has ended, or at a
# 7 h deadline. Keys only on that session (see unattended-runs-failure-modes.md).
deadline=$(( $(date +%s) + 7*3600 ))
sleep 60
while tmux has-session -t merge 2>/dev/null && [ $(date +%s) -lt $deadline ]; do sleep 60; done
echo "merge ended or deadline reached $(date)"; sleep 600
sudo shutdown -h now
