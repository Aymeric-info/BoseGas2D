#!/bin/bash
# Run the jobs of a study one at a time, with a light load on the machine.
#
#   bash notebooks/queue.sh <study> < jobs.txt      # one line of jobs.txt = the arguments of one run
#   printf 'chi 2.0 1 2 16 24 32\nclimb 2.0 2 2 32\n' | bash notebooks/queue.sh cylinder
#
# A job starts only when at most one other Julia process is running, and uses BLAS_THREADS threads
# (3 by default). Output goes to runs/logs/<study>_q_<arguments>.log, progress to runs/logs/queue_notes.txt.
study=${1:?usage: queue.sh <study> < jobs}
cd "$(dirname "$0")/.." || exit 1
mkdir -p runs/logs
count() { powershell -NoProfile -Command '(Get-Process julia -ErrorAction SilentlyContinue).Count' 2>/dev/null | tr -d '\r' || pgrep -c julia; }
while IFS= read -r job; do
  [ -z "$job" ] && continue
  until [ "$(count)" -le 1 ]; do sleep 30; done
  echo "$(date +%H:%M:%S) start: $study $job" >> runs/logs/queue_notes.txt
  # shellcheck disable=SC2086
  BLAS_THREADS=${BLAS_THREADS:-3} julia --project=notebooks --startup-file=no "notebooks/$study/runs.jl" $job \
    > "runs/logs/${study}_q_$(echo "$job" | tr ' .' '__').log" 2>&1
  echo "$(date +%H:%M:%S) done:  $study $job" >> runs/logs/queue_notes.txt
done
echo "$(date +%H:%M:%S) queue finished" >> runs/logs/queue_notes.txt
