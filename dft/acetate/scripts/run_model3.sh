#!/bin/bash
# Model 3, 2 ns per window, for the water models named. Resumes from saved states; commits and pushes after each one.
# Run it in ONE place only.
#   bash run_model3.sh OpenCL 8 tip3p spce       graphics chip, 8 processes
#   bash run_model3.sh CPU 18 tip3p              processor
set -eo pipefail
cd "$(dirname "$0")"
PLATFORM=$1; PROCESSES=$2; shift 2
export PYTHONDONTWRITEBYTECODE=1 OPENMM_CPU_THREADS=1     # one thread per process, also in the steering force
AWAKE=$(command -v caffeinate >/dev/null && echo "caffeinate -ims" || true)     # Mac: no sleep while this runs
R=../models/explicit_md
for w in "$@"; do
  $AWAKE python -u md_binding.py --root $R --water $w --ns 2 --platform "$PLATFORM" --processes "$PROCESSES" 2>&1 | tee -a $R/outputs/run.log
  git add $R
  git diff --cached --quiet || git commit -q -m "Model 3: $w, 2 ns per window ($PLATFORM)" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
  git push -q origin HEAD || echo "PUSH FAILED: results are committed here, push them later"
done
