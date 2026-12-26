#!/bin/bash
# Continue model 3 to the end: 1 ns per window for every water model, then 2 ns. Resumes from the saved states.
# Run it in ONE place only. After each finished calculation the results are committed and pushed.
#   bash run_model3.sh                       CPU, one process per core
#   bash run_model3.sh OpenCL 8              graphics chip, 8 processes
set -eo pipefail
cd "$(dirname "$0")"
PLATFORM=${1:-CPU}
PROCESSES=${2:-$(getconf _NPROCESSORS_ONLN)}
export PYTHONDONTWRITEBYTECODE=1 OPENMM_CPU_THREADS=1     # one thread per process, also in the steering force
AWAKE=$(command -v caffeinate >/dev/null && echo "caffeinate -ims" || true)     # Mac: no sleep while this runs
R=../models/explicit_md
for ns in 1 2; do
  for w in tip3p spce opc; do
    $AWAKE python -u md_binding.py --root $R --water $w --ns $ns --platform "$PLATFORM" --processes "$PROCESSES" | tee -a $R/outputs/run.log
    git add $R
    git diff --cached --quiet || git commit -q -m "Model 3: $w, $ns ns per window ($PLATFORM)"
    git push -q || echo "PUSH FAILED: results are committed here, push them later"
  done
done
