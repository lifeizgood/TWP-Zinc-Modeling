#!/bin/bash
# R1, Model 3: three repeats per water type, 2 ns per window, water types in turn. Resumes; commits and pushes after each repeat.
# Run it in ONE place only.
set -eo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
for k in ${REPEATS:-1 2 3}; do for w in ${WATERS:-tip3p spce}; do
  [ -f ../outputs/${w}_$k/done ] && continue
  caffeinate -ims python -u citrate_binding.py --water $w --repeat $k --ns ${NS:-2} 2>&1 | tee -a ../outputs/run.log
  touch ../outputs/${w}_$k/done
  git add .. && { git diff --cached --quiet || git commit -q -m "Zinc + citrate: $w repeat $k, ${NS:-2} ns per window" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"; }
  git push -q origin HEAD || echo "PUSH FAILED: committed here, push later"
done; done
