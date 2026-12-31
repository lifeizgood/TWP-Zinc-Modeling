#!/bin/bash
# First phthalate check with Model 3: one run per water type, 2 ns per window. Resumes; commits and pushes after each run. Run it in ONE place only.
set -eo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
for k in ${REPEATS:-1}; do for w in ${WATERS:-tip3p spce}; do
  [ -f ../outputs/${w}_$k/done ] && continue
  mkdir -p ../outputs
  caffeinate -ims python -u phthalate_binding.py --water $w --repeat $k --ns ${NS:-2} 2>&1 | tee -a ../outputs/run.log
  touch ../outputs/${w}_$k/done
  git add .. && { git diff --cached --quiet || git commit -q -m "Zinc + phthalate: $w repeat $k, ${NS:-2} ns per window" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"; }
  git push -q origin HEAD || echo "PUSH FAILED: committed here, push later"
done; done
