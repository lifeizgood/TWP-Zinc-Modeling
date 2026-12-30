#!/bin/bash
# Benzoate, then salicylate, with the original Model 3: one run each in SPC/E, 2 ns per window. Resumes; commits and pushes after each run.
# Run it in ONE place only. PY is the Python of the OpenMM environment. A missed target does not stop it; a failed box check does.
set -eo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
for m in benzoate salicylate; do
  o=../$m/outputs
  [ -f $o/spce_1/done ] && continue
  mkdir -p $o
  MOL=$m caffeinate -ims ${PY:-python} -u acid_binding.py --water spce --repeat 1 --ns ${NS:-2} 2>&1 | tee -a $o/run.log
  touch $o/spce_1/done
  git add ../$m
  git diff --cached --quiet || git commit -q -m "Zinc + $m, original Model 3 (before Stage 2): spce repeat 1, ${NS:-2} ns per window" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
  { git pull -q --rebase --autostash origin claude/project-thread-tnkx82 && git push -q origin HEAD:claude/project-thread-tnkx82 && echo "PUSHED $m"; } || echo "PUSH FAILED $m: committed here, push later"
done
