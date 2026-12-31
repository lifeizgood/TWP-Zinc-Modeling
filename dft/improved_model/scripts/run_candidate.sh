#!/bin/bash
# Candidate B, SPC/E, one run, 2 ns per window. Resumes from its own states only. Start it detached. Stop with: kill -- -$(cat <base>/candidate_b.pid)
cd "$(dirname "$0")"; R=/Users/maithili/claude-test/model3-timing
export GH_CONFIG_DIR=$R/gh-config GIT_CONFIG_GLOBAL=$R/gh-gitconfig GIT_TERMINAL_PROMPT=0 PYTHONDONTWRITEBYTECODE=1
pgrep -f "candidate_binding.py --water" > /dev/null && { echo "already running"; exit 1; }
echo $$ > $R/candidate_b.pid
mkdir -p ../candidate_b/outputs
for try in 1 2 3; do
  caffeinate -ims $R/mamba/envs/md/bin/python -u candidate_binding.py --water spce --repeat ${REPEAT:-1} --ns ${NS:-2} --tag "$TAG" >> ../candidate_b/outputs/run.log 2>&1 && ok=1 && break
  echo "$(date +%H:%M) attempt $try failed"
done
[ -n "$ok" ] || { echo "$(date +%H:%M) STOPPED"; exit 1; }
[ -n "$TAG" ] || touch ../candidate_b/outputs/spce_${REPEAT:-1}/done
git add ../candidate_b; git commit -qm "Zinc + 4-methylpyridine, candidate B: spce repeat ${REPEAT:-1}, ${NS:-2} ns per window

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>" -- ../candidate_b
git fetch -q origin claude/project-thread-tnkx82 && git rebase -q --autostash FETCH_HEAD; git push -q origin HEAD || echo "PUSH FAILED"
echo "$(date +%H:%M) RUN DONE"
