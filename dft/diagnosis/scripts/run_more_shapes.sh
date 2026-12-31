#!/bin/bash
# Extra shapes of ../PLAN_MORE_SHAPES.md, PBE0. Finished shapes are skipped, so it can be stopped and started again. Saves to GitHub every 30 minutes and at the end.
# Start it detached, so that it goes on when the session that started it closes; stop it with: kill -- -$(cat <base>/stage2_more.pid)
cd "$(dirname "$0")"; R=/Users/maithili/claude-test/model3-timing
export GH_CONFIG_DIR=$R/gh-config GIT_CONFIG_GLOBAL=$R/gh-gitconfig GIT_TERMINAL_PROMPT=0 PYTHONDONTWRITEBYTECODE=1
pgrep -f "diag_dft.py --method" > /dev/null && { echo "already running"; exit 1; }
echo $$ > $R/stage2_more.pid
save() {
  git add ../energies_*; git diff --cached --quiet -- .. || git commit -qm "Diagnosis: extra shapes, $(ls ../energies_pbe0 | wc -l | tr -d " ") of 533 PBE0 energies

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>" -- ../energies_pbe0
  git fetch -q origin claude/project-thread-tnkx82 && git rebase -q FETCH_HEAD; git push -q origin HEAD && echo "$(date +%H:%M) saved" || echo "$(date +%H:%M) PUSH FAILED"
}
{ caffeinate -i $R/mamba/envs/dft/bin/python diag_dft.py --method pbe0 --only $(grep -v _big ../more_shapes.txt) \
  && caffeinate -i $R/mamba/envs/dft/bin/python diag_dft.py --method pbe0 --big --only $(grep _big ../more_shapes.txt); } & job=$!
n=0; while kill -0 $job 2>/dev/null; do sleep 10; n=$((n+1)); [ $((n % 180)) = 0 ] && save; done
wait $job && echo "$(date +%H:%M) ALL DONE" || echo "$(date +%H:%M) STOPPED"
save
