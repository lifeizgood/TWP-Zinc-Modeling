#!/bin/bash
# Second DFT method, 96 shapes. Finished shapes are skipped, so it can be stopped and started again. Saves to GitHub every 30 minutes and at the end.
# Start it detached, so that it goes on when the session that started it closes; stop it with: kill -- -$(cat <base>/stage2_second.pid)
cd "$(dirname "$0")"; R=/Users/maithili/claude-test/model3-timing
export GH_CONFIG_DIR=$R/gh-config GIT_CONFIG_GLOBAL=$R/gh-gitconfig GIT_TERMINAL_PROMPT=0 PYTHONDONTWRITEBYTECODE=1
pgrep -f "diag_dft.py --method" > /dev/null && { echo "already running"; exit 1; }
echo $$ > $R/stage2_second.pid
save() {
  git add ../energies_*; git diff --cached --quiet -- .. || git commit -qm "Diagnosis: second DFT method, $(ls ../energies_wb97m-v | wc -l | tr -d ' ') of 96

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>" -- ../energies_pbe0 ../energies_wb97m-v
  git fetch -q origin claude/project-thread-tnkx82 && git rebase -q FETCH_HEAD; git push -q origin HEAD && echo "$(date +%H:%M) saved" || echo "$(date +%H:%M) PUSH FAILED"
}
caffeinate -i $R/mamba/envs/dft/bin/python diag_dft.py --method wb97m-v --first 8 --jobs 3 & job=$!
n=0; while kill -0 $job 2>/dev/null; do sleep 10; n=$((n+1)); [ $((n % 180)) = 0 ] && save; done
wait $job && echo "$(date +%H:%M) ALL DONE" || echo "$(date +%H:%M) STOPPED"
save
