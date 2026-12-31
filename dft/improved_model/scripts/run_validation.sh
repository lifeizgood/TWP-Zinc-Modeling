#!/bin/bash
# Waits for the candidate B run, then makes the new shapes and their DFT energies. Resumes. Start it detached. Stop with: kill -- -$(cat <base>/validation.pid)
cd "$(dirname "$0")"; R=/Users/maithili/claude-test/model3-timing
export GH_CONFIG_DIR=$R/gh-config GIT_CONFIG_GLOBAL=$R/gh-gitconfig GIT_TERMINAL_PROMPT=0 PYTHONDONTWRITEBYTECODE=1
echo $$ > $R/validation.pid
while kill -0 $(cat $R/candidate_b.pid) 2>/dev/null; do sleep 30; done
[ -f ../candidate_b/outputs/spce_1/done ] || { echo "$(date +%H:%M) STOPPED: no finished run"; exit 1; }
save() {
  git add ../validation; git commit -qm "Candidate B: $1

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>" -- ../validation
  git fetch -q origin claude/project-thread-tnkx82 && git rebase -q --autostash FETCH_HEAD; git push -q origin HEAD && echo "$(date +%H:%M) saved: $1" || echo "$(date +%H:%M) PUSH FAILED"
}
[ -d ../validation/shapes ] || { AMBERHOME=$R/mamba/envs/md PATH=$R/mamba/envs/md/bin:$PATH caffeinate -i python validation_shapes.py || { echo STOPPED shapes; exit 1; }; save "new shapes for the DFT test"; }
D=../../diagnosis/scripts/diag_dft.py; export DIAG_OUT=$(cd ../validation; pwd)
caffeinate -i $R/mamba/envs/dft/bin/python $D --method pbe0 && save "DFT, main set" || echo "STOPPED main"
caffeinate -i $R/mamba/envs/dft/bin/python $D --method pbe0 --big && save "DFT, larger cluster" || echo "STOPPED big"
echo "$(date +%H:%M) VALIDATION DONE"
