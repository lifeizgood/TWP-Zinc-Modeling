#!/bin/bash
# Stage 2 energies. Finished shapes are skipped, so it can be stopped and started again. Commits after each set.
cd "$(dirname "$0")"; R=/Users/maithili/claude-test/model3-timing; PY=$R/mamba/envs/dft/bin/python
export GH_CONFIG_DIR=$R/gh-config GIT_CONFIG_GLOBAL=$R/gh-gitconfig GIT_TERMINAL_PROMPT=0 PYTHONDONTWRITEBYTECODE=1
save() { git add ../energies_*; git commit -qm "Diagnosis: $1

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"; git push -q origin HEAD || echo PUSH FAILED; echo "$(date +%H:%M) saved: $1"; }
caffeinate -i $PY diag_dft.py --method pbe0 && save "main set, PBE0" || echo STOPPED main
caffeinate -i $PY diag_dft.py --method pbe0 --big && save "larger clusters, PBE0" || echo STOPPED big
caffeinate -i $PY diag_dft.py --method wb97m-v --first 8 && save "second DFT method" || echo STOPPED second
echo ALL DONE
