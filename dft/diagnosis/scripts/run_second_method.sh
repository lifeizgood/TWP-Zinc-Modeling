#!/bin/bash
# Runs the second DFT method beside the last, slow larger cluster. run_stage2.sh (process $1) is paused meanwhile so nothing runs twice, and resumed at the end.
cd "$(dirname "$0")"; R=/Users/maithili/claude-test/model3-timing
export GH_CONFIG_DIR=$R/gh-config GIT_CONFIG_GLOBAL=$R/gh-gitconfig GIT_TERMINAL_PROMPT=0 PYTHONDONTWRITEBYTECODE=1
caffeinate -i $R/mamba/envs/dft/bin/python diag_dft.py --method wb97m-v --first 8 --jobs 2 && echo "$(date +%H:%M) second method done" || echo "$(date +%H:%M) STOPPED second"
git add ../energies_*; git commit -qm "Diagnosis: second DFT method

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"; git push -q origin HEAD || echo PUSH FAILED
kill -CONT $1
