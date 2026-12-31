"""Processor and double precision against the graphics chip for the phthalate runs: citrate_check.py, imported unchanged.

  python phthalate_check.py energy --water tip3p --folders ../outputs/tip3p_1 --out ../results/check_tip3p_energy.json
"""
import phthalate_binding  # noqa: F401  puts the phthalate parts in place
import citrate_check

if __name__ == '__main__':
    citrate_check.main()
