"""Processor and double precision against the graphics chip: citrate_check.py, imported unchanged.

  MOL=... python acid_check.py energy --water spce --folders ../benzoate/outputs/spce_1 --out ../benzoate/results/check_spce_energy.json
"""
import acid_binding  # noqa: F401  puts this molecule's parts in place
import citrate_check

if __name__ == '__main__':
    citrate_check.main()
