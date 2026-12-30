"""Processor and double precision against the graphics chip for the 4-methylpyridine run: citrate_check.py, imported unchanged.

  python mepy_check.py energy --water spce --folders ../outputs/spce_1 --out ../results/check_spce_energy.json
"""
import mepy_binding  # noqa: F401  puts the 4-methylpyridine parts in place
import citrate_check

if __name__ == '__main__':
    citrate_check.main()
