"""The two molecules. MOL=benzoate or MOL=salicylate in the environment picks one, also in every worker process.

name: GAFF type. C7 is the acid carbon on ring carbon C1; salicylate's OH (O2, HO2) sits on C2.
"""
import os
from pathlib import Path

MOL = os.environ.get('MOL', '')
if MOL not in ('benzoate', 'salicylate'):
    raise SystemExit('set MOL=benzoate or MOL=salicylate')
ROOT = Path(__file__).resolve().parents[1] / MOL
SAL = MOL == 'salicylate'
RES = 'SAL' if SAL else 'BEN'
CHARGE = -1
TYPES = {'O71': 'o', 'O72': 'o', 'C7': 'c', 'C1': 'ca', 'C2': 'ca', 'C3': 'ca', 'C4': 'ca', 'C5': 'ca', 'C6': 'ca',
         **({'O2': 'oh', 'HO2': 'ho'} if SAL else {'H2': 'ha'}), 'H3': 'ha', 'H4': 'ha', 'H5': 'ha', 'H6': 'ha'}
BONDS = ['C7 O71', 'C7 O72', 'C1 C7', 'C1 C2', 'C2 C3', 'C3 C4', 'C4 C5', 'C5 C6', 'C6 C1',
         *(['C2 O2', 'O2 HO2'] if SAL else ['C2 H2']), 'C3 H3', 'C4 H4', 'C5 H5', 'C6 H6']
OXY = ['O71', 'O72', *(['O2'] if SAL else [])]
SMILES = '[O-]C(=O)c1ccccc1O' if SAL else '[O-]C(=O)c1ccccc1'
# equal atoms share a charge; the two acid oxygens swap places as the group turns
GROUPS = [['O71', 'O72'], *([[n] for n in TYPES if n not in ('O71', 'O72')] if SAL else
                            [['C7'], ['C1'], ['C2', 'C6'], ['C3', 'C5'], ['C4'], ['H2', 'H6'], ['H3', 'H5'], ['H4']])]
