"""Ideal-gas thermal free energy with Grimme's quasi-harmonic low-mode treatment."""
import numpy as np
from ase.data import atomic_masses

from common import R_KCAL, T, rotational_symmetry_number

KB, H, C, NA = 1.380649e-23, 6.62607015e-34, 2.99792458e10, 6.02214076e23
STANDARD_STATE = R_KCAL * T * np.log(0.082057366 * T)   # 1 atm -> 1 mol/L, 1.89 kcal/mol
WATER = R_KCAL * T * np.log(55.5)                       # 1 mol/L -> 55.5 mol/L, 2.38 kcal/mol


def gibbs_correction(atoms, freq, symmetry=None, cutoff=100.):
    """kcal/mol at 298.15 K and 1 atm; freq in cm^-1, all real."""
    freq = np.asarray(freq, float)
    assert (freq > 0).all(), 'imaginary frequencies present'
    m = atomic_masses[atoms.numbers] * 1e-3 / NA
    x = (atoms.positions - np.average(atoms.positions, axis=0, weights=m)) * 1e-10
    inertia = np.linalg.eigvalsh(np.eye(3) * (m * (x**2).sum(1)).sum() - (x.T * m) @ x)
    sigma = symmetry or rotational_symmetry_number(atoms)
    s_tr = np.log((2 * np.pi * m.sum() * KB * T / H**2)**1.5 * KB * T / 101325) + 2.5
    rot = 8 * np.pi**2 * KB * T / H**2
    s_rot = np.log(np.sqrt(np.pi) / sigma * np.sqrt(np.prod(rot * inertia))) + 1.5
    u = H * C * freq / (KB * T)
    s_ho = u / np.expm1(u) - np.log1p(-np.exp(-u))
    mu = H / (8 * np.pi**2 * C * freq)
    mu = mu * inertia.mean() / (mu + inertia.mean())
    s_fr = .5 + np.log(np.sqrt(8 * np.pi**3 * mu * KB * T / H**2))
    w = 1 / (1 + (cutoff / freq)**4)
    s_vib = (w * s_ho + (1 - w) * s_fr).sum()
    h = 4. + (u / 2 + u / np.expm1(u)).sum()
    return {'G_corr': R_KCAL * T * (h - s_tr - s_rot - s_vib), 'ZPE': R_KCAL * T * u.sum() / 2,
            'H_corr': R_KCAL * T * h, 'S_cal': 1000 * R_KCAL * (s_tr + s_rot + s_vib), 'sigma': sigma}
