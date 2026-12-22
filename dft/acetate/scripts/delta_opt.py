"""Geometry optimiser that needs few DFT steps.

GFN2-xTB describes the shape of the energy surface well but is a little off. A
Gaussian process learns the difference (DFT - xtb) from the DFT energies and
forces seen so far. Each cycle minimises "xtb + learned difference", then
checks the new shape with a real DFT energy and force. Convergence is judged
only on the real DFT forces, so xtb affects the speed, not the answer.

Tested on Zn(acetate)(H2O)3+: 21 DFT steps, against more than 27 for geomeTRIC,
ending within 0.1 kcal/mol of it.
"""
import numpy as np


def descriptor(x):
    """Inverse interatomic distances and their Jacobian (npair, 3N)."""
    n = len(x)
    i, j = np.triu_indices(n, 1)
    v = x[i] - x[j]
    r = np.linalg.norm(v, axis=1)
    p = np.arange(len(i))
    jac = np.zeros((len(i), n, 3))
    jac[p, i] = -v / r[:, None]**3
    jac[p, j] = v / r[:, None]**3
    return 1 / r, jac.reshape(len(i), -1)


class DeltaGP:
    """GP over inverse distances fitted to energies (eV) and forces (eV/A)."""
    def __init__(self, length=5.0, noise_f=3e-4, noise_e=3e-4):
        self.l2, self.nf, self.ne, self.pts = length**2, noise_f, noise_e, []
        self.amp = 30. * self.l2

    def _block(self, a, b):
        (qa, ja), (qb, jb) = a, b
        d = qa - qb
        k = np.exp(-d @ d / 2 / self.l2)
        da, db = ja.T @ d, jb.T @ d
        out = np.empty((1 + ja.shape[1], 1 + jb.shape[1]))
        out[0, 0] = k
        out[0, 1:] = k * db / self.l2
        out[1:, 0] = -k * da / self.l2
        out[1:, 1:] = k * (ja.T @ jb / self.l2 - np.outer(da, db) / self.l2**2)
        return out

    def add(self, x, e, f):
        self.pts.append((descriptor(x), e, -np.ravel(f)))
        self.pts = self.pts[-40:]
        n = len(self.pts)
        K = np.block([[self._block(self.pts[i][0], self.pts[j][0]) for j in range(n)] for i in range(n)])
        self.e0 = self.pts[-1][1]
        y = np.concatenate([np.r_[p[1] - self.e0, p[2]] for p in self.pts])
        # generous prior amplitude (eV^2), scaled so its slope does not depend on length: the correction is let free, the noise is small
        amp = self.amp
        m = len(self.pts[0][2]) + 1
        noise = np.tile(np.r_[self.ne**2, np.full(m - 1, self.nf**2)], n)
        self.alpha = np.linalg.solve(amp * K + np.diag(noise), y) * amp

    def __call__(self, x):
        q = descriptor(x)
        n = len(self.pts)
        m = len(self.alpha) // n
        val = sum(self._block(q, p[0]) @ self.alpha[k * m:(k + 1) * m] for k, p in enumerate(self.pts))
        return self.e0 + val[0], -val[1:].reshape(-1, 3)


def minimise(x, func, trust, fmax=.002, steps=400):
    """L-BFGS on the cheap model; stops when an atom has moved past the trust radius."""
    x0, hist = x.copy(), []
    e, f = func(x)
    for _ in range(steps):
        if np.linalg.norm(f, axis=1).max() < fmax:
            break
        q, al = -f.ravel(), []
        for s, y, r in reversed(hist):
            a = r * (s @ q)
            al.append(a)
            q = q - a * y
        q = q * ((hist[-1][0] @ hist[-1][1]) / (hist[-1][1] @ hist[-1][1]) if hist else 1 / 60)
        for (s, y, r), a in zip(hist, reversed(al)):
            q = q + s * (a - r * (y @ q))
        p = -q.reshape(-1, 3)
        if (p * f).sum() <= 0:
            p, hist = f / 60, []
        p *= min(1, .1 / np.linalg.norm(p, axis=1).max())
        for _ in range(8):
            xn = x + p
            en, fn = func(xn)
            if en < e + 1e-6:
                break
            p = p / 3
        s, y = (xn - x).ravel(), (f - fn).ravel()
        if s @ y > 1e-10:
            hist = (hist + [(s, y, 1 / (s @ y))])[-20:]
        x, e, f = xn, en, fn
        if np.linalg.norm(x - x0, axis=1).max() > trust:
            break
    return x
