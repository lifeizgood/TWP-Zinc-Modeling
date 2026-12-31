"""Speed up PySCF's CPU PCM code without changing its equations.

Stock PySCF recomputes the same three-centre solvent integrals in every SCF
cycle, every response iteration and every atomic displacement of the Hessian.
Here they are computed once per geometry and kept in memory (or, for the
derivative terms, used for all displacements in a single pass).

Importing this module patches PySCF. test_fast_pcm.py checks energy, gradient
and Hessian against the unpatched code.
"""
import numpy as np
import scipy.linalg
from pyscf import df, gto, lib
from pyscf.lib import logger
from pyscf.scf import _vhf
from pyscf.solvent import pcm as _pcm
from pyscf.solvent.grad import pcm as _gpcm
from pyscf.solvent.hessian import pcm as _hpcm

_stock_get_v = _pcm.PCM._get_v
_stock_get_vmat = _pcm.PCM._get_vmat


def _blocks(pcmobj, ncomp):
    nao = pcmobj.mol.nao
    free = max(pcmobj.max_memory - lib.current_memory()[0], 200)
    blk = int(min(max(free * .4e6 / 8 / nao**2 / ncomp, 8), 400))
    return lib.prange(0, pcmobj.surface['grid_coords'].shape[0], blk)


def _ints(pcmobj, intor, g0, g1, aosym='s1'):
    mol = pcmobj.mol
    s = pcmobj.surface
    fake = gto.fakemol_for_charges(s['grid_coords'][g0:g1], expnt=s['charge_exp'][g0:g1]**2)
    fake.cart = mol.cart
    return df.incore.aux_e2(mol, fake, intor=mol._add_suffix(intor), aosym=aosym)


def _significant_pairs(mol, cutoff=1e-10):
    """Packed indices of basis-function pairs whose charge cloud is not negligible."""
    opt = _vhf._VHFOpt(mol, 'int2e', 'CVHFnrs8_prescreen', 'CVHFnr_int2e_q_cond')
    bound = opt.get_q_cond()        # log sqrt((ij|ij)) for each pair of shells
    size = np.diff(mol.ao_loc_nr())
    big = np.repeat(np.repeat(bound > np.log(cutoff), size, 0), size, 1)
    return np.flatnonzero(big[np.tril_indices(mol.nao)])


def _cached(pcmobj):
    """(pair indices, potential integrals (npair, ngrids)), or None if too big.

    Falls back to single precision (relative error 6e-8) before giving up.
    """
    im = pcmobj._intermediates
    if 'v_pack' not in im:
        ng = pcmobj.surface['grid_coords'].shape[0]
        pairs = _significant_pairs(pcmobj.mol)
        room = 0.6 * (pcmobj.max_memory - lib.current_memory()[0]) * 1e6
        dtype = next((t for t in (np.float64, np.float32) if len(pairs) * ng * t().nbytes < room), None)
        if dtype is None:
            logger.warn(pcmobj, 'PCM integral cache (%.0f MB) does not fit; using stock code', len(pairs) * ng * 4e-6)
            im['v_pack'] = None
        else:
            v = np.empty((len(pairs), ng), dtype=dtype)
            for g0, g1 in _blocks(pcmobj, 1):
                v[:, g0:g1] = _ints(pcmobj, 'int3c2e', g0, g1, 's2ij')[pairs]
            im['v_pack'] = pairs, v
    return im['v_pack']


def _get_v(self, dms):
    cache = _cached(self)
    if cache is None:
        return _stock_get_v(self, dms)
    pairs, v = cache
    tril = lib.pack_tril(np.asarray(dms) + np.asarray(dms).transpose(0, 2, 1))
    nao = dms.shape[-1]
    diag = np.arange(nao) * (np.arange(nao) + 3) // 2
    tril[:, diag] *= .5
    return (tril[:, pairs].astype(v.dtype) @ v).astype(float)


def _get_vmat(self, q):
    cache = _cached(self)
    if cache is None:
        return _stock_get_vmat(self, q)
    pairs, v = cache
    nao = self.mol.nao
    q = q.reshape(-1, v.shape[1])
    out = np.zeros((len(q), nao * (nao + 1) // 2))
    out[:, pairs] = -(v @ q.T.astype(v.dtype)).T
    return lib.unpack_tril(out)


def _ensure_dm(pcmobj, dm):
    if not pcmobj._intermediates:
        pcmobj.build()
    cached = pcmobj._intermediates.get('dm', None)
    if cached is None or np.linalg.norm(cached - dm) >= 1e-10:
        pcmobj._get_vind(dm)


def grad_qv(pcmobj, dm, q_sym=None):
    """Stock grad_qv, but q_sym may hold many charge sets: (nset, ngrids)."""
    _ensure_dm(pcmobj, dm)
    if q_sym is None:
        q_sym = pcmobj._intermediates['q_sym']
    single = q_sym.ndim == 1
    q = np.atleast_2d(q_sym)
    mol = pcmobj.mol
    nao, ng = mol.nao, q.shape[1]
    dvj = np.zeros((q.shape[0], 3, nao))
    pot = np.empty((3, ng))
    for g0, g1 in _blocks(pcmobj, 3):
        t = np.einsum('xijk,ij->xik', _ints(pcmobj, 'int3c2e_ip1', g0, g1), dm, optimize=True)
        dvj += np.einsum('xik,nk->nxi', t, q[:, g0:g1], optimize=True)
        # translational invariance: d/dR(grid) = -2 d/dR(bra) for a symmetric density
        pot[:, g0:g1] = -2 * t.sum(1)
    dq = pot[None] * q[:, None]
    de = np.stack([dq[:, :, a:b].sum(2) for a, b in pcmobj.surface['gslice_by_atom']], 1)
    de += 2 * np.stack([dvj[:, :, a:b].sum(2) for a, b in mol.aoslice_by_atom()[:, 2:]], 1)
    return de[0] if single else de


class _Zeros:
    """Placeholder so the stock qv Hessian skips its slow displacement loop."""
    def __getitem__(self, key):
        return None


def analytical_hess_qv(pcmobj, dm, verbose=None):
    natm = pcmobj.mol.natm
    dqdx = _stock_get_dqsym_dx(pcmobj, dm, range(natm))
    slow = grad_qv(pcmobj, dm, dqdx.reshape(natm * 3, -1)).reshape(natm, 3, natm, 3)
    saved = _hpcm.get_dqsym_dx, _hpcm.grad_qv
    _hpcm.get_dqsym_dx = lambda *a: _Zeros()
    _hpcm.grad_qv = lambda *a, **k: 0.
    try:
        rest = _stock_hess_qv(pcmobj, dm, verbose)
    finally:
        _hpcm.get_dqsym_dx, _hpcm.grad_qv = saved
    return rest - slow.transpose(0, 2, 1, 3)


def analytical_grad_vmat(pcmobj, dm, atmlst=None, verbose=None):
    """d(solvent Fock matrix)/dR; same terms as the stock routine."""
    _ensure_dm(pcmobj, dm)
    mol = pcmobj.mol
    nao = mol.nao
    atmlst = list(range(mol.natm)) if atmlst is None else list(atmlst)
    q_sym = pcmobj._intermediates['q_sym']
    ao = mol.aoslice_by_atom()[:, 2:]
    out = np.zeros((len(atmlst), 3, nao, nao))
    dA = np.zeros((3, nao, nao))
    for g0, g1 in _blocks(pcmobj, 3):
        dA += np.einsum('dijq,q->dij', _ints(pcmobj, 'int3c2e_ip1', g0, g1), q_sym[g0:g1])
    for k, ia in enumerate(atmlst):
        p0, p1 = ao[ia]
        out[k, :, p0:p1] += dA[:, p0:p1]
        out[k, :, :, p0:p1] += dA[:, p0:p1].transpose(0, 2, 1)
        g0, g1 = pcmobj.surface['gslice_by_atom'][ia]
        if g1 > g0:
            out[k] += np.einsum('dijq,q->dij', _ints(pcmobj, 'int3c2e_ip2', g0, g1), q_sym[g0:g1])
    dqdx = _hpcm.get_dqsym_dx(pcmobj, dm, atmlst)
    out -= pcmobj._get_vmat(dqdx.reshape(len(atmlst) * 3, -1)).reshape(out.shape)
    return out


_stock_get_dqsym_dx = _hpcm.get_dqsym_dx
_stock_hess_qv = _hpcm.analytical_hess_qv


def enable():
    _pcm.PCM._get_v = _get_v
    _pcm.PCM._get_vmat = _get_vmat
    _gpcm.grad_qv = grad_qv
    _hpcm.grad_qv = grad_qv
    _hpcm.analytical_hess_qv = analytical_hess_qv
    _hpcm.analytical_grad_vmat = analytical_grad_vmat


enable()
