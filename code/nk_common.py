"""nk_common.py (bar 2): exact-data model shared by nk_float.py (float Newton, untrusted) and cert_nk.py (rigorous).
The saved float tables are DECLARED EXACT DATA.  h and eri are made exactly symmetric by COPYING a canonical
representative (no arithmetic): h_ij := h_max(i,j),min(i,j); eri[ijkl] := eri[canonical (pq|rs), p>=q, r>=s, pq>=rs].
Unknowns z = (C in R^{n x nocc}, lam in R^nocc).  Equations (orbital form of P = 2 Pr_occ(F(P))):
   G1_a = F(P) c_a - lam_a c_a = 0,   G2_a = c_a.c_a - 1 = 0,   P = 2 sum_a c_a c_a^T,  F(P) = h + J[P] + Vxc[P].
Index: c_b[k] -> b*n + k, lam_b -> nocc*n + b; rows G1_a[i] -> a*n + i, G2_a -> nocc*n + a."""
import numpy as np
D = '/home/openclaw/.openclaw/workspace-einstein/tickets/20261130-producer-es-h1-phase2/data/scf/'


def sym_h(h):
    n = h.shape[0]; I, J = np.indices((n, n)); return h[np.maximum(I, J), np.minimum(I, J)]


def sym_eri(e, n):
    E = e.reshape(n, n, n, n); I, J, K, L = np.indices((n, n, n, n))
    a, b, c, d = np.maximum(I, J), np.minimum(I, J), np.maximum(K, L), np.minimum(K, L)
    sw = a * n + b < c * n + d
    p = np.where(sw, c, a); q = np.where(sw, d, b); r = np.where(sw, a, c); s = np.where(sw, b, d)
    return E[p, q, r, s]


def load(tag='H14-chain'):
    d = np.load(D + f'model_{tag}.npz'); n = d['h'].shape[0]
    E = sym_eri(d['eri'], n)
    for p in ((1, 0, 2, 3), (0, 1, 3, 2), (2, 3, 0, 1)): assert np.array_equal(E, E.transpose(p))
    h = sym_h(d['h']); assert np.array_equal(h, h.T)
    return dict(h=h, E=E, eri=E.reshape(n * n, n * n), phi=d['phi'], dphi=d['dphi'], w=d['w'], Pd=d['Pd'], Pst=d['Pst'],
                nocc=int(d['nocc']), n=n)
