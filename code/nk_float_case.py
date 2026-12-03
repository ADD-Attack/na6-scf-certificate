"""nk_float_case.py = nk_float.py with the case tag as argv[1] (usage: nk_float_case.py Na6-ring); otherwise verbatim.
nk_float.py (bar 2, FLOAT stage, untrusted; run with .venv-qc python for libxc): Newton on the orbital equations
of nk_common.py from the pyscf Newton reference Pst, analytic Jacobian (checked against central differences here),
then saves zhat, A = inv(Jacobian(zhat)) and float diagnostics for cert_nk.py.  Nothing here is a bound.
r2 (02:47, 2026-12-01; float stage only, r1 kept in scout/): zhat = the Newton iterate with the SMALLEST max|G| (r1 kept the
last one, which on N2@2.2A was 1.6e-6 after an oscillation through 1.8e-14), and the finite-difference check samples
min(8, m) columns (r1 crashed on H2@2.5A, m = 5).  For a monotone Newton run (H2O, H4) r2 gives the same zhat as r1."""
import sys, json, time
import numpy as np
from pyscf.dft import libxc
sys.path.insert(0, __file__.rsplit('/', 1)[0]); from nk_common import load, D
TAG = sys.argv[1]
t0 = time.time(); M = load(TAG); h, E, eri, phi, dphi, w, n, no = (M[k] for k in ('h', 'E', 'eri', 'phi', 'dphi', 'w', 'n', 'nocc'))
m = no * n + no


def parts(C):
    u = phi @ C; v = np.einsum('cgi,ia->cga', dphi, C)
    rho = 2 * (u * u).sum(1); gr = 4 * np.einsum('ga,cga->cg', u, v)
    exc, vxc, fxc, _ = libxc.eval_xc('pbe', np.vstack([rho, gr]), spin=0, deriv=2)
    return u, v, rho, gr, vxc[0], vxc[1], fxc[0], fxc[1], fxc[2]


def fock(C, pr=None):
    u, v, rho, gr, fr, fs, *_ = pr if pr is not None else parts(C)
    P = 2 * C @ C.T; J = (eri @ P.ravel()).reshape(n, n)
    V = (phi * (w * fr)[:, None]).T @ phi
    T = sum(dphi[c].T @ (phi * (2 * w * fs * gr[c])[:, None]) for c in range(3))
    return h + J + V + T + T.T


def G(z):
    C = z[:no * n].reshape(no, n).T; lam = z[no * n:]
    F = fock(C); return np.concatenate([(F @ C - C * lam).T.ravel(), (C * C).sum(0) - 1])


def jac(z):
    C = z[:no * n].reshape(no, n).T; lam = z[no * n:]
    pr = parts(C); u, v, rho, gr, fr, fs, frr, frs, fss = pr; F = fock(C, pr)
    Jm = np.zeros((m, m))
    T3 = np.einsum('ijkq,qb->ijkb', E, C)                      # sum_q E[i,j,k,q] c_b[q]
    for b in range(no):
        drho = 4 * u[:, b, None] * phi                         # G x n (columns k)
        dgr = 4 * (dphi * u[None, :, b, None] + phi[None] * v[:, :, b, None])   # 3 x G x n
        dsig = 2 * np.einsum('cg,cgk->gk', gr, dgr)
        Aa = frr[:, None] * drho + frs[:, None] * dsig
        Bb = 2 * (frs[:, None] * drho + fss[:, None] * dsig)[None] * gr[:, :, None] + 2 * fs[None, :, None] * dgr
        for a in range(no):
            R = phi.T @ ((w * u[:, a])[:, None] * Aa)
            R += sum(dphi[c].T @ ((w * u[:, a])[:, None] * Bb[c]) for c in range(3))
            R += phi.T @ (w[:, None] * np.einsum('cg,cgk->gk', v[:, :, a], Bb))
            R += 4 * np.einsum('ijk,j->ik', T3[:, :, :, b], C[:, a])
            if a == b: R += F - lam[a] * np.eye(n)
            Jm[a * n:(a + 1) * n, b * n:(b + 1) * n] = R
        Jm[b * n:(b + 1) * n, no * n + b] = -C[:, b]
        Jm[no * n + b, b * n:(b + 1) * n] = 2 * C[:, b]
    return Jm


# start: orbitals of F(Pst)  (F from the projector form: diagonalize h + J + Vxc at Pst via its eigenvectors)
e0, U0 = np.linalg.eigh(M['Pst']); C0 = U0[:, ::-1][:, :no] * 1.0      # occupied natural orbitals of Pst (eig 2)
F0 = fock(C0); e, U = np.linalg.eigh(F0); C = U[:, :no]; z = np.concatenate([C.T.ravel(), e[:no]])
log = []; best = (np.inf, z)
for it in range(12):
    g = G(z); nr = float(np.abs(g).max()); log.append(nr); print('newton', it, 'max|G|', nr, flush=True)
    if nr < best[0]: best = (nr, z.copy())
    if nr < 1e-14 or (it > 3 and nr >= log[-2] * 0.5): break
    z = z - np.linalg.solve(jac(z), g)
z = best[1]; print('zhat = iterate with max|G|', best[0], flush=True)
Jz = jac(z)
# finite-difference check of the analytic Jacobian (8 random columns)
rng = np.random.default_rng(1); fd = []
for k in rng.choice(m, min(8, m), replace=False):
    ek = np.zeros(m); ek[k] = 1e-6; fd.append(float(np.abs((G(z + ek) - G(z - ek)) / 2e-6 - Jz[:, k]).max()))
A = np.linalg.inv(Jz)
C = z[:no * n].reshape(no, n).T; lam = z[no * n:]; F = fock(C); ef = np.linalg.eigvalsh(F)
Phat = 2 * C @ C.T
info = dict(newton_maxG=log, zhat_maxG=best[0], fd_jac_maxdiff=max(fd), normA_inf=float(np.abs(A).sum(1).max()),
            cond_inf=float(np.abs(A).sum(1).max() * np.abs(Jz).sum(1).max()), lam=lam.tolist(), eF=ef.tolist(),
            gap=float(ef[no] - ef[no - 1]), mu=float(0.5 * (ef[no] + ef[no - 1])),
            Phat_minus_Pst=float(np.linalg.norm(Phat - M['Pst'])), Phat_minus_Pd=float(np.linalg.norm(Phat - M['Pd'])),
            Pd_minus_Pst=float(np.linalg.norm(M['Pd'] - M['Pst'])), sec=round(time.time() - t0, 1))
np.savez(D + f'nk_float_{TAG}.npz', z=z, A=A, J=Jz); json.dump(info, open(D + f'nk_float_{TAG}.json', 'w'), indent=1)
print(json.dumps(info), flush=True)
