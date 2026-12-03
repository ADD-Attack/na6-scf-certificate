#!/usr/bin/env python3
"""Q-2 (re-run for ticket 20261130-producer-es-h1-phase1 part c: same code path up to cert2, arrays saved; plain loop and UKS probe skipped, their results are read from the frozen q2.json).
Q-2: hard SCF cases (near-degenerate, charge sloshing, metallic) -- RKS-PBE.
At the reference fixed point D* (Newton/SOSCF, tight) build the FULL finite-difference Jacobian J of the undamped KS map
T(D)=aufbau(diag F(D)) on the symmetric-matrix space (minimal-ish bases so this is affordable). Spectrum of J:
  mirror  : lambda_min < -1 and lambda_max < 1  -> plain loop oscillates (period-2), damping alpha* restores contraction
  saddle  : lambda_max >= 1                     -> no damping contracts; REFUSE the certificate (other rest state / instability)
Certificate for DIIS answer D: with best damping alpha*, q=max|(1-a)lam+a|; err <= q/(1-q)|T_a(D)-D|  (LOCAL: linearisation).
Plain undamped loop: oscillation diagnosed by sign of <dD_k, dD_{k-1}>. Also UKS broken-symmetry probe (two rest states -> refuse).
Grade: true |D-D*| vs claimed bound; FAIL = certified claim < true error."""
import json, sys, time, os
OUT = '/home/openclaw/.openclaw/workspace-einstein/tickets/20261130-producer-es-h1-phase2/data/scf'
import numpy as np
from pyscf import gto, dft
def ring(el, n, r): return '; '.join(f"{el} {r*np.cos(2*np.pi*k/n):.5f} {r*np.sin(2*np.pi*k/n):.5f} 0" for k in range(n))
CASES = {
 'H2O(control)': ('O 0 0 0; H 0 0.757 0.587; H 0 -0.757 0.587', 'sto-3g'),
 'N2@2.2A(near-degenerate)': ('N 0 0 0; N 0 0 2.2', 'sto-3g'),
 'H4-square(degenerate)': ('H 0 0 0; H 1.2 0 0; H 1.2 1.2 0; H 0 1.2 0', 'sto-3g'),
 'H2@2.5A(bond-break)': ('H 0 0 0; H 0 0 2.5', '6-31g'),
 'H14-chain(sloshing)': ('; '.join(f"H 0 0 {1.0*k}" for k in range(14)), 'sto-3g'),
 'Li8-ring(metal)': (ring('Li', 8, 3.9), 'sto-3g'),
 'Na6-ring(metal)': (ring('Na', 6, 3.6), 'sto-3g'),
}
def run(name, atom, basis):
    t0 = time.time(); m = gto.M(atom=atom, basis=basis, verbose=0)
    mf = dft.RKS(m); mf.xc = 'pbe'; mf.grids.level = 2; mf.conv_tol = 1e-14; mf.conv_tol_grad = 1e-10; mf.max_cycle = 200
    mf = mf.newton(); mf.kernel(); Dst = mf.make_rdm1(); conv_ref = bool(mf.converged)
    base = dft.RKS(m); base.xc = 'pbe'; base.grids.level = 2
    h = base.get_hcore(); S = base.get_ovlp()
    def T(D):
        F = base.get_fock(h1e=h, s1e=S, dm=D); e, C = base.eig(F, S); return base.make_rdm1(C, base.get_occ(e, C)), e
    # polish reference with the best-damped contractive map later; first pass
    w_, U_ = np.linalg.eigh(S); X = (U_/np.sqrt(w_))@U_.T; Xi = (U_*np.sqrt(w_))@U_.T
    on = lambda A: float(np.linalg.norm(Xi@A@Xi))      # Lowdin/orthonormal Frobenius norm
    TD, eps_orb = T(Dst); nocc = m.nelectron//2; gap = float(eps_orb[nocc]-eps_orb[nocc-1])
    n = Dst.shape[0]; iu = np.triu_indices(n); dim = len(iu[0]); J = np.zeros((dim, dim)); h_ = 1e-5
    for c in range(dim):
        E = np.zeros((n, n)); i, j = iu[0][c], iu[1][c]; E[i, j] = E[j, i] = 1.0
        J[:, c] = (Xi@((T(Dst+h_*X@E@X)[0] - T(Dst-h_*X@E@X)[0])/(2*h_))@Xi)[iu]
    lam = np.linalg.eigvals(J); lr = lam.real; lmax, lmin = float(lr.max()), float(lr.min())
    # best damping
    wv = np.where(iu[0] == iu[1], 1.0, np.sqrt(2.0)); Ji = (wv[:, None]*J)/wv[None, :]   # isometric to Frobenius norm
    al = np.linspace(0, 0.99, 199); rho = [np.abs((1-a)*lam + a).max() for a in al]
    qs = [np.linalg.norm((1-a)*Ji + a*np.eye(dim), 2) for a in al]; ib = int(np.argmin(qs)); a_s, q_s = float(al[ib]), float(qs[ib])
    rho_s = float(min(rho))
    if q_s < 1:   # polish D* by the contractive damped map in float64
        for _ in range(2000):
            Dn = (1-a_s)*T(Dst)[0] + a_s*Dst; st = np.linalg.norm(Dn-Dst); Dst = Dn
            if st < 1e-14: break
    ref_fixres = float(np.linalg.norm(T(Dst)[0]-Dst))
    cls = 'saddle' if lmax >= 1 - 1e-6 else ('mirror' if lmin < -1 else 'contractive')
    plain = None
    # DIIS default + certificate
    d2 = dft.RKS(m); d2.xc = 'pbe'; d2.grids.level = 2; d2.max_cycle = 100; d2.kernel(); Dd = d2.make_rdm1()
    true = on(Dd - Dst)
    cert = None
    if cls == 'saddle' or q_s >= 1:
        cert = dict(verdict='REFUSE', reason=f'lambda_max={lmax:.3f}>=1: no damping contracts', bound=None)
    elif not d2.converged:
        cert = dict(verdict='REFUSE', reason='DIIS not converged: outside the local (linearised) regime', bound=None)
    if cert is not None: pass
    elif cls == 'saddle' or q_s >= 1:
        cert = dict(verdict='REFUSE', reason=f'lambda_max={lmax:.3f}>=1: no damping contracts', bound=None)
    else:
        r = on((1-a_s)*T(Dd)[0] + a_s*Dd - Dd); b = r/(1-q_s)   # |D-D*| <= |T(D)-D|/(1-q), q = 2-norm of damped Jacobian (local)
        cert = dict(verdict='CERT(local)', bound=b, FAIL=bool(true > b*1.0000001 + 1e-13))
    # second certificate (LOCAL, Newton-Kantorovich style, no contraction needed): |D-D*| <= |(I-J)^-1|_2 |T(D)-D|
    smin = float(np.linalg.svd(np.eye(dim) - Ji, compute_uv=False).min())
    r0 = on(T(Dd)[0] - Dd)
    if smin < 1e-3 or not d2.converged:
        cert2 = dict(verdict='REFUSE', reason=f'sigma_min(I-J)={smin:.1e} or DIIS unconverged', bound=None)
    else:
        b2 = r0/smin; cert2 = dict(verdict='CERT(local-inverse)', bound=b2, FAIL=bool(true > b2*1.0000001 + 1e-13), sigma_min=smin)
    rvec = wv*(Xi@(T(Dd)[0]-Dd)@Xi)[iu]; evec = wv*(Xi@(Dd-Dst)@Xi)[iu]
    tag = name.split('(')[0].replace('@','_').replace('.','p')
    np.savez(f"{OUT}/{tag}.npz", Ji=Ji, rvec=rvec, evec=evec, a_s=a_s, q_s=q_s, lam=lam, diis_conv=bool(d2.converged), ref_fixres=ref_fixres, gap=gap)
    return dict(case=name, tag=tag, nao=n, dim=dim, ref_fixres=ref_fixres, gap_Eh=gap, lam_max=lmax, lam_min=lmin, cls=cls, damp_best=a_s, q_best=q_s, rho_best=rho_s,
                diis_conv=bool(d2.converged), diis_true_err=true, rnorm=float(np.linalg.norm(rvec)), enorm=float(np.linalg.norm(evec)), cert=cert, cert2=cert2, sec=time.time()-t0)
if __name__ == '__main__':
    only = sys.argv[2:] or list(CASES)
    for nm in only:
        a, b = CASES[nm]; r = run(nm, a, b)
        open(sys.argv[1], 'a').write(json.dumps(r, default=float) + "\n")
        print(nm, 'dim', r['dim'], 'q*', r['q_best'], 'rho*', r['rho_best'], 'conv', r['diis_conv'], 'err', r['diis_true_err'], 'enorm', r['enorm'], 'cert', r['cert']['verdict'], 'cert2', r['cert2'].get('bound'), '[%.0fs]' % r['sec'], flush=True)
