#!/usr/bin/env python3
"""scf_model.py (ticket 20261130-producer-es-h1-phase2, bar 2): build the exact-data model of the RKS-PBE fixed point for one
case and save it for cert_nk.py (run with .venv-qc/bin/python; pyscf 2.15.1).

Model (what the certificate is about, stated plainly):
  * Lowdin basis: X = S^-1/2 (float).  The float tables below are DECLARED EXACT DATA; overlap in that basis is taken as I.
      h  = X h_AO X,  eri[ij,kl] = (ij|kl) in the Lowdin basis (4-index transform in float),
      phi[g,i], dphi[c,g,i] = Lowdin AO values / gradients on the pyscf level-2 grid, w[g] = grid weights.
  * Grid screening: points with rho_ref(g) < TAU (rho of the pyscf reference density) or w = 0 are dropped.  The electron
    count carried by the dropped points is reported (float, signed: sum w*rho over dropped points).
    v3 (02:36, 2026-12-01): v2 kept only w > 0 and so also dropped pyscf's NEGATIVE Becke weights (H2O 324 points, N2 588,
    Li8 2056, Na6 1872; logs/negw_check.log), which changed the model (H2O fixed point 0.016 from pyscf's).  v3 keeps them.
    H4, H2@2.5A and H14 have no negative weights, so their v2 and v3 models are identical (v2 kept in scout/).  pyscf/libxc itself zeroes the xc contribution below its own
    density threshold, so pyscf's model is also screened, at a different cut.
  * xc = PBE (unpolarized), implemented independently in cert_nk.py and checked here against libxc on the kept points.
  * Map: P = 2 Pr_occ(F(P)),  F(P) = h + J[P] + Vxc[P],  J[P]_ij = sum_kl eri[ij,kl] P_kl  (pure GGA: no exchange term).
Saved: tables, Pd = X^-1 Dd X^-1 (DIIS answer, pyscf default RKS), Pst = X^-1 D* X^-1 (Newton reference as in phase 1's
q2_save: mf.newton(), conv_tol 1e-14), and libxc values on the kept points for the PBE check.
usage: scf_model.py 'H14-chain(sloshing)' TAU"""
import sys, json, time
import numpy as np
from pyscf import gto, dft
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from q2_save import CASES
OUT = '/home/openclaw/.openclaw/workspace-einstein/tickets/20261130-producer-es-h1-phase2/data/scf/'

name = sys.argv[1]; TAU = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-10
atom, basis = CASES[name]; t0 = time.time()
m = gto.M(atom=atom, basis=basis, verbose=0)
mf = dft.RKS(m); mf.xc = 'pbe'; mf.grids.level = 2; mf.conv_tol = 1e-14; mf.conv_tol_grad = 1e-10; mf.max_cycle = 200
mf = mf.newton(); mf.kernel(); Dst = mf.make_rdm1(); conv_ref = bool(mf.converged)
d2 = dft.RKS(m); d2.xc = 'pbe'; d2.grids.level = 2; d2.max_cycle = 100; d2.kernel(); Dd = d2.make_rdm1()
base = dft.RKS(m); base.xc = 'pbe'; base.grids.level = 2; base.grids.build()
S = m.intor('int1e_ovlp'); w_, U_ = np.linalg.eigh(S)
X = (U_ / np.sqrt(w_)) @ U_.T; Xi = (U_ * np.sqrt(w_)) @ U_.T
h = X @ base.get_hcore() @ X
n = S.shape[0]
eri_ao = m.intor('int2e', aosym='s1').reshape(n, n, n, n)
eri = np.einsum('pqrs,pi,qj,rk,sl->ijkl', eri_ao, X, X, X, X, optimize=True)
coords, wts = base.grids.coords, base.grids.weights
ao = m.eval_gto('GTOval_sph_deriv1', coords)          # (4, G, n)
rho_ref = np.einsum('gi,ij,gj->g', ao[0], Dst, ao[0])
keep = (wts != 0) & (rho_ref >= TAU)
dropped_e = float(np.dot(wts[~keep], rho_ref[~keep])); total_e = float(np.dot(wts, rho_ref))
aoL = np.einsum('cgi,ij->cgj', ao[:, keep], X)        # Lowdin AO values and gradients on kept points (v1 had ->cgi: bug)
w = wts[keep]
# libxc reference on the kept points (reference density) for the PBE implementation check
from pyscf.dft import numint
rho4 = np.einsum('cgi,ij,gj->cg', ao[:, keep], Dst, ao[0, keep]); rho4[1:] *= 2
exc, vxc, fxc, _ = dft.libxc.eval_xc('pbe', rho4, spin=0, deriv=2)
Pd = Xi @ Dd @ Xi; Pst = Xi @ Dst @ Xi
chk = float(np.abs(np.einsum('gi,ij,gj->g', aoL[0], Pst, aoL[0]) - rho4[0]).max()); assert chk < 1e-10 * max(1, rho4[0].max()), chk
tag = name.split('(')[0].replace('@', '_').replace('.', 'p')
np.savez(OUT + f'model_{tag}.npz', h=h, eri=eri.reshape(n * n, n * n), phi=aoL[0], dphi=aoL[1:], w=w, Pd=Pd, Pst=Pst,
         nocc=m.nelectron // 2, rho4=rho4, exc=exc, vrho=vxc[0], vsigma=vxc[1], v2rho2=fxc[0], v2rhosigma=fxc[1],
         v2sigma2=fxc[2], X=X, Xi=Xi, e_nuc=m.energy_nuc())
info = dict(case=name, tag=tag, nao=n, nocc=m.nelectron // 2, grid_total=int(wts.size), grid_kept=int(keep.sum()), TAU=TAU,
            electrons_dropped=dropped_e, electrons_total=total_e, conv_ref=conv_ref, diis_conv=bool(d2.converged),
            diis_err_frob_lowdin=float(np.linalg.norm(Pd - Pst)), lowdin_overlap_defect=float(np.abs(X @ S @ X - np.eye(n)).max()),
            lowdin_rho_check=chk, sec=round(time.time() - t0, 1))
json.dump(info, open(OUT + f'model_{tag}.json', 'w')); print(json.dumps(info), flush=True)
