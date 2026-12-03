"""cert_nk_case.py = cert_nk.py with the case tag from env NK_TAG (e.g. NK_TAG=Na6-ring); the phase-1 H14 bound line
is written only for H14; otherwise verbatim.
cert_nk.py (ticket 20261130-producer-es-h1-phase2, bars 2 and 5): RIGOROUS nonlinear certificate for the RKS-PBE
fixed point of the exact-data model (nk_common.py), by the Krawczyk test with an interval Jacobian over the whole box.

Statement.  Let z = (C, lam), G(z) the orbital equations of nk_common.py, zhat a float point and A a float matrix.
Box X = zhat + [-r, r]^m (max-norm).  If  Y0 + Z r < r,  where
    Y0 >= ||A G(zhat)||_inf   and   Z >= sup_{J in J(X)} ||I - A J||_inf,  J(X) an enclosure of {DG(xi): xi in X},
then X contains exactly one zero z* of G (Krawczyk 1969; Moore 1977; Rump 1983).  [Proof sketch: T(z) = z - A G(z)
maps X into X and contracts with constant Z < 1 in the max-norm, by the mean-value inclusion G(z)-G(z') in J(X)(z-z');
A is nonsingular since ||I - A J|| < 1, so fixed points of T are zeros of G.]  This bounds the NONLINEAR problem:
the Jacobian is enclosed over the box, not linearised at one point, so no remainder term is left out.
Then three more checks make z* the SCF answer P* = 2 Pr_occ(F(P*)) of the model:
  (i)  lam_a intervals pairwise disjoint  =>  c_a are orthonormal eigenvectors of the symmetric F(P*);
  (ii) aufbau: M = F(P*) - mu I + kappa sum_a c_a c_a^T is positive definite (Gershgorin on V^T M V, V float, with
       ||V^T V - I|| < 1, the congruence argument of lean/SCFCore.lean's gersh_quad / orth_bounds / lmin_bound) and
       lam_a - mu + kappa > 0 on the box  =>  every other eigenvalue of F(P*) exceeds mu > max lam_a;
       this also gives a rigorous lower bound on the HOMO-LUMO gap of F(P*);
  (iii) rho > 0 at every grid point over the box (PBE defined).
Error statements: ||Pd - P*||_F and ||Pst - P*||_F are enclosed.

Arithmetic (bar 5).  Midpoint-radius arrays (MR): every product / sum is followed by a radius that covers its own
rounding (round-to-nearest, |fl(x)-x| <= u|x|; inner products |fl(AB)-AB| <= gamma_k |A||B| for ANY summation order,
FMA or not, Higham 2002 Thm 3.1/3.5), plus an absolute 2^-1021 per operation that covers underflow even with
flush-to-zero.  PBE values and derivatives come from ivpbe.py (interval, transcendentals in arb).  Final scalar
norms are summed in arb.  Data tables are exact by declaration (nk_common.py).
usage: cert_nk.py [r1 r2 ...]   (default: r chosen from Y0, Z0)"""
import os, sys, json, time
TAG = os.environ['NK_TAG']
import numpy as np
from flint import arb
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from nk_common import load, D
from ivpbe import I, pbe

U = 2.0 ** -53; ETA = 2.0 ** -1021
up = lambda a: np.nextafter(a, np.inf); dn = lambda a: np.nextafter(a, -np.inf)
gam = lambda k: k * U / (1 - k * U)


class MR:
    __slots__ = ('m', 'r')

    def __init__(self, m, r=None):
        self.m = np.asarray(m, float); self.r = np.zeros_like(self.m) if r is None else np.asarray(r, float)

    @property
    def T(s): return MR(s.m.T, s.r.T)
    def __getitem__(s, k): return MR(s.m[k], s.r[k])
    def reshape(s, *a): return MR(s.m.reshape(*a), s.r.reshape(*a))
    def transpose(s, *a): return MR(s.m.transpose(*a), s.r.transpose(*a))

    def __add__(a, b):
        b = b if isinstance(b, MR) else MR(b); m = a.m + b.m
        return MR(m, up(up((a.r + b.r) * (1 + 4 * U)) + up(2 * U * np.abs(m) + ETA)))
    __radd__ = __add__
    def __neg__(a): return MR(-a.m, a.r)
    def __sub__(a, b): return a + (-(b if isinstance(b, MR) else MR(b)))
    def __rsub__(a, b): return MR(b) + (-a)

    def __mul__(a, b):
        b = b if isinstance(b, MR) else MR(b); m = a.m * b.m
        t = np.abs(a.m) * b.r + a.r * (np.abs(b.m) + b.r)
        return MR(m, up(up(t * (1 + 16 * U)) + up(2 * U * np.abs(m) + 4 * ETA)))
    __rmul__ = __mul__

    def to_I(s): return I(dn(s.m - s.r), up(s.m + s.r))

    @staticmethod
    def of_I(x):
        m = 0.5 * x.lo + 0.5 * x.hi; return MR(m, up(np.maximum(up(x.hi - m), up(m - x.lo))))


def mm(A, B, CH=1024):
    """rigorous enclosure of A @ B, A and B MR or exact arrays.  Long inner dimensions are cut into chunks of CH;
    each chunk product gets its own gamma_CH radius and the chunk results are added as MR (each add covers its
    rounding), so the radius scales with gamma_CH + (#chunks) u instead of gamma_k."""
    A = A if isinstance(A, MR) else MR(A); B = B if isinstance(B, MR) else MR(B)
    k = A.m.shape[-1]
    if k > 2 * CH:
        out = None
        for s0 in range(0, k, CH):
            p = mm(MR(A.m[..., s0:s0 + CH], A.r[..., s0:s0 + CH]), MR(B.m[s0:s0 + CH], B.r[s0:s0 + CH]), CH)
            out = p if out is None else out + p
        return out
    g = gam(k + 4)
    m = A.m @ B.m
    t = np.abs(A.m) @ B.r + A.r @ (np.abs(B.m) + B.r) if (A.r.any() or B.r.any()) else 0.0
    t2 = np.abs(A.m) @ np.abs(B.m)
    return MR(m, up(up((t + gam(k) * t2) * (1 + 4 * g)) + up(4 * k * ETA)))


def ahi(x): return float(np.nextafter(float(x.upper()), np.inf))     # arb -> double >= every point of the ball
def alo(x): return float(np.nextafter(float(x.lower()), -np.inf))


def anorm_inf_hi(X):
    """double upper bound of max_i sum_j (|m_ij| + r_ij), sums in arb"""
    S = np.abs(X.m) + X.r; best = 0.0
    if S.ndim == 1: return float(up(S.max()))          # vector: max-norm (run 1 summed it, a valid but 1-norm bound)
    for row in S:
        s = arb(0)
        for x in row: s += arb(float(x))
        best = max(best, ahi(s))
    return best


def frob(X, lo_side):
    s = arb(0)
    for mi, ri in zip(np.abs(X.m).ravel(), X.r.ravel()):
        v = arb(float(mi)) - arb(float(ri)) if lo_side else arb(float(mi)) + arb(float(ri))
        if lo_side and v < 0: continue
        s += v * v
    return s.sqrt()


t0 = time.time(); Mo = load(TAG); h, E, eri, phi, dphi, w, n, no = (Mo[k] for k in ('h', 'E', 'eri', 'phi', 'dphi', 'w', 'n', 'nocc'))
fz = np.load(D + f'nk_float_{TAG}.npz'); zhat, A = fz['z'], fz['A']; finfo = json.load(open(D + f'nk_float_{TAG}.json'))
m_ = no * n + no; G_ = phi.shape[0]
dphiT = [dphi[c] for c in range(3)]


def state(r):
    """enclosures over the box zhat +- r of: u, v, rho, grad rho, PBE jet, P, F"""
    Cm = zhat[:no * n].reshape(no, n).T; C = MR(Cm, np.full_like(Cm, r)) if r > 0 else MR(Cm)
    lm = zhat[no * n:]; lam = MR(lm, np.full_like(lm, r)) if r > 0 else MR(lm)
    u = mm(phi, C); v = [mm(dphiT[c], C) for c in range(3)]
    uI = u.to_I(); vI = [x.to_I() for x in v]
    rho = None; gr = [None] * 3
    for a in range(no):
        ua = I(uI.lo[:, a], uI.hi[:, a]); s = ua.sq()
        rho = s if rho is None else rho + s
        for c in range(3):
            t = ua * I(vI[c].lo[:, a], vI[c].hi[:, a]); gr[c] = t if gr[c] is None else gr[c] + t
    rho = rho * 2; gr = [g * 4 for g in gr]
    sig = gr[0].sq() + gr[1].sq() + gr[2].sq()
    rho_min_lo = float(rho.lo.min())
    if not rho_min_lo > 0: return dict(ok=False, why='rho range reaches <= 0', rho_min_lo=rho_min_lo)
    jt = pbe(rho, sig)
    f = {k: MR.of_I(getattr(jt, k)) for k in ('d0', 'd1', 'h00', 'h01', 'h11')}
    grM = [MR.of_I(g) for g in gr]
    P = mm(C, C.T) * 2.0
    J = mm(eri, P.reshape(n * n)).reshape(n, n)
    V = mm(phi.T, MR(phi) * (f['d0'] * w).reshape(G_, 1))
    T = None
    for c in range(3):
        t = mm(dphiT[c].T, MR(phi) * (f['d1'] * grM[c] * (2.0 * w)).reshape(G_, 1)); T = t if T is None else T + t
    F = V + T + T.T + J + h
    return dict(ok=True, C=C, lam=lam, u=u, v=v, gr=grM, f=f, P=P, F=F, rho_min_lo=rho_min_lo,
                rho_min_rel=float((rho.lo / np.maximum(rho.hi, 1e-300)).min()))


def G_enc(S):
    C, lam, F = S['C'], S['lam'], S['F']; out_m = np.zeros(m_); out_r = np.zeros(m_)
    for a in range(no):
        g = mm(F, C[:, a]) - C[:, a] * lam[a]
        out_m[a * n:(a + 1) * n], out_r[a * n:(a + 1) * n] = g.m, g.r
        nn = mm(C[:, a].reshape(1, n), C[:, a].reshape(n, 1)).reshape(()) - 1.0
        out_m[no * n + a], out_r[no * n + a] = nn.m, nn.r
    return MR(out_m, out_r)


def J_enc(S):
    C, lam, F, u, v, gr, f = S['C'], S['lam'], S['F'], S['u'], S['v'], S['gr'], S['f']
    Jm = np.zeros((m_, m_)); Jr = np.zeros((m_, m_))
    T3 = mm(E.reshape(n ** 3, n), C)                                  # [ijk, b] = sum_q E[i,j,k,q] C[q,b]
    w1 = MR(w).reshape(G_, 1); phiM = MR(phi)
    for b in range(no):
        ub = u[:, b].reshape(G_, 1)
        drho = phiM * ub * 4.0
        dgr = [(MR(dphi[c]) * ub + phiM * v[c][:, b].reshape(G_, 1)) * 4.0 for c in range(3)]
        dsig = (gr[0].reshape(G_, 1) * dgr[0] + gr[1].reshape(G_, 1) * dgr[1] + gr[2].reshape(G_, 1) * dgr[2]) * 2.0
        col = lambda x: x.reshape(G_, 1)
        Aa = col(f['h00']) * drho + col(f['h01']) * dsig
        Bs = (col(f['h01']) * drho + col(f['h11']) * dsig) * 2.0
        Bb = [Bs * col(gr[c]) + col(f['d1']) * dgr[c] * 2.0 for c in range(3)]
        T3b = T3[:, b].reshape(n, n, n).transpose(0, 2, 1).reshape(n * n, n)   # [(i,k), j]
        for a in range(no):
            wu = w1 * u[:, a].reshape(G_, 1)
            R = mm(phi.T, wu * Aa) + mm(dphiT[0].T, wu * Bb[0]) + mm(dphiT[1].T, wu * Bb[1]) + mm(dphiT[2].T, wu * Bb[2])
            vb = Bb[0] * col(v[0][:, a]) + Bb[1] * col(v[1][:, a]) + Bb[2] * col(v[2][:, a])
            R = R + mm(phi.T, w1 * vb) + mm(T3b, C[:, a].reshape(n, 1)).reshape(n, n) * 4.0
            if a == b:
                R = R + F - MR(np.eye(n)) * lam[a]
            Jm[a * n:(a + 1) * n, b * n:(b + 1) * n], Jr[a * n:(a + 1) * n, b * n:(b + 1) * n] = R.m, R.r
        Jm[b * n:(b + 1) * n, no * n + b], Jr[b * n:(b + 1) * n, no * n + b] = -C.m[:, b], C.r[:, b]
        c2 = C[:, b] * 2.0
        Jm[no * n + b, b * n:(b + 1) * n], Jr[no * n + b, b * n:(b + 1) * n] = c2.m, c2.r
    return MR(Jm, Jr)


def krawczyk(r, Y0):
    S = state(r)
    if not S['ok']: return dict(r=r, verdict='REJECT', why=S['why'], rho_min_lo=S['rho_min_lo']), None
    Jx = J_enc(S)
    K = MR(np.eye(m_)) - mm(A, Jx)
    Z = anorm_inf_hi(K)
    lhs = ahi(arb(Y0) + arb(Z) * arb(r))
    ok = bool(lhs < r and Z < 1)
    return dict(r=r, Y0=Y0, Z=Z, lhs_upper=lhs, verdict='CERT' if ok else 'REJECT', rho_min_lo=S['rho_min_lo'],
                rho_min_rel=S['rho_min_rel'], jac_rad_max=float(Jx.r.max())), S


out = dict(case=TAG, n=n, nocc=no, m=m_, grid=G_, float_stage=dict(normA_inf=finfo['normA_inf'], gap=finfo['gap'],
           newton=finfo['newton_maxG'][-1]))
S0 = state(0.0); assert S0['ok']
Gz = G_enc(S0); AG = mm(A, Gz); Y0 = anorm_inf_hi(AG)
out['Y0'] = Y0; out['G_rad_max'] = float(Gz.r.max()); out['G_mid_max'] = float(np.abs(Gz.m).max())
print(json.dumps(out), flush=True)
r0 = dict(krawczyk(0.0, Y0)[0]); Z0 = r0['Z']; print(json.dumps(dict(Z0_point=Z0)), flush=True)
assert Z0 < 1, Z0
rs = [float(x) for x in sys.argv[1:]] or [float(up(Y0 / (1 - Z0) * f)) for f in (1.05, 2.0, 10.0)]
best = None
for r in rs:
    res, S = krawczyk(r, Y0); res['sec'] = round(time.time() - t0, 1); print(json.dumps(res), flush=True)
    if res['verdict'] == 'CERT' and best is None: best = (r, S)
if best is None:
    print(json.dumps(dict(final='NO CERTIFICATE', tried=rs))); sys.exit(1)
r, S = best; C, lam, F, P = S['C'], S['lam'], S['F'], S['P']
# (i) disjoint lam intervals
lo = dn(lam.m - lam.r); hi = up(lam.m + lam.r); o = np.argsort(lam.m)
disjoint = bool(np.all(lo[o][1:] > hi[o][:-1]))
# (ii) aufbau / gap via congruence + Gershgorin
eF = np.array(finfo['eF']); lmax_hat = float(np.max(lam.m)); mu = float(0.5 * (lmax_hat + eF[no]))
kap = float(mu - np.min(lam.m) + 1.0)
shift_ok = bool(np.all(dn(dn(lo - mu) + kap) > 0))
Msh = F - MR(np.eye(n)) * mu + P * (0.5 * kap)
ev, Vf = np.linalg.eigh(0.5 * (Msh.m + Msh.m.T))
B = mm(mm(Vf.T, Msh), Vf)
off = np.abs(B.m) + B.r; np.fill_diagonal(off, 0.0)
ger = [arb(float(B.m[i, i])) - arb(float(B.r[i, i])) - sum((arb(float(x)) for x in off[i]), arb(0)) for i in range(n)]
ell = min(alo(g) for g in ger)
O = mm(Vf.T, Vf) - np.eye(n); delta = anorm_inf_hi(O)
aufbau = bool(ell > 0 and delta < 1 and shift_ok)
gap_lo = alo(arb(mu) + arb(ell) / (1 + arb(delta)) - arb(float(np.max(hi)))) if aufbau else None
# error enclosures
res = dict(r_cert=r, lam_disjoint=disjoint, mu=mu, kappa=kap, shift_ok=shift_ok, gersh_lo=ell, orth_defect=delta,
           aufbau=aufbau, gap_lower_bound=gap_lo, gap_float=finfo['gap'])
for nm, Q in (('Pd', Mo['Pd']), ('Pst', Mo['Pst'])):
    Dq = MR(Q) - P
    res[f'|{nm}-P*|_F'] = [alo(frob(Dq, True)), ahi(frob(Dq, False))]
# subspace bound: ||P* - Phat||_F <= 2 (||C*||_2 + ||Chat||_2) ||C* - Chat||_F,  ||C*||_2 = 1 (orthonormal, by (i)),
# ||Chat||_2^2 <= ||Chat^T Chat||_inf,  ||C* - Chat||_F <= sqrt(n nocc) r.  Then ||Q - P*|| in ||Q - Phat|| +- that.
Ch = MR(zhat[:no * n].reshape(no, n).T); Ph = mm(Ch, Ch.T) * 2.0
cn = arb(anorm_inf_hi(mm(Ch.T, Ch))).sqrt()
bsub = ahi(2 * (1 + cn) * (arb(n * no).sqrt() * arb(r))) if disjoint else None
res['subspace_bound_|P*-Phat|_F'] = bsub
for nm, Q in (('Pd', Mo['Pd']), ('Pst', Mo['Pst'])):
    Dh = MR(Q) - Ph; a_lo, a_hi = frob(Dh, True), frob(Dh, False)
    e_lo, e_hi = res[f'|{nm}-P*|_F']
    if bsub is not None:
        e_lo = max(e_lo, alo(a_lo - arb(bsub))); e_hi = min(e_hi, ahi(a_hi + arb(bsub)))
    res[f'|{nm}-P*|_F'] = [max(0.0, e_lo), e_hi]
meas = float(np.linalg.norm(Mo['Pd'] - Mo['Pst'])); res['measured |Pd-Pst|_F (float)'] = meas
lo_d, hi_d = res['|Pd-P*|_F']; res['measured_inside_cert_enclosure_of_|Pd-P*|'] = bool(lo_d <= meas <= hi_d)
if TAG == 'H14-chain':
    res['phase1_linear_bound'] = 7.1187e-7
    res['phase1_linear_bound_inside_cert_enclosure'] = bool(lo_d <= 7.1187e-7 <= hi_d)
# bar 5 negative arm: a FLOAT-ONLY radius (float residual, no rounding radii) put to the rigorous Krawczyk test
rf = float(np.abs(A @ Gz.m).max() / (1 - Z0))
fo, _ = krawczyk(rf, Y0); res['float_only_arm'] = dict(r_float_only=rf, rigorous_verdict=fo['verdict'], Y0=Y0,
                                                      lhs_upper=fo.get('lhs_upper'))
res['final'] = 'CERT' if (disjoint and aufbau) else 'CERT-box-only'
res['sec'] = round(time.time() - t0, 1)
print(json.dumps(res), flush=True)
