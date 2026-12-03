"""Part (c) certificates on the saved linear model of the SCF map (ticket 20261130-producer-es-h1-phase1).
Data per case (data/scf/<tag>.npz): Ji = finite-difference Jacobian of the undamped KS map at D* in Frobenius-isometric
coordinates, rvec = T(D)-D at the DIIS answer D, evec = D - D* (grading only, never used by a certificate).
SCOPE: rigorous for the linear model e = -(I-Ji)^-1 rvec with Ji and rvec taken as exact data (LOCAL, as in q2_hard.py).
All matrix products carry a rigorous radius: |fl(AB)-AB| <= g_k |A||B| (any summation order, FMA allowed), the radius
sums themselves inflated by 1/(1-g) and an underflow term; no rounding-mode switching.
A) weighted-norm contraction:  M = (1-a)Ji + aI,  X from the Stein equation (M/qt)^T X (M/qt) - X = -I.  Verified:
   B = V^T (qt^2 X - M^T X M) V has Gershgorin lower bound > 0 and V nonsingular  =>  ||M||_X <= qt.
   Then ||e||_2 <= ||(1-a) r||_X / ((1-qt) sqrt(lmin X)),  lmin X >= lmin(Vx^T X Vx)/sigma_max(Vx)^2.
B) verified solve (Rump):  R ~ (I-Ji)^-1, x = -R r, C = I - R(I-Ji), z = R(-r - (I-Ji)x);  ||C||_inf = beta < 1  =>
   |e - x| <= |z| + |C| 1 * ||z||_inf/(1-beta)  componentwise;  ||e||_2 <= || |x| + that ||_2 (one ulp-safe).
Usage: cert_scf.py <npz> [...]  -> prints one JSON row per case."""
import sys, json, math
import numpy as np
from scipy.linalg import solve_discrete_lyapunov
U = 2.0 ** -53; ETA = 2.0 ** -1022


def g(k):
    return k * U / (1 - k * U)


def mm(A, Ar, B, Br):
    """enclosure of A*B for A in [A±Ar], B in [B±Br] (A, B float mids, radii >= 0)."""
    k = A.shape[1]
    C = A @ B
    aA, aB = np.abs(A), np.abs(B)
    rad = g(k) * (aA @ aB)
    if Br is not None:
        rad = rad + aA @ Br
    if Ar is not None:
        rad = rad + Ar @ (aB + (Br if Br is not None else 0))
    gg = g(k + 4)
    return C, rad * (1 + 3 * gg) + k * ETA


def up(x):
    return math.nextafter(float(x), math.inf)


def gersh_lo(B, Br):
    """rigorous lower bound on lambda_min of every symmetric matrix in [B±Br] (Gershgorin).
    Exact: lambda_min >= min_i l_i,  l_i = B_ii - sum_{j!=i} |B_ij| - sum_j Br_ij  (Br_ii covers the diagonal's own radius).
    Float (fix 2026-11-30 r8): fl(l_i) is a sum of at most 2n+2 terms, each of magnitude <= T_i = 2 sum_j |B_ij| + sum_j Br_ij,
    so |fl(l_i) - l_i| <= g(2n+4) T_i (standard recursive-summation bound, any order).  Earlier versions scaled the slack by
    |l_i|, which is not a valid bound when l_i is small by cancellation.  The slack itself is formed in float and inflated by
    (1 + 4 g(2n+4)); the final subtraction is rounded down by one nextafter; n*ETA covers underflow."""
    n = B.shape[0]
    aB = np.abs(B); d = np.diag(B)
    off = aB.sum(1) - np.abs(d) + Br.sum(1)
    lo = d - off
    gg = g(2 * n + 4)
    T = 2.0 * aB.sum(1) + Br.sum(1)
    v = float((lo - T * gg * (1 + 4 * gg)).min()) - n * ETA
    return math.nextafter(v, -math.inf)


def orth_defect(V):
    n = V.shape[0]
    G, Gr = mm(V.T, None, V, None)
    D = np.abs(G - np.eye(n)) + Gr
    return up(float(D.sum(1).max()) * (1 + 4 * g(n + 4)))


def lmin_spd(X):
    """rigorous lower bound on lambda_min(X) (X symmetric float data); None if not certified positive."""
    w, V = np.linalg.eigh(X)
    B, Br = mm(V.T, None, *mm(X, None, V, None))
    lb = gersh_lo(B, Br); dV = orth_defect(V)
    if lb <= 0 or dV >= 1:
        return None
    return lb / (1 + dV) * (1 - 4 * U)


def quad_hi(X, v):
    """rigorous upper bound on v^T X v."""
    y, yr = mm(X, None, v[:, None], None)
    s, sr = mm(v[None, :], None, y, yr)
    return up((float(s[0, 0]) + float(sr[0, 0])) * (1 + 4 * U))


def cert_contraction(Ji, r, a, qt, float_only=False):
    n = Ji.shape[0]; I = np.eye(n)
    M = (1 - a) * Ji + a * I
    X = solve_discrete_lyapunov((M / qt).T, I); X = (X + X.T) / 2
    if float_only:   # the float claim ||M||_X = qt_float with no verification margin (Bar 2 negative)
        return X
    w, V = np.linalg.eigh(qt * qt * X - M.T @ X @ M)
    Mr = np.zeros_like(M)   # M = (1-a)Ji + aI computed in float: radius one ulp per entry
    Mr = (np.abs(M) * 2 * U) + ETA
    Z, Zr = mm(M, Mr, V, None)
    XV, XVr = mm(X, None, V, None)
    B1, B1r = mm(V.T, None, XV, XVr)
    XZ, XZr = mm(X, None, Z, Zr)
    B2, B2r = mm(Z.T, Zr.T, XZ, XZr)
    q2 = qt * qt          # float; the verified statement is ||M||_X <= sqrt(q2), so qv = sqrt(q2) rounded up is the contraction used
    qv = up(math.sqrt(q2) * (1 + 2 * U))
    P = q2 * B1           # float product: |fl(q2*B1) - q2*B1| <= U |fl(q2*B1)| / (1-U), covered by the |P| term below (fix 2026-11-30 r2)
    B = P - B2; Br = (q2 * B1r + B2r + np.abs(P) * 2 * U + np.abs(B) * 4 * U) * (1 + 4 * U) + ETA
    lb = gersh_lo(B, Br); dV = orth_defect(V)
    if qv >= 1:
        return dict(ok=False, reason='qv>=1')
    ok = lb > 0 and dV < 1
    if not ok:
        return dict(ok=False, gersh_lo=lb, orth=dV)
    lx = lmin_spd(X)
    if lx is None:
        return dict(ok=False, reason='X not certified SPD')
    ra = (1 - a) * r; rr = np.abs(ra) * 2 * U
    rX = quad_hi(X, np.abs(ra) + rr) if False else None
    # ||ra||_X^2 <= (|ra|+rr)^T |X| (|ra|+rr) is loose; use exact quad on mid plus first-order radius term
    s_mid = quad_hi(X, ra)
    xr = np.abs(X) @ (rr) ; extra = up((2 * float(np.abs(ra) @ xr) + float(rr @ xr)) * (1 + 8 * g(n + 4)) + n * ETA)
    nX = math.sqrt(up(s_mid + extra)) * (1 + 2 * U)
    b = up(nX / ((1 - qv) * math.sqrt(lx)) * (1 + 8 * U))
    return dict(ok=True, gersh_lo=lb, orth=dV, lmin_X=lx, rX=nX, bound=b, qv=qv)


def cert_solve(Ji, r):
    n = Ji.shape[0]; I = np.eye(n)
    A = I - Ji; Ar = np.abs(A) * 2 * U + ETA            # I - Ji in float: one rounding per entry (diagonal), exact elsewhere
    R = np.linalg.inv(A)
    x = -(R @ r)
    RA, RAr = mm(R, None, A, Ar)
    C = I - RA; Cr = RAr + np.abs(C) * 2 * U
    aC = np.abs(C) + Cr
    beta = up(float(aC.sum(1).max()) * (1 + 4 * g(n + 4)))
    if beta >= 1:
        return dict(ok=False, beta=beta)
    Ax, Axr = mm(A, Ar, x[:, None], None)
    res = -r[:, None] - Ax; resr = Axr + (np.abs(res) + np.abs(r[:, None])) * 2 * U
    z, zr = mm(R, None, res, resr)
    az = (np.abs(z) + zr)[:, 0]
    zinf = up(float(az.max()))
    enc = az + (aC.sum(1)) * (zinf / (1 - beta)) * (1 + 8 * g(n + 4))
    hi = np.abs(x) + enc
    b = up(math.sqrt(up(float(np.dot(hi, hi)) * (1 + 4 * g(n + 4)))) * (1 + 2 * U))
    lo = np.maximum(np.abs(x) - enc, 0)
    blo = math.sqrt(float(np.dot(lo, lo))) * (1 - 4 * g(n + 4))
    return dict(ok=True, beta=beta, bound=b, lower=blo, xnorm=float(np.linalg.norm(x)), zinf=zinf)   # 'lower' and 'xnorm' are informational floats, not certified; the certificate is 'bound' only


def best_damping(Ji):
    lam = np.linalg.eigvals(Ji)
    al = np.concatenate([np.linspace(0, 0.99, 991), np.linspace(0.99, 0.9999, 991)])
    rho = np.array([np.abs((1 - a) * lam + a).max() for a in al])
    i = int(np.argmin(rho)); return float(al[i]), float(rho[i])


def run(path):
    z = np.load(path)
    Ji, r, e = z['Ji'], z['rvec'], z['evec']
    a, rho = best_damping(Ji)
    out = dict(case=path.split('/')[-1][:-4], dim=Ji.shape[0], a=a, rho=rho, true=float(np.linalg.norm(e)), diis_conv=bool(z['diis_conv']))
    # contraction: smallest certified qt on a ladder above rho
    best = None
    for qt in [rho + (1 - rho) * t for t in (0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.85)]:
        c = cert_contraction(Ji, r, a, qt)
        c['qt'] = qt
        if c['ok'] and (best is None or c['bound'] < best['bound']):
            best = c
    out['contraction'] = best or dict(ok=False)
    out['solve'] = cert_solve(Ji, r)
    for k in ('contraction', 'solve'):
        c = out[k]
        if c.get('ok'):
            c['FAIL'] = bool(out['true'] > c['bound']); c['ratio'] = c['bound'] / out['true']
    return out


if __name__ == '__main__':
    for p in sys.argv[1:]:
        print(json.dumps(run(p), default=float), flush=True)
