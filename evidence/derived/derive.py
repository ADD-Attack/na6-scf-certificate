"""Derived numbers quoted in README.md, recomputed from the evidence files in this repository.
Float arithmetic for ratios and percentages (descriptive only, not part of any certificate);
enclosure endpoints are printed rounded OUTWARD (lower end down, upper end up) at 7 significant digits."""
import json, math, os, decimal
H = os.path.dirname(os.path.abspath(__file__)); E = os.path.join(H, '..')
def jl(p):
    return [json.loads(l) for l in open(os.path.join(E, p)) if l.strip().startswith('{')]
def down(x, d=7):
    q = decimal.Decimal(repr(x)); e = q.adjusted() - d + 1
    return float(q.scaleb(-e).to_integral_value(rounding=decimal.ROUND_FLOOR).scaleb(e))
def up(x, d=7):
    q = decimal.Decimal(repr(x)); e = q.adjusted() - d + 1
    return float(q.scaleb(-e).to_integral_value(rounding=decimal.ROUND_CEILING).scaleb(e))
row = jl('linear/cert_rows_na6.jsonl')[0]
q2 = json.load(open(os.path.join(E, 'linear/q2_frozen_Na6.json')))
t = row['true']; cb = row['contraction']['bound']; sb = row['solve']['bound']
print(f"Na6 linear: contraction bound/measured = {cb/t:.4f}; solve upper/measured = {sb/t:.4f} ({(1-sb/t)*100:.2f} % below)")
print(f"Na6 float inverse cert (frozen bound {q2['cert2']['bound']:.4e}): {q2['cert2']['bound']/t:.2f}x the measured error of the run reported ({t:.4e}), {q2['cert2']['bound']/q2['diis_true_err']:.2f}x the earlier run's ({q2['diis_true_err']:.4e})")
print(f"Na6 tightening, both against the same measured error {t:.4e}: {q2['cert2']['bound']/t:.2f}x / {cb/t:.2f}x = {q2['cert2']['bound']/cb:.2f}")
print(f"Na6 measured error, two runs: {q2['diis_true_err']:.6e} vs {t:.6e}, rel diff {(t-q2['diis_true_err'])/q2['diis_true_err']*100:.2f} %")
print(f"Na6 reference residual / measured error = {q2['ref_fixres']/t:.3f}")
print(f"Na6 linear dim 54*55/2 = {54*55//2}; nonlinear unknowns 54*33+33 = {54*33+33}")
f = json.load(open(os.path.join(E, 'nonlinear/nk_float_Na6-ring.json'))); l = sorted(f['lam'])
g = min(b - a for a, b in zip(l, l[1:])); print(f"Na6 v2 float stage: {len(l)} occupied levels, smallest gap {g:.4e} Ha; best Newton max|G| {min(f['newton_maxG']):.3e}, last {f['newton_maxG'][-1]:.3e}")
n2 = json.load(open(os.path.join(E, 'nonlinear/nk_float_N2_2p2A.json'))); l = sorted(n2['lam'])
print(f"N2 float stage: smallest occupied gap {min(b - a for a, b in zip(l, l[1:])):.3e} Ha, cond {n2['cond_inf']:.3e}")
for c in ['H14', 'H2O', 'H2_2p5A']:
    rec = [r for r in jl(f'nonlinear/cert_nk_{c}.log') if 'final' in r][0]
    a, b = rec['|Pd-P*|_F']; sa, sb2 = rec['|Pst-P*|_F']; m = rec['measured |Pd-Pst|_F (float)']
    print(f"{c}: |Pd-P*| in [{down(a):.7g}, {up(b):.7g}]; |Pst-P*| in [{down(sa,3):.3g}, {up(sb2,3):.3g}]; measured {m:.7g}; "
          f"|Pst-P*| as share of |Pd-P*|: {sa/b*100:.1f}-{sb2/a*100:.1f} %; gap lower bound {down(rec['gap_lower_bound'],4):.4f}")
    lo, hi = max(a - sb2, 0.0), b + sb2
    print(f"   triangle check: measured |Pd-Pst| must lie in [|Pd-P*|lo - |Pst-P*|hi, |Pd-P*|hi + |Pst-P*|hi] = [{lo:.7e}, {hi:.7e}]; measured {m:.7e} -> {'consistent' if lo <= m <= hi else 'CONFLICT'}")
