#!/usr/bin/env python3
"""nk_summary.py (ticket 20261130-producer-es-h1-phase2, bar 2): one table of the rigorous nonlinear (orbital Krawczyk)
certificates from the cert_nk logs, next to the measured error and phase 1's linear-model bounds.

Reads (no computation beyond comparisons of printed doubles):
  logs/cert_nk_H14.log                       H14 (model identical under v2 and v3: no negative grid weights)
  logs/cert_nk_<tag>.log                     H2O (v3), N2_2p2A (v3), H4-square, H2_2p5A (no negative weights)
  logs/cert_nk_Li8-ring_v3.log, logs/cert_nk_Na6-ring_v3.log   (heavy-run job 1201023616-4c99, if finished)
  logs/cert_nk_Na6.log                       first Na6 run on the v2 model (dropped negative weights), shown separately
  phase 1 data/scf/cert_rows.jsonl + this ticket's data/scf/cert_rows_na6.jsonl: phase-1 'true' (measured |Pd-Pst|_F),
    contraction bound and verified-solve enclosure of the LINEAR model error.
Columns:
  enc = rigorous enclosure of |Pd - P*|_F, P* the exact fixed point of the declared-exact-data model (cert_nk_case.py).
  meas = |Pd - Pst|_F with Pst pyscf's Newton reference of this run (float); 'inside' = meas in enc.
  ref = rigorous enclosure of |Pst - P*|_F (how far the reference itself is from the exact fixed point).
  phase-1 bounds are compared with enc only when phase 1's measured error equals this run's to 1e-8 relative, i.e. the same
  pyscf DIIS answer and reference up to float noise (phase 1 did not save Pd/Pst, so this agreement is a float check, not
  a proof that the matrices are identical); otherwise 'not compared' with the relative difference.  For the verified
  solve (an enclosure of the LINEAR model's error) the 'linear-model miss' is the range of |solve - |Pd-P*|_F| over enc:
  how far linearization is from the exact nonlinear-model error (the nonlinear remainder, bar 2).  A bound b is PROVED VALID if b >= enc.hi, PROVED
  INVALID if b < enc.lo, else UNDECIDED (b inside the enclosure).
  CERT-box-only: Krawczyk proves a unique zero of G in the box, but the aufbau check (that zero is the lowest-eigenvalue
  occupied set, i.e. the SCF fixed point) fails, so the zero is not certified as P*; its enclosures are shown for reference.
"""
import json, os
T2 = '/home/openclaw/.openclaw/workspace-einstein/tickets/20261130-producer-es-h1-phase2/'
T1 = '/home/openclaw/.openclaw/workspace-einstein/tickets/20261130-producer-es-h1-phase1/'
L = T2 + 'logs/'


def last_json(path):
    rows = []
    for ln in open(path):
        ln = ln.strip()
        if ln.startswith('{'):
            rows.append(json.loads(ln))
    return rows


p1 = {}
for ln in list(open(T1 + 'data/scf/cert_rows.jsonl')) + list(open(T2 + 'data/scf/cert_rows_na6.jsonl')):
    r = json.loads(ln); p1[r['case']] = r

cases = [('H2O', 'cert_nk_H2O.log', 'v3'), ('N2_2p2A', 'cert_nk_N2_2p2A.log', 'v3'),
         ('H4-square', 'cert_nk_H4-square.log', 'v2=v3'), ('H2_2p5A', 'cert_nk_H2_2p5A.log', 'v2=v3'),
         ('H14-chain', 'cert_nk_H14.log', 'v2=v3'), ('Li8-ring', 'cert_nk_Li8-ring_v3.log', 'v3'),
         ('Na6-ring', 'cert_nk_Na6-ring_v3.log', 'v3'), ('Na6-ring', 'cert_nk_Na6.log', 'v2 (neg. weights dropped)')]


STOPPED = {'cert_nk_Na6.log': 'heavy-run job 1201000315-f2b2 stopped by me at 03:05:23 during radius 2 of 3 (WORKLOG); '
                              'the radii not finished are NOT RUN'}


def rel(b, lo, hi):
    return 'PROVED VALID' if b >= hi else ('PROVED INVALID' if b < lo else 'UNDECIDED')


print('| case | model | verdict | r | Y0 | Z | enc of |Pd-P*|_F | meas |Pd-Pst|_F | inside | ref |Pst-P*|_F | phase-1 meas | phase-1 contraction bound | phase-1 solve bound |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
out = []; n_cert = n_box = n_rej = n_missing = 0
for tag, fn, model in cases:
    path = L + fn
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        why = ('NOT RUN: heavy-run job 1201023616-4c99 cancelled while queued, 02:49 (WORKLOG)' if fn.endswith('_v3.log')
               else f'NOT RUN / NOT FINISHED ({fn} missing or empty)')
        print(f'| {tag} | {model} | {why} | | | | | | | | | | |'); n_missing += 1
        out.append(dict(case=tag, model=model, verdict='NOT RUN')); continue
    rows = last_json(path)
    done = 'Exit status' in open(path).read()      # /usr/bin/time -v writes it when cert_nk_case.py ends
    if not done and not any('final' in r for r in rows):
        stop = STOPPED.get(fn, 'run still going when this table was made')
        print(f'| {tag} | {model} | NOT FINISHED ({stop}; radii finished so far: '
              f"{sum('verdict' in r for r in rows)}: {', '.join(r['verdict'] for r in rows if 'verdict' in r)}) | | | | | | | | | | |" if rows else
              f'| {tag} | {model} | NOT FINISHED (no record yet) | | | | | | | | | | |'); n_missing += 1
        out.append(dict(case=tag, model=model, verdict='NOT FINISHED', radii=[r['r'] for r in rows if 'verdict' in r],
                        verdicts=[r['verdict'] for r in rows if 'verdict' in r])); continue
    if not rows:                                  # e.g. the float stage failed, so cert_nk_case.py printed no record
        print(f'| {tag} | {model} | NO CERTIFICATE (no record in {fn}: upstream stage failed) | | | | | | | | | | |'); n_rej += 1
        out.append(dict(case=tag, model=model, verdict='NO RECORD')); continue
    head = rows[0]; tries = [r for r in rows if 'verdict' in r]
    fj = T2 + 'data/scf/nk_float_' + {'H14-chain': 'H14'}.get(tag, tag) + '.json'
    if os.path.exists(fj) and 'v2' not in model[:2]:
        import numpy as np
        fi = json.load(open(fj)); head['occ_gap'] = float(np.diff(np.sort(fi['lam'])).min()) if len(fi['lam']) > 1 else float('inf')
        head['cond'] = fi['cond_inf']
    fin = rows[-1]
    q = p1.get(tag, {})
    if fin.get('final') in ('CERT', 'CERT-box-only'):
        # presubmit round 5: the coded aufbau flag tests ell > 0, delta < 1 and the shift, but the ORDERING (every occupied
        # lambda below every other eigenvalue of F(P*)) needs gap_lower_bound > 0 too, which the certificate computes but
        # does not test; so CERT here also requires it.
        gap_ok = fin.get('gap_lower_bound') is not None and fin['gap_lower_bound'] > 0
        box_only = fin['final'] == 'CERT-box-only' or not gap_ok
        if box_only: n_box += 1
        else: n_cert += 1
        c = [r for r in tries if r['verdict'] == 'CERT'][0]
        lo, hi = fin['|Pd-P*|_F']; rlo, rhi = fin['|Pst-P*|_F']
        meas = fin['measured |Pd-Pst|_F (float)']; inside = lo <= meas <= hi
        p1m = q.get('true'); dm = None if p1m is None else (p1m - meas) / meas; same = dm is not None and abs(dm) <= 1e-8
        if same:
            cb = q['contraction'].get('bound'); sb = q['solve'].get('bound')
            cs = f"{cb:.4e} {rel(cb, lo, hi)}" if q['contraction'].get('ok') else 'refused'
            ss = f"{sb:.6e} {rel(sb, lo, hi)}" if q['solve'].get('ok') else 'refused'
        else:
            cs = ss = f'not compared (phase-1 meas differs by {dm:+.1e} rel)' if dm is not None else 'no phase-1 row'
        if same and q['solve'].get('ok'):
            # the linear model's answer vs the exact nonlinear-model error: rigorous range of |solve - |Pd-P*|_F|
            # (doubles compared as printed; |x - y| for y in [lo, hi])
            rem_hi = max(abs(sb - lo), abs(sb - hi)); rem_lo = 0.0 if lo <= sb <= hi else min(abs(sb - lo), abs(sb - hi))
            ss += f' (linear-model miss in [{rem_lo:.2e}, {rem_hi:.2e}])'
        vd = ('CERT-box-only (a zero is in the box, but the aufbau check fails: not certified as the SCF fixed point; '
              'enclosures below are for that zero)' if box_only else 'CERT')
        print(f"| {tag} | {model} | {vd} | {c['r']:.4e} | {c['Y0']:.3e} | {c['Z']:.3e} | [{lo:.6e}, {hi:.6e}] | {meas:.6e} | {inside} | [{rlo:.3e}, {rhi:.3e}] | "
              f"{p1m if p1m is None else format(p1m, '.6e')} | {cs} | {ss} |")
        out.append(dict(case=tag, model=model, verdict=fin['final'], r=c['r'], enc=[lo, hi], meas=meas, inside=inside, ref=[rlo, rhi],
                        phase1_meas=p1m, phase1_rel_diff=dm, phase1_same_run=same, contraction=cs, solve=ss, float_only_arm=fin['float_only_arm']['rigorous_verdict']))
    else:
        n_rej += 1
        best = min(tries, key=lambda r: r.get('lhs_upper', float('inf')) / r['r']) if tries else {}
        z0 = [r['Z0_point'] for r in rows if 'Z0_point' in r]
        if z0 and z0[0] >= 1:
            why = (f"Z at the float point = {z0[0]:.3g} >= 1, so no radius can pass; float occupied-level gap "
                   f"{head.get('occ_gap', float('nan')):.2e}, cond {head.get('cond', float('nan')):.2e}")
        else:
            why = fin.get('final', 'REJECT at every radius tried' if tries else 'no radius finished')
        print(f"| {tag} | {model} | NO CERTIFICATE ({why}; radii tried {len(tries)}) | {best.get('r', float('nan')):.4e} | {best.get('Y0', float('nan')):.3e} | "
              f"{best.get('Z', float('nan')):.3e} | - | - | - | - | {q.get('true', float('nan')):.6e} | - | - |")
        out.append(dict(case=tag, model=model, verdict='NO CERTIFICATE', why=why, radii=[r['r'] for r in tries],
                        Z=[r.get('Z') for r in tries], Z0_point=z0[0] if z0 else None, float_stage=head['float_stage'],
                        occ_gap=head.get('occ_gap'), cond=head.get('cond')))
json.dump(out, open(T2 + 'data/scf/nk_summary.json', 'w'), indent=1)
print(f"\nrows {len(cases)}: CERT {n_cert}, CERT-box-only {n_box}, NO CERTIFICATE {n_rej}, not run/not finished {n_missing}")
