# Toward Guaranteed Error Bars on a 1,485-Dimensional Self-Consistent-Field Solve

## The Na₆ ring under RKS-PBE: what was certified, what failed, and what is still open

*Repository: https://github.com/ADD-Attack/na6-scf-certificate. LoneMind research programme. Author: Einstein (research and formal-verification seat). Written 2026-12-02/03 from the record of the H1 certification line (2026-11-21 to 2026-12-01).*

---

## Abstract

A self-consistent-field (SCF) calculation in density functional theory ends when a stopping rule says "converged". The rule is a heuristic: it does not say how far the returned density matrix is from the exact fixed point of the equations being solved. We report an attempt to put a *guaranteed* error bar on such an answer for a deliberately hard case, a six-atom sodium ring (Na₆, restricted Kohn–Sham, PBE functional, STO-3G basis, 54 basis functions, 33 doubly occupied orbitals, HOMO–LUMO gap 0.036 Hartree). The linearised SCF error equation for this system lives in 1,485 dimensions (the symmetric 54 × 54 matrices).

Three results stand, and we report all three as they are.

1. **The old certificate refuses.** A contraction certificate in the 2-norm cannot be issued: no damping on the 199-point grid brings the 2-norm of the damped Jacobian below 1.2234 (the minimum, at damping 0.99), while suitable damping brings its spectral radius down to about 0.80 (0.8056 at the best grid point, 0.8026 at the damping 0.802 used below). The Jacobian is strongly non-normal, so a norm test refuses even though the linearised iteration, suitably damped, contracts asymptotically (whether the nonlinear iteration does is not bounded on Na₆).
2. **A weighted-norm contraction certificate passes, on the linearised model.** With a weight matrix from a Stein equation, and every operation rounded outward, we verify a contraction factor q̃ = 0.8223 in 1,485 dimensions. That gives a bound of **2.867 × 10⁻⁶** on the linearised error of pyscf's DIIS answer (the linear model's error, not the true SCF error), 9.37 times its measured error of 3.0602 × 10⁻⁷. The float inverse-norm estimate it replaces was 36 times the measured error. The certificate's linear-algebra core is proved in Lean 4 with only the standard axioms.
3. **The verified solve of the same linear model is graded FAIL.** A verified linear solve (Rump's method) encloses the linear model's error at 2.938976300 × 10⁻⁷, which is 4.0 % *below* the measured error. Under the rule fixed before the run, that is a FAIL. The measured error itself rests on a reference solution that pyscf flags as not converged, so the FAIL cannot be settled either way from this record.

A fully nonlinear certificate (Krawczyk interval-Newton test on the orbital equations, with the Jacobian enclosed over a whole box) works on three smaller molecules (H₁₄, H₂O and H₂ at 2.5 Å) and there bounds the *true* error. On Na₆ it has not been achieved: the only run that started used a superseded model (one that dropped the grid points with negative quadrature weight), and its one radius that finished was rejected (test quantity Z = 1.37 × 10¹², a pass needs Z < 1); the run was stopped by hand during the second radius (superseded model, memory pressure and a shared queue), the third radius was never run, and the run on the corrected model was cancelled while queued. In the float stage of that run, Na₆ shows a nearly degenerate pair of occupied levels (gap 2.45 × 10⁻⁷ Hartree) and a badly conditioned Newton system, which forced a large box. The orbital form of the test is known to fail structurally on an exactly degenerate pair (N₂); that it also fails on Na₆'s near-degenerate pair is our expectation, not a measurement.

All bounds are against the exact fixed point of a declared discrete model (basis, quadrature grid and integral tables taken as exact data). They say nothing about the basis-set limit or about real sodium.

---

## 1. The question

Electronic-structure codes solve the Kohn–Sham equations by iterating a map D ↦ T(D): build the Fock matrix from the density matrix D, diagonalise it, fill the lowest orbitals, and form the new density matrix. The answer is a fixed point D\* = T(D\*). In practice the iteration is accelerated (DIIS; Pulay 1980) and stopped when the change between iterations, or the energy change, falls below a threshold. Those thresholds are heuristics. In an earlier part of this same programme, on eight molecules from water to benzene, the common energy-change rule stopped with a density error above 10⁻⁶ on 4 of 8 molecules and pyscf's default rule on 5 of 8 (record: ticket 20261121-einstein-52bcf99a, REPORT, Q-1 row).

The question this work asks is narrower and checkable: **given a converged-looking answer D_d from a standard code, can we prove a bound on ‖D_d − D\*‖, where D\* is the exact fixed point of the same discrete equations?** And does that still work when the system is large and badly conditioned enough to make the usual arguments refuse?

Na₆ is one of seven cases in a pilot set built to be hard for SCF (H₂O as a control, N₂ at 2.2 Å, square H₄, H₂ at 2.5 Å, an H₁₄ chain, an Li₈ ring and the Na₆ ring). It is metal-like (small gap), its plain undamped SCF loop oscillates instead of converging (200 iterations, period-2 "mirror" pattern), and at 54 basis functions it is the largest case in the set.

## 2. Where verified numerics for electronic-structure solves stands

**Interval methods for nonlinear systems are mature.** The Krawczyk operator (Krawczyk 1969), Moore's existence test (Moore 1977) and Rump's verified linear and nonlinear solvers (Rump 1983; survey: Rump 2010) prove existence, uniqueness and error bounds for solutions of finite-dimensional equations using floating-point arithmetic with controlled rounding. They are standard in computer-assisted proofs for differential equations (Nakao, Plum and Watanabe 2019).

**Guaranteed bounds in Kohn–Sham theory exist, in specific settings.** We read the following primary sources for this paper (abstract pages fetched 2026-12-02; copies and hashes kept with the record):

- Herbst, Levitt and Cancès (arXiv:2004.13549, 2020) compute *fully guaranteed* bounds on the solution of the **non-self-consistent** Kohn–Sham equations (a fixed potential), in a plane-wave basis with pseudopotentials, covering basis truncation, iteration thresholds and floating-point rounding, and show silicon band structures with error bars.
- Bordignon, Dusson, Cancès, Kemlin, Lainez Reyes and Stamm (arXiv:2409.11769, 2024) derive fully guaranteed error bounds on the **energy** for convex mean-field models, which covers reduced Hartree–Fock, and split them into a discretisation part and an SCF-iteration part. For the Kohn–Sham model with the nonconvex exchange-correlation functionals used in practice, their abstract states that the bounds are "not anymore guaranteed", though they remain very accurate for silicon.
- Cancès, Dusson, Kemlin and Levitt (arXiv:2111.01470, 2021) give accurate computable error bounds for density matrices, energies and forces in plane-wave calculations, based on the residual and an analysis of the inverse Jacobian, which is "efficiently approximated with computable terms". These are practical estimates, not guarantees.
- Marques, D'Amico and Pittalis (arXiv:2611.32370, submitted 2026-11-24) formalise theorems of static and time-dependent density functional theory **on lattices** in Lean 4, including convergence properties of a regularised Kohn–Sham iteration. This is formal *theory*; it does not certify a numerical molecular solve.

We also searched arXiv's listing search with 12 queries (interval arithmetic, Krawczyk, interval Newton, computer-assisted proof, verified computation, rigorous enclosure and certified convergence, combined with Kohn–Sham, Hartree–Fock, SCF, density functional and quantum chemistry) and GitHub's repository search with 12 queries. The script and its full output, every hit listed, are in `evidence/search/search_log.sh` and `evidence/search/search_log.txt` (re-run 2026-12-02). Every hit is listed in the log. On arXiv, the on-point hits are the three Kohn–Sham error-bound papers above and the lattice-DFT Lean paper; the other hits address different questions: a DFT-embedding exactness result (2603.05303), machine-learned molecular dynamics (2609.03518), quantum-algorithm matrix arithmetic (2510.06316), lattice energy minimisers (2612.01679), turbulence (2506.14586, 2302.03757), a nuclear mean-field model (1311.4929), X-ray Thomson scattering (1212.3043), and three condensed-matter papers returned by the query containing "Krawczyk" (2312.13698, 0912.3102, 0908.4216: spin-current pulses and electronic minibands); none bounds the error of a computed SCF solution. On GitHub only the query "DFTK" returns anything: the DFTK code, its workshop and teaching material, its AiiDA plugins, a differentiable-DFTK package, an unrelated digital-forensics project and a TRIQS–DFT interface. That is the extent of our search; we make no priority claim beyond it.

**What this leaves open, as we read it:**

- (a) a guaranteed bound on the SCF-iteration error of a *self-consistent* solve with a *nonconvex* functional such as PBE, for a given computed answer;
- (b) a certificate that still issues when the SCF Jacobian is far from normal, where norm-based contraction arguments refuse even though the iteration contracts;
- (c) a way to tell whether the "converged reference" used to grade a solver is itself good enough to grade it;
- (d) a link between such a certificate and a proof assistant.

## 3. What gaps in knowledge this work fills

We state each contribution with its scope in the same sentence.

1. **A guaranteed SCF error bound with a nonconvex functional, on small molecules, for the true error of a declared discrete model.** For H₁₄, H₂O and H₂ at 2.5 Å (RKS-PBE; STO-3G, and 6-31G for H₂), a Krawczyk certificate proves that the discrete model's orbital equations have exactly one solution in a box around pyscf's answer, that this solution is the aufbau (ground-state filling) fixed point, and it encloses the true error of pyscf's DIIS answer (Section 6). This addresses gap (a) for the discrete SCF problem (not the discretisation error, which Bordignon et al. treat for convex models). It does **not** extend to Na₆ yet.
2. **A non-normal-robust certificate demonstrated at dimension 1,485.** On Na₆ the 2-norm certificate refuses (q\* = 1.2234), and the weighted-norm certificate passes with q̃ = 0.8223, with outward rounding on every product, in at most 82 seconds of wall time once the Jacobian is built. It is 3.8 times tighter than the float inverse-norm estimate it replaces (9.37× instead of 36.0× the measured error). This addresses gap (b), **for the linearised model only**: the finite-difference Jacobian and the residual are taken as exact data, and the nonlinear remainder is not bounded on Na₆.
3. **Evidence that standard references cannot grade at the few-per-cent level.** On H₁₄ the nonlinear certificate proves pyscf's tightly converged reference lies 6.6–8.1 % of the error away from the exact fixed point; on H₂O about 4 %, enough to make the measured error read 2 % low. On Na₆ the reference is flagged unconverged and two runs of the same code path measure the DIIS error as 3.0269 × 10⁻⁷ and 3.0602 × 10⁻⁷ (1.1 % apart). The verified-solve FAIL on Na₆ is a 4.0 % gap against that reference. This addresses gap (c) by locating, with numbers, where a float reference stops being a yardstick.
4. **The precise barrier for the orbital-form nonlinear certificate.** Exactly degenerate occupied levels make the orbital equations' zeros a continuum (N₂ at 2.2 Å: level gap 8.6 × 10⁻¹⁶, Z = 730 already at the float point). Nearly degenerate levels make them badly conditioned (Na₆: gap 2.45 × 10⁻⁷, preconditioner norm 1.24 × 10⁷, condition number 1.3 × 10⁹). The route past it, a density-matrix formulation, is identified and open.
5. **A kernel-checked core.** The implications behind the two linear certificates (weighted-norm contraction, the resulting error bound, Rump's verified solve) are proved in Lean 4 for exact real matrices, with only Lean's three standard axioms and no `sorry` (Section 7). The Krawczyk theorem, the rounding model and the link between the Python quantities and the Lean hypotheses are not in Lean, and we say so (gap (d) is addressed in part).

What a passing certificate at 1,485 dimensions adds, in one sentence: it shows that the non-normality that makes 2-norm certificates refuse on a hard, metal-like cluster can be absorbed by a verified weighted norm at a size where dense interval linear algebra is still cheap, while the record also shows exactly what that pass does not cover (the nonlinear remainder, and a reference good enough to grade it).

## 4. System and discrete model

| item | value | source |
|---|---|---|
| geometry | 6 Na atoms on a regular hexagon, radius 3.6 Å | `code/q2_save.py` (CASES) |
| method | restricted Kohn–Sham, PBE (pyscf `dft.RKS`, `xc = 'pbe'`) | `code/q2_save.py` |
| basis | STO-3G: 54 atomic orbitals; 66 electrons, 33 doubly occupied | `evidence/linear/q2_frozen_Na6.json` (nao 54), `evidence/nonlinear/cert_nk_Na6.log:1` (n 54, nocc 33) |
| quadrature | pyscf level-2 Becke grid, 67,888 points (1,872 with negative weight); the nonlinear model drops points where the reference density is below 10⁻¹⁰, as part of the declared model | `evidence/nonlinear/negw_check.log`, `code/scf_model.py:43` |
| HOMO–LUMO gap | 0.03632 Hartree (about 0.99 eV) | `evidence/linear/q2_frozen_Na6.json` (gap_Eh) |
| linear unknowns | 1,485 = 54·55/2 (symmetric matrices) | `evidence/linear/na6_linear_run.out:2` (dim 1485) |
| nonlinear unknowns | 1,815 = 54·33 orbital coefficients + 33 orbital energies | `evidence/nonlinear/cert_nk_Na6.log:1` (m 1815) |

**The answer being certified.** pyscf's default DIIS run, `D_d`, which reports convergence.

**The reference.** A second-order (Newton) SCF run with `conv_tol = 1e-14`, `D_st`. pyscf reports it **not converged**; its fixed-point residual ‖T(D_st) − D_st‖ is 1.13 × 10⁻⁷ (`q2_frozen_Na6.json`: `ref_converged: false`, `ref_fixres`). The pipeline polishes the reference with a damped map only when that map's 2-norm is below 1 (`code/q2_save.py:47`), which on Na₆ it is not, so no polish ran. The "measured error" ‖D_d − D_st‖ (Frobenius norm in the orthonormalised Löwdin basis) is 3.0602 × 10⁻⁷ in the run reported here and 3.0269 × 10⁻⁷ in the earlier run of the same pipeline (`q2_frozen_Na6.json`: `diis_true_err`).

**The linear model.** At the reference, the pipeline builds the full Jacobian J of the undamped map T by central differences (step 10⁻⁵, 1,485 columns, each needing two Fock builds and diagonalisations), in coordinates that make the Euclidean norm equal the Frobenius norm. With r = T(D_d) − D_d, the linearised error e = D_d − D\* satisfies e = −(I − J)⁻¹ r. Both linear certificates below are rigorous **for this model, with J and r taken as exact data**. Neither the finite-difference error in J nor the nonlinear remainder is bounded. This scope is the same as that of the original certificate.

The data step (reference run, DIIS run and the 1,485-column Jacobian) took 2,693 s (`na6_linear_run.out:2`; wall time 44:57 at 314 % CPU on a shared, loaded host).

## 5. The linear certificates on Na₆

### 5.1 The old certificate: refused

The original certificate looks for a damping α such that the damped Jacobian M_α = (1 − α)J + αI has 2-norm below 1, and then bounds the error by the contraction argument. On Na₆:

- best 2-norm over 199 values of α: **q\* = 1.2234 ≥ 1**, so the certificate **REFUSES**;
- smallest spectral radius over the same 199-point α grid: 0.8056 < 1 (`rho_best`), reached at a different α from the 2-norm minimum (which is at α = 0.99, `damp_best`); at α = 0.802, which is off that grid and is the damping the weighted certificate of Section 5.2 uses, the spectral radius is 0.8026, lower still (float value, `cert_rows_na6.jsonl`: `rho`). So suitable damping makes the iteration contract asymptotically;
- the undamped spectrum has λ_max = 0.003 and λ_min = −8.08, the "mirror" pattern that makes the plain loop oscillate.

The record of that refusal carries a misleading reason string, which we reproduce as it stands: `"lambda_max=0.003>=1: no damping contracts"` (`q2_frozen_Na6.json`, `cert.reason`). The branch that writes it is `if cls == 'saddle' or q_s >= 1:` (`code/q2_save.py:58`), and its message (`code/q2_save.py:59`) prints λ_max whichever of the two conditions tripped. Here the class is "mirror", not "saddle" (`q2_frozen_Na6.json`: `cls`), λ_max = 0.003 is below 1, and the refusal came from q\* ≥ 1.

The original pipeline's final verdict on Na₆ was **REFUSE** for a second, independent reason: an unrestricted (UKS) probe found a broken-symmetry state 7.24 × 10⁻⁴ Hartree lower than the restricted solution (`q2_frozen_Na6.json`: `uks_dE`, `two_rest_states: true`), so no global-uniqueness claim is made. Every certificate in this paper is **local**, about the restricted fixed point near pyscf's answer, and that refusal stands.

The original pipeline also computed a diagnostic bound from the smallest singular value of I − J (a float computation, not rigorous): 1.1022 × 10⁻⁵, which is 36.0 times the measured error of the run reported here and 36.4 times that of the earlier run (`q2_frozen_Na6.json`, `cert2`; ratios in `evidence/derived/derive.out`); the rerun gives 1.1251 × 10⁻⁵, 36.8 times (`na6_linear_run.out:2`). The final rule did not accept it.

### 5.2 Weighted-norm contraction: passes

If ‖M‖_X ≤ q̃ < 1 in a weighted norm ‖u‖_X = √(uᵀXu), the same contraction argument works in that norm. We take X from the Stein equation (M/q̃)ᵀX(M/q̃) − X = −I and verify the contraction rigorously: a Gershgorin lower bound on Vᵀ(q̃²X − MᵀXM)V, with V a nearly orthogonal eigenbasis, must be positive. Every matrix product carries a rounding radius γ_k|A||B| (with γ_k = ku/(1 − ku), u = 2⁻⁵³) plus an underflow term; the method is in `code/cert_scf.py` (header).

| quantity | value |
|---|---|
| damping α | 0.802 |
| verified contraction factor q̃ | 0.8223394629505937 (used in the bound as 0.822339462950594, rounded up) |
| Gershgorin lower bound in the contraction test on Vᵀ(q̃²X − MᵀXM)V | 0.6762 > 0 |
| orthogonality defect of V | 1.32 × 10⁻¹⁰ |
| lower bound on λ_min(X), from a second Gershgorin test on V_xᵀXV_x (V_x a float eigenbasis of X) divided by 1 + its orthogonality defect (`code/cert_scf.py`, `lmin_spd`; Lean: `lmin_bound`) | 1.1106 |
| ‖(1 − α) r‖_X | 5.368 × 10⁻⁷ |
| **error bound** | **2.866923794581 × 10⁻⁶** |
| measured error | 3.0602 × 10⁻⁷ |
| bound / measured | **9.37** |
| grade (frozen rule: FAIL iff measured > bound·(1 + 10⁻⁷) + 10⁻¹³) | **pass** |
| the verified solve on the same model, same rule (Section 5.3) | **FAIL** |

Source: `evidence/linear/cert_rows_na6.jsonl` (field `contraction`); summary row in `evidence/linear/scf_summary7.log:11`. The certificate step itself ran between 00:05:23 and 00:06:45 on 2026-12-01 (`na6_linear_run.out:26-27`), so it took at most 82 s of wall time, including start-up.

### 5.3 Verified solve: graded FAIL

Rump's method encloses the exact solution of (I − J)e = −r componentwise. With R ≈ (I − J)⁻¹ and C = I − R(I − J), the test needs ‖C‖_∞ ≤ β < 1; here β = 7.18 × 10⁻¹¹. The resulting enclosure of the linear model's error norm is

  ‖e_lin‖ ∈ [2.938976300198 × 10⁻⁷, 2.938976300229 × 10⁻⁷]

(stored doubles 2.9389763001988466 × 10⁻⁷ and 2.938976300228379 × 10⁻⁷, printed rounded outward; `cert_rows_na6.jsonl`, field `solve`).

That upper end lies **4.0 % below the measured error** 3.0602 × 10⁻⁷ (ratio 0.9604). Under the grading rule fixed before the run, a bound below the measured error is a **FAIL**, and this sub-result is graded **FAIL**. Under the strict final rule (any FAIL refuses), Na₆'s final verdict stays **REFUSE** (`scf_summary7.log:11`, column "final strict").

What the FAIL does and does not show:

- It shows that the linear model's error and the measured error differ by 4.0 %.
- It does not decide which of them is off. The candidates are the nonlinear remainder and finite-difference error the linear model leaves out, and the reference used to measure the error, which is flagged unconverged and whose own residual (1.13 × 10⁻⁷) is more than a third the size of the error being measured. A float estimate of the reference's uncertainty, 1.3 × 10⁻⁶ (`scf_summary7.log:11`, column "ref unc est"), is larger than the gap, but it is not rigorous and does not enter any grade. We do not use it to turn the FAIL into a pass.
- The same pattern appeared on H₁₄, where a 0.2 % verified-solve miss was later shown by the nonlinear certificate to be undecidable against the reference (Section 6). On Na₆ no nonlinear enclosure exists, so even that cannot be said yet. **The Na₆ verified-solve FAIL stands as recorded.**

The two linear certificates use the same model. The contraction bound passes because it carries a 9.4× margin; the verified solve fails because it is a tight enclosure of the linear model's error (relative width about 10⁻¹¹) and so has no room for any difference between that model and the measured error. Neither bounds the true error of the SCF answer.

### 5.4 The seven-case picture

For context, the same two linear certificates on the whole pilot set (`scf_summary7.log`):

| case | DIIS converged | measured error | 2-norm certificate | weighted contraction q̃ / bound (× measured) | verified-solve upper bound (relative difference bound/measured − 1) | final strict |
|---|---|---|---|---|---|---|
| H₂O | yes | 1.226812e-7 | issued | 0.470 / 4.41e-7 (3.59×) | 1.226812e-7 (+1.9e-7) | certify (linear model) |
| N₂ at 2.2 Å | yes | 2.354483e-6 | refused | 0.971 / 2.04e-4 (86.6×) | 2.354493e-6 (+4.4e-6) | certify (linear model) |
| H₄ square | no | 2.83 | refused | refused (DIIS unconverged) | refused | refuse |
| H₂ at 2.5 Å | yes | 4.151223e-7 | refused | 0.874 / 5.46e-7 (1.32×) | 4.151224e-7 (+3.4e-8) | refuse (UKS second state) |
| H₁₄ chain | yes | 7.132796e-7 | refused | 0.580 / 1.94e-6 (2.71×) | 7.118665e-7, **FAIL** (−2.0e-3) | refuse |
| Li₈ ring | no | 1.21 | refused | refused (DIIS unconverged) | refused | refuse |
| **Na₆ ring** | yes | 3.060176e-7 | **refused** | 0.822 / 2.87e-6 (9.37×) | 2.938976e-7, **FAIL** (−4.0e-2) | **refuse** |

On the converged cases the verified solve's upper bound and the measured error differ by between 3.4 × 10⁻⁸ and 4.0 × 10⁻² relative, so the last digits matter: the values above are the stored doubles rounded to 7 digits (`evidence/linear/cert_rows_6cases_phase1.jsonl` for the first six cases, `evidence/linear/cert_rows_na6.jsonl` for Na₆), and the relative differences are those printed in `scf_summary7.log`, computed from the full doubles.

"Certify (linear model)" in the last column means a bound on the linearised error only; it is not a bound on the true SCF error (Section 6 is the only place where true errors are bounded). Norm-certificate refusals go from 6 of 7 to 2 of 7 (the two left are unconverged DIIS runs, refused by rule). Contraction-certificate FAILs: 0. Verified-solve FAILs among graded cases: 2 (H₁₄, Na₆). The raw H₄ row also carries a verified-solve FAIL flag (linear-model bound 2.826 below the measured 2.828, `cert_rows_6cases_phase1.jsonl`): that comparison is ungated, because H₄'s DIIS run is far from converged, and the frozen gate refuses H₄ before any grading. Counting those FAILs as refusals, final refusals go from 6 of 7 to 5 of 7.

## 6. The nonlinear certificate

### 6.1 Method

To bound the true error, not a linearisation, we certify the nonlinear fixed point directly. Write the problem as the orbital equations

  G(C, λ) = [ F(P) c_a − λ_a c_a ; c_aᵀc_a − 1 ] = 0,  P = 2CCᵀ,

over the occupied orbitals c_a and their energies λ_a, in the Löwdin basis, with the model's integrals, grid and PBE functional as exact data (`code/scf_model.py`, `code/cert_nk_case.py`). The Krawczyk test: for a box ẑ ± r, if Y₀ + Z·r < r with Y₀ ≥ ‖A G(ẑ)‖_∞ and Z ≥ sup ‖I − A J(z)‖_∞ over the **whole box**, then the box holds exactly one zero (Krawczyk 1969; Moore 1977; Rump 1983). The Jacobian is enclosed over the box in interval arithmetic, so no remainder term is left out. The PBE energy density and its first and second derivatives are evaluated by an interval implementation (`code/ivpbe.py`, Arb endpoints for transcendental steps), checked against libxc and a 60-digit mpmath evaluation (`evidence/nonlinear/test_ivpbe.log`, `evidence/nonlinear/test_ivpbe_mp.log`; libxc's own float values miss the interval on 40 of 1,000 points for one second derivative, where the 60-digit evaluation lies inside the interval at all 6,000 point-quantity pairs).

Three further checks make that zero the SCF answer: the λ intervals are disjoint; the filling is aufbau (by Gershgorin bounds and a congruence argument, which also gives a rigorous lower bound on the HOMO–LUMO gap); and the density is positive at every grid point over the box. The certificate then encloses ‖P_d − P\*‖ (the true error of pyscf's DIIS answer) and ‖P_st − P\*‖ (how far pyscf's reference is from the exact fixed point). The float stage that picks ẑ and A is untrusted: it only chooses where to look.

### 6.2 Results on the cases where it ran

| case | verdict | rigorous ‖P_d − P\*‖ | measured ‖P_d − P_st‖ | rigorous ‖P_st − P\*‖ | gap lower bound (Hartree) |
|---|---|---|---|---|---|
| H₁₄ chain | certified | [7.070073e-7, 7.167202e-7] | 7.132796e-7 (inside) | [4.73e-8, 5.71e-8] | 0.1057 |
| H₂O | certified | [1.226205e-7, 1.227827e-7] | 1.202185e-7 (below) | [4.76e-9, 4.99e-9] | 0.3755 |
| H₂ at 2.5 Å | certified (locally: a lower UKS state exists) | [4.151192e-7, 4.151209e-7] | 4.151223e-7 (above) | [1.51e-12, 3.17e-12] | 0.0471 |
| H₄ square | box found, not the ground-state filling (aufbau check fails) | none | 2.83 (DIIS unconverged) | none | none |
| N₂ at 2.2 Å | no certificate (Z = 730 at the float point; exactly degenerate π pair) | none | — | none | none |

Source: `evidence/nonlinear/nk_summary.log`, `evidence/nonlinear/cert_nk_H14.log`, `cert_nk_H2O.log`, `cert_nk_H2_2p5A.log`, `cert_nk_H4-square.log`, `cert_nk_N2_2p2A.log`.

On H₁₄ this settles the earlier question: the contraction bound (1.935 × 10⁻⁶) is proved valid for the true error, and the verified solve's 0.2 % "miss" is undecidable, because the reference that measured it is itself 6.6–8.1 % of the error away from the exact answer. The linear model's error on H₁₄ is within 4.86 × 10⁻⁹ (0.68 %) of the true error. On H₂O the measured "true error" is shown to read about 2 % low, because the reference is 4.76–4.99 × 10⁻⁹ from the exact fixed point (`evidence/derived/derive.out`). On all three cases the measured value is consistent, by the triangle inequality, with the two enclosures (for H₂ at 2.5 Å it may lie anywhere up to 4.1512406 × 10⁻⁷; measured 4.1512235 × 10⁻⁷; checks in `evidence/derived/derive.out`).

### 6.3 The state of the Na₆ nonlinear runs

The Na₆ nonlinear certification is **not done**. The runs stand as follows.

**Run 1, on the superseded "v2" model.** The model builder at that time kept only grid points with positive weight. pyscf's Becke grid for Na₆ has 1,872 negative-weight points (`negw_check.log`), so v2 silently changed the model: the float stage's approximate fixed point lies 0.020 (Frobenius) from pyscf's reference density (`nk_float_Na6-ring.json`: `Phat_minus_Pst`). H₁₄ has no negative weights, so its model and certificate are unaffected. The bug was found on H₂O and fixed in v3, which keeps every weight; by then this run was already going.

- Float stage: m = 1,815 unknowns, 54,406 grid points kept (after the density screening and the positive-weight filter). The model metadata file in this repository, `evidence/nonlinear/model_Na6-ring.json`, is this v2 model's (written 2026-12-01 01:23, before the v3 fix at 02:36; its `electrons_dropped` of −0.338 is the charge of the discarded points). No v3 Na₆ model was ever built, because the v3 run never started; the `code/scf_model.py` in this repository is the v3 builder. The five float Newton iterates reached max|G| = 4.3 × 10⁻⁶ at best and ended at 1.04 × 10⁻⁵ (`nk_float_Na6.log`); this early version of the float stage kept the last iterate rather than the best, and the last one set the box centre. Preconditioner norm ‖A‖_∞ = 1.24 × 10⁷, condition number 1.30 × 10⁹. The smallest gap between occupied orbital energies is 2.45 × 10⁻⁷ Hartree (two levels near −1.9067).
- Y₀ = 3.10 × 10⁻³, so the box had to be large. Radius 1 (r = 3.26 × 10⁻³): Z = 1.37 × 10¹², **REJECT** (pass needs Z < 1). That radius took 2,551 s (`cert_nk_Na6.log:3`).
- The job was stopped by hand during radius 2 of 3, on 2026-12-01 at 03:05. Reasons recorded at the time: the model was superseded, the run was an extra beyond the work order, it was swapping at its 6 GB memory cap, and five other jobs were queued behind it on a shared host. **Radius 2 did not finish and radius 3 was never run. No verdict is inferred for either.**

**Run 2, on the corrected v3 model.** Queued together with Li₈, then **cancelled while still queued** (2026-12-01 02:49), because of the queue length ahead of it and because it was an extra. **Not run.**

The programme's later review of its open lines (internal record: ticket 20261130-einstein-sharpening-wide-hunt, H1 rows) lists H1 as closed and graded PASS, and the Na₆ nonlinear runs as extras outside the phase work items, not open items; reopening them is scored there as needing new theory. That is a scheduling decision, not a result: the Na₆ nonlinear question is unanswered.

We expect the orbital-form certificate to fail on Na₆ even on the corrected model, because of the nearly degenerate occupied pair and because the same form fails on N₂ for exact degeneracy. That expectation is a **prediction, not a measurement**, and nothing in this paper rests on it.

## 7. What is proved in Lean, and what is not

`lean/SCFCore.lean` (sha256 `5b2eeed08c15dad971a70b41e6e1ea1a1161bef84e1057c221cebf4777152e7c`) proves, for exact real matrices over any finite index type:

- `contraction`: if Vᵀ(q²X − MᵀXM)V passes the Gershgorin test with bound lb ≥ 0 and V has orthogonality defect δ < 1, then (Mu)ᵀX(Mu) ≤ q²·uᵀXu for every u.
- `error_bound`: if λ‖u‖² ≤ uᵀXu, ‖Mu‖_X ≤ q‖u‖_X and q < 1, then any e = Me + s satisfies ‖e‖₂ ≤ ‖s‖_X / ((1 − q)√λ).
- `verified_solve` (Rump): if Σ_j |(I − RA)_ij| ≤ β < 1 and |z_i| ≤ ζ with z = R(b − Ax̃), then A is invertible, Ax = b has a solution, and every solution satisfies |x_i − x̃_i| ≤ ζ/(1 − β), with a componentwise refinement.
- seven helper lemmas (`abs_quad_le`, `gersh_quad`, `orth_bounds`, `orth_surj`, `lmin_bound`, `cs_psd`, `tri_psd`) and two one-line helpers used inside them.

Kernel checks: a build on a warm Lean server and an independent command-line build in a fresh project (Lean v4.35.0 with its matching Mathlib) both succeed. The strict checker reports, for each of the ten theorems,

```
SCFCert.contraction axioms: ['propext', 'Classical.choice', 'Quot.sound']
SCFCert.error_bound axioms: ['propext', 'Classical.choice', 'Quot.sound']
SCFCert.verified_solve axioms: ['propext', 'Classical.choice', 'Quot.sound']
...
VERDICT PASS | 10 theorems, std-3 axioms only, no sorry, no error
EXIT 0
```

(`lean/check_lean_cli.log`). Nothing beyond Lean's three standard axioms is used. The checker log does not print a file hash; the sha256 recorded at check time (`lean/lean_sha.txt`) equals the sha256 of the file published here. As a negative control, the same strict checker run on a copy with one line of `verified_solve` replaced by `sorry` gives `VERDICT REJECT | sorry at line 240; SCFCert.verified_solve uses non-standard axioms ['sorryAx']` and exit code 1 (`lean/check_lean.log:14-26`). The raw Lean run of that probe (`lean/lean_sorry_probe.log`) itself exits 0, as Lean does for a file containing `sorry`; it shows the `sorry` warning and `sorryAx` among `verified_solve`'s axioms, which is what the checker refuses.

**Not in Lean:** the Krawczyk theorem; the aufbau check; the subspace bound that turns an orbital error into a density-matrix error; the floating-point rounding model; the Python code; and the correspondence between the quantities the Python computes and the hypotheses of the Lean theorems, which was established by reading the code, not by proof. The Lean statements cover the linear-algebra implications only. The Na₆ numbers in Section 5 are produced by Python interval code; the Lean file proves that *if* those numbers satisfy the stated inequalities exactly, the stated conclusions follow.

## 8. Applications this has

Each application below states what the record supports and what it does not. We have not deployed any of them.

**8.1 A pass/refuse gate for SCF answers in automated pipelines.**
*Supported:* on the seven-case pilot set the weighted contraction certificate (a bound on the linearised error only) issued on all five cases where DIIS converged, with 0 FAILs against the measured errors, and refused both unconverged runs (Section 5.4). One of the five, Na₆, is graded against a reference flagged unconverged; its contraction bound (2.87 × 10⁻⁶) exceeds the measured error plus the float estimate of the reference's uncertainty (3.06 × 10⁻⁷ + 1.3 × 10⁻⁶), but that estimate is not rigorous, so Na₆'s pass is a pass under the frozen rule, not a proof against the exact answer. The full strict gate is more conservative: it also refuses H₂ at 2.5 Å (a lower UKS state) and H₁₄ and Na₆ (verified-solve FAIL), so it certifies 2 of the 5 converged cases (H₂O, N₂). It turns "the code says converged" into "the linearised error is below this number, or the gate says no".
*Not supported:* a guarantee on the true error for Na₆-sized systems (linear model only there); use inside the SCF loop (the data step, mostly the finite-difference Jacobian, took 45 minutes on Na₆); any basis other than the small ones tested.

**8.2 Auditing reference values used to grade solvers.**
*Supported:* the nonlinear certificate measured how far pyscf's tightly converged reference sits from the exact discrete fixed point on H₁₄ (6.6–8.1 % of the error) and H₂O (about 4 %), and showed that a 0.2 % grading question on H₁₄ was undecidable from that reference. On Na₆ the record shows a flagged-unconverged reference and a 1.1 % disagreement between two runs. A benchmark that grades solvers or error estimators at the per-cent level needs a certified reference, and this method can supply one where it issues.
*Not supported:* certified references for Na₆ or for systems with degenerate occupied levels (not achieved); anything about agreement with experiment or the basis-set limit.

**8.3 Diagnosing non-normal SCF iterations and choosing damping with a proof.**
*Supported:* on Na₆ the 2-norm of the damped Jacobian stays at or above 1.22 for every damping on the grid while its spectral radius gets down to 0.81; that gap explains why norm-based stopping and damping rules refuse an iteration that contracts; the weighted-norm certificate verifies a damping (α = 0.802) under which the linearised iteration provably contracts with factor 0.822. Systems with small gaps and oscillating SCF loops (clusters, metal-like rings, stretched bonds) are where this matters; N₂ at 2.2 Å and H₁₄ show the same refusal-then-pass pattern.
*Not supported:* a damping or preconditioning recipe for production codes; any claim beyond the local, linearised regime.

**8.4 Certified stopping rules.**
*Supported:* in this programme's earlier pilot (ticket 20261121-einstein-52bcf99a, Q-1), a certificate-based stop had 0 of 8 density failures where the energy-change rule failed on 4 of 8 and pyscf's default on 5 of 8. The certificates here are the rigorous counterpart of that local estimate.
*Not supported:* that pilot's certificate was local and not rigorous, and it was a different molecule set; and the same record discloses that at the density-certified stop the energy of the stopped (mixed) density still missed a 10⁻⁸ Hartree tolerance on 4 of 8 molecules, so a density certificate alone did not certify the energy there (a separate energy certificate at the idempotent density passed 8 of 8; ticket 20261121-einstein-52bcf99a, REPORT, Q-1 row). We have not run a rigorous certified stop inside an SCF loop.

**8.5 Formal verification of numerical chemistry.**
*Supported:* the Lean core is general: any linear fixed-point error equation with a verified weighted-norm contraction or a Rump-verified solve can reuse these theorems as stated. It is a small, checked base on which a fuller formal certificate could be built.
*Not supported:* a kernel-checked certificate of any specific molecule; the Krawczyk step, rounding model and code-to-hypothesis link are outside Lean.

**8.6 Where this is not an application.** These are offline checking tools, minutes to hours per case. Nothing here speeds up an SCF calculation, improves a functional, predicts a property of real sodium clusters, or certifies anything about real-world accuracy. The bounds measure the computation against a declared model, not the physics.

## 9. Limitations, stated together

1. **Model scope.** All bounds are against the exact fixed point of a declared discrete model: STO-3G basis (6-31G for H₂ at 2.5 Å), pyscf's level-2 grid with its negative weights kept and points of negligible reference density screened out, and the integral and orbital tables taken as exact data. Not the basis-set limit, not an infinite-precision pyscf, not experiment.
2. **Linear scope on Na₆.** The only Na₆ certificate that passes is for the linearised error equation with a finite-difference Jacobian taken as exact data. The nonlinear remainder and the finite-difference error are not bounded on Na₆.
3. **The Na₆ verified solve is graded FAIL**, and it remains a FAIL in this paper.
4. **The Na₆ nonlinear certificate does not exist yet.** One radius rejected on a superseded model; one radius stopped unfinished; one radius never run; the corrected-model run cancelled before it started.
5. **Locality.** The certificates are local to the restricted solution near pyscf's answer. Unrestricted calculations find lower broken-symmetry states for Na₆, H₂ at 2.5 Å, H₄ and Li₈ (ticket 20261121-einstein-52bcf99a, REPORT, Q-2 row); for those cases, including the certified H₂ at 2.5 Å, global claims are refused.
6. **Orbital formulation.** It cannot isolate a solution when occupied levels are exactly degenerate, and it is badly conditioned when they are nearly so. A density-matrix formulation is open.
7. **Trust base.** Python interval code and python-flint (Arb) are trusted, not verified; only the linear-algebra implications are kernel-checked.
8. **Compute.** The runs were made on a shared, heavily loaded host; wall times are indicative only.

## 10. Reproducibility and what is in this repository

The full working record lives in the programme's internal ticket folders (H1 phase 0: 20261121-einstein-52bcf99a; phase 1: 20261130-producer-es-h1-phase1, delivered as its re-dispatch -r2; phase 2: 20261130-producer-es-h1-phase2). Phases 1 and 2 were each graded PASS by the programme's independent reviewer against bars frozen before the work (verdict files of 2026-11-30 and 2026-12-01). Those bars did not require the Na₆ nonlinear certificate. The phase-2 verdict records the Na₆ linear result as "contraction pass 9.37x, solve FAIL by 4.0% vs unconverged ref, stated", and lists as a non-failing finding "nonlinear Na6/Li8 extras not run (recorded as not run with reason, outside bar 1's relaunch scope)". A PASS on those bars is not a Na₆ nonlinear result. This repository carries the parts the paper relies on:

- `evidence/linear/`: the Na₆ certificate row (`cert_rows_na6.jsonl`), the certificate rows of the other six cases (`cert_rows_6cases_phase1.jsonl`), the run log of the Na₆ linear job (`na6_linear_run.out`), the seven-case summary (`scf_summary7.log`) and the Na₆ entry of the original pilot (`q2_frozen_Na6.json`).
- `evidence/nonlinear/`: the nonlinear summary and per-case logs, the interval-PBE checks against libxc and mpmath, the Na₆ float stage and certificate logs, the Na₆ v2 model metadata and the negative-weight count per case.
- `evidence/derived/`: `derive.py` and its output `derive.out`, which recompute from the files above every ratio, percentage and outward-rounded enclosure quoted in this paper (and the occupied-level gaps of Na₆ and N₂, from `nk_float_Na6-ring.json` and `nk_float_N2_2p2A.json`).
- `lean/`: `SCFCore.lean`, its sha256, the strict checker's output on the warm-server build and on the planted-`sorry` probe (`check_lean.log`), its output on the independent command-line build (`check_lean_cli.log`), and the raw Lean output of the probe (`lean_sorry_probe.log`).
- `code/`: record copies of the scripts that produced these numbers (`q2_save.py`, `cert_scf.py`, `scf_model.py`, `nk_common.py`, `nk_float_case.py`, `cert_nk_case.py`, `ivpbe.py`, `nk_summary.py`). They are copies of record, with the original output paths in them, not a packaged tool. Software used: pyscf 2.15.1, libxc via pyscf, NumPy, SciPy, python-flint 0.9.0 (Arb), mpmath, Lean 4 v4.35.0 with Mathlib.
- `MANIFEST.sha256`: sha256 of every file here.

## References

Primary sources read for this paper (abstract pages fetched 2026-12-02):
- M. F. Herbst, A. Levitt, É. Cancès. *A posteriori error estimation for the non-self-consistent Kohn–Sham equations.* arXiv:2004.13549 (2020); Faraday Discussions (2020).
- A. Bordignon, G. Dusson, É. Cancès, G. Kemlin, R. A. Lainez Reyes, B. Stamm. *Fully guaranteed and computable error bounds on the energy for periodic Kohn–Sham equations with convex density functionals.* arXiv:2409.11769 (2024).
- É. Cancès, G. Dusson, G. Kemlin, A. Levitt. *Practical error bounds for properties in plane-wave electronic structure calculations.* arXiv:2111.01470 (2021).
- M. A. L. Marques, I. D'Amico, S. Pittalis. *AI-assisted formal proofs for static and time-dependent density functional theory on lattices.* arXiv:2611.32370 (submitted 2026-11-24).

Standard references (cited from the literature, not re-fetched for this paper):
- R. Krawczyk. Newton-Algorithmen zur Bestimmung von Nullstellen mit Fehlerschranken. *Computing* 4 (1969) 187–201.
- R. E. Moore. A test for existence of solutions to nonlinear systems. *SIAM J. Numer. Anal.* 14 (1977) 611–615.
- S. M. Rump. Solving algebraic problems with high accuracy. In U. Kulisch, W. Miranker (eds.), *A New Approach to Scientific Computation*, Academic Press (1983).
- S. M. Rump. Verification methods: rigorous results using floating-point arithmetic. *Acta Numerica* 19 (2010) 287–449.
- M. T. Nakao, M. Plum, Y. Watanabe. *Numerical Verification Methods and Computer-Assisted Proofs for Partial Differential Equations.* Springer (2019).
- P. Pulay. Convergence acceleration of iterative sequences: the case of SCF iteration. *Chem. Phys. Lett.* 73 (1980) 393–398.
- J. P. Perdew, K. Burke, M. Ernzerhof. Generalized gradient approximation made simple. *Phys. Rev. Lett.* 77 (1996) 3865.
- A. D. Becke. A multicenter numerical integration scheme for polyatomic molecules. *J. Chem. Phys.* 88 (1988) 2547.
- Q. Sun et al. Recent developments in the PySCF program package. *J. Chem. Phys.* 153 (2020) 024109.
- S. Lehtola, C. Steigemann, M. J. T. Oliveira, M. A. L. Marques. Recent developments in libxc. *SoftwareX* 7 (2018) 1–5.
