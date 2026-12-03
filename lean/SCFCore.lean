import Mathlib

/-!
# SCF certificate, linear-algebra core (ticket 20261130-producer-es-h1-phase2, bar 3)

Kernel-checked versions of the two certificates in `cert_scf.py` / `cert_nk.py`:
* (A) weighted-norm contraction: Gershgorin + near-orthogonal change of basis ⇒ `‖M u‖_X ≤ q ‖u‖_X`,
  then the error bound `‖e‖₂ ≤ ‖s‖_X / ((1 - q) √λ)` for `e = M e + s`.
* (B) Rump's verified solve: `Σ_j |(1 - R A)_ij| ≤ β < 1` ⇒ `A` invertible and the componentwise enclosure.
The Python checks the numeric hypotheses in outward-rounded interval arithmetic; these theorems say the hypotheses imply
the conclusions for exact real matrices.
-/

open Matrix Finset

namespace SCFCert

variable {n : Type*} [Fintype n]

/-- Core inequality: for a symmetric real matrix, `|wᵀ E w| ≤ Σ_i w_i² Σ_j |E_ij|`. -/
theorem abs_quad_le (E : Matrix n n ℝ) (hE : Eᵀ = E) (w : n → ℝ) :
    |w ⬝ᵥ (E *ᵥ w)| ≤ ∑ i, w i ^ 2 * ∑ j, |E i j| := by
  have hs : ∀ i j, E j i = E i j := fun i j => by
    have := congrFun (congrFun hE i) j; simpa [transpose_apply] using this
  have key : ∀ i j, |w i * (E i j * w j)| ≤ |E i j| * w i ^ 2 / 2 + |E i j| * w j ^ 2 / 2 := by
    intro i j
    rw [abs_mul, abs_mul]
    have h1 : |w i| * |w j| ≤ (w i ^ 2 + w j ^ 2) / 2 := by
      nlinarith [sq_nonneg (|w i| - |w j|), sq_abs (w i), sq_abs (w j)]
    have h2 := mul_le_mul_of_nonneg_left h1 (abs_nonneg (E i j))
    nlinarith [h2]
  calc |w ⬝ᵥ (E *ᵥ w)| = |∑ i, ∑ j, w i * (E i j * w j)| := by
        simp [dotProduct, mulVec, Finset.mul_sum]
    _ ≤ ∑ i, ∑ j, |w i * (E i j * w j)| :=
        (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun i _ => abs_sum_le_sum_abs _ _)
    _ ≤ ∑ i, ∑ j, (|E i j| * w i ^ 2 / 2 + |E i j| * w j ^ 2 / 2) :=
        sum_le_sum fun i _ => sum_le_sum fun j _ => key i j
    _ = ∑ i, ∑ j, |E i j| * w i ^ 2 / 2 + ∑ i, ∑ j, |E i j| * w j ^ 2 / 2 := by
        rw [← Finset.sum_add_distrib]; exact sum_congr rfl fun i _ => Finset.sum_add_distrib
    _ = ∑ i, ∑ j, |E i j| * w i ^ 2 / 2 + ∑ i, ∑ j, |E i j| * w i ^ 2 / 2 := by
        congr 1
        rw [Finset.sum_comm]
        exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by rw [hs]
    _ = ∑ i, w i ^ 2 * ∑ j, |E i j| := by
        rw [← two_mul, Finset.mul_sum]
        refine sum_congr rfl fun i _ => ?_
        rw [Finset.mul_sum, Finset.mul_sum]
        refine sum_congr rfl fun j _ => ?_
        ring


/-- `(V w)ᵀ Y (V w) = wᵀ (Vᵀ Y V) w`. -/
theorem quad_conj (V Y : Matrix n n ℝ) (w : n → ℝ) :
    (V *ᵥ w) ⬝ᵥ (Y *ᵥ (V *ᵥ w)) = w ⬝ᵥ ((Vᵀ * Y * V) *ᵥ w) := by
  rw [← mulVec_mulVec, ← mulVec_mulVec, dotProduct_mulVec w Vᵀ, vecMul_transpose]

theorem transpose_conj (V Y : Matrix n n ℝ) (hY : Yᵀ = Y) : (Vᵀ * Y * V)ᵀ = Vᵀ * Y * V := by
  rw [transpose_mul, transpose_mul, transpose_transpose, hY, Matrix.mul_assoc]

variable [DecidableEq n]

/-- Gershgorin lower bound on a quadratic form: if every row has `μ + Σ_{j≠i} |B_ij| ≤ B_ii` (B symmetric),
then `wᵀ B w ≥ μ ‖w‖²`.  This is `gersh_lo` in `cert_scf.py` (with the radius terms folded into the hypothesis). -/
theorem gersh_quad (B : Matrix n n ℝ) (hB : Bᵀ = B) (μ : ℝ)
    (h : ∀ i, μ + ∑ j ∈ univ.erase i, |B i j| ≤ B i i) (w : n → ℝ) :
    μ * (w ⬝ᵥ w) ≤ w ⬝ᵥ (B *ᵥ w) := by
  obtain ⟨E, hE⟩ : ∃ E : Matrix n n ℝ, ∀ i j, E i j = if i = j then 0 else B i j :=
    ⟨Matrix.of fun i j => if i = j then 0 else B i j, fun _ _ => rfl⟩
  have hEt : Eᵀ = E := by
    ext i j
    rw [transpose_apply, hE, hE]
    by_cases hij : i = j
    · subst hij; rfl
    · rw [if_neg (Ne.symm hij), if_neg hij]
      have := congrFun (congrFun hB i) j
      rw [transpose_apply] at this
      exact this
  have hrowE : ∀ i, ∑ j, B i j * w j = B i i * w i + ∑ j, E i j * w j := by
    intro i
    have e1 : B i i * w i + ∑ j ∈ univ.erase i, B i j * w j = ∑ j, B i j * w j :=
      Finset.add_sum_erase univ (fun j => B i j * w j) (mem_univ i)
    have e2 : E i i * w i + ∑ j ∈ univ.erase i, E i j * w j = ∑ j, E i j * w j :=
      Finset.add_sum_erase univ (fun j => E i j * w j) (mem_univ i)
    rw [← e1, ← e2, hE i i, if_pos rfl, zero_mul, zero_add]
    congr 1
    exact sum_congr rfl fun j hj => by rw [hE, if_neg (Ne.symm (ne_of_mem_erase hj))]
  have habsE : ∀ i, ∑ j, |E i j| = ∑ j ∈ univ.erase i, |B i j| := by
    intro i
    have e3 : |E i i| + ∑ j ∈ univ.erase i, |E i j| = ∑ j, |E i j| :=
      Finset.add_sum_erase univ (fun j => |E i j|) (mem_univ i)
    rw [← e3, hE i i, if_pos rfl, abs_zero, zero_add]
    exact sum_congr rfl fun j hj => by rw [hE, if_neg (Ne.symm (ne_of_mem_erase hj))]
  have hsplit : w ⬝ᵥ (B *ᵥ w) = ∑ i, B i i * w i ^ 2 + w ⬝ᵥ (E *ᵥ w) := by
    simp only [dotProduct, mulVec]
    rw [← Finset.sum_add_distrib]
    refine sum_congr rfl fun i _ => ?_
    rw [hrowE i]; ring
  have hq := neg_abs_le (w ⬝ᵥ (E *ᵥ w))
  have hb := abs_quad_le E hEt w
  rw [hsplit]
  have : μ * (w ⬝ᵥ w) ≤ ∑ i, B i i * w i ^ 2 - ∑ i, w i ^ 2 * ∑ j, |E i j| := by
    rw [← Finset.sum_sub_distrib, dotProduct, Finset.mul_sum]
    refine sum_le_sum fun i _ => ?_
    rw [habsE i]
    have h1 := h i
    have h2 : 0 ≤ w i ^ 2 := sq_nonneg _
    nlinarith [mul_le_mul_of_nonneg_left h1 h2]
  linarith

/-- Near-orthogonal basis: if `Σ_j |(VᵀV - I)_ij| ≤ δ` for every row, then `|‖V w‖² - ‖w‖²| ≤ δ ‖w‖²`
(`orth_defect` in `cert_scf.py`). -/
theorem orth_bounds (V : Matrix n n ℝ) (δ : ℝ) (h : ∀ i, ∑ j, |(Vᵀ * V - 1) i j| ≤ δ) (w : n → ℝ) :
    |(V *ᵥ w) ⬝ᵥ (V *ᵥ w) - w ⬝ᵥ w| ≤ δ * (w ⬝ᵥ w) := by
  have hid : (V *ᵥ w) ⬝ᵥ (V *ᵥ w) - w ⬝ᵥ w = w ⬝ᵥ ((Vᵀ * V - 1) *ᵥ w) := by
    have := quad_conj V 1 w
    rw [one_mulVec, Matrix.mul_one] at this
    rw [this, sub_mulVec, one_mulVec, dotProduct_sub]
  have hsym : (Vᵀ * V - 1)ᵀ = Vᵀ * V - 1 := by
    rw [transpose_sub, transpose_mul, transpose_transpose, transpose_one]
  rw [hid]
  refine (abs_quad_le _ hsym w).trans ?_
  rw [dotProduct, Finset.mul_sum]
  refine sum_le_sum fun i _ => ?_
  have := mul_le_mul_of_nonneg_left (h i) (sq_nonneg (w i))
  nlinarith [this]

/-- A matrix with orthogonality defect `δ < 1` is invertible: every vector is `V w` for some `w`. -/
theorem orth_surj (V : Matrix n n ℝ) (δ : ℝ) (hδ : δ < 1) (h : ∀ i, ∑ j, |(Vᵀ * V - 1) i j| ≤ δ) :
    Function.Surjective V.mulVec := by
  have hinj : Function.Injective V.mulVec := by
    intro a b hab
    have hz : V *ᵥ (a - b) = 0 := by rw [mulVec_sub, hab, sub_self]
    have hb := orth_bounds V δ h (a - b)
    rw [hz, zero_dotProduct, zero_sub, abs_neg] at hb
    have h0 : 0 ≤ (a - b) ⬝ᵥ (a - b) := dotProduct_self_star_nonneg (a - b)
    have hle : (a - b) ⬝ᵥ (a - b) ≤ 0 := by
      rw [abs_of_nonneg h0] at hb; nlinarith
    have : (a - b) ⬝ᵥ (a - b) = 0 := le_antisymm hle h0
    rw [dotProduct_self_eq_zero] at this
    exact sub_eq_zero.mp this
  exact (Matrix.mulVec_surjective_iff_isUnit.mpr (Matrix.mulVec_injective_iff_isUnit.mp hinj))

/-- λ_min conversion (`lmin_spd` in `cert_scf.py`): Gershgorin bound `lb ≥ 0` on `VᵀXV` plus orthogonality
defect `δ < 1` give `uᵀ X u ≥ lb/(1+δ) ‖u‖²` for every `u`. -/
theorem lmin_bound (X V : Matrix n n ℝ) (hX : Xᵀ = X) (lb δ : ℝ) (hlb : 0 ≤ lb) (hδ0 : 0 ≤ δ) (hδ : δ < 1)
    (hG : ∀ i, lb + ∑ j ∈ univ.erase i, |(Vᵀ * X * V) i j| ≤ (Vᵀ * X * V) i i)
    (hO : ∀ i, ∑ j, |(Vᵀ * V - 1) i j| ≤ δ) (u : n → ℝ) :
    lb / (1 + δ) * (u ⬝ᵥ u) ≤ u ⬝ᵥ (X *ᵥ u) := by
  obtain ⟨w, rfl⟩ := orth_surj V δ hδ hO u
  rw [quad_conj]
  have hg := gersh_quad _ (transpose_conj V X hX) lb hG w
  have ho := orth_bounds V δ hO w
  have hup : (V *ᵥ w) ⬝ᵥ (V *ᵥ w) ≤ (1 + δ) * (w ⬝ᵥ w) := by
    have := le_abs_self ((V *ᵥ w) ⬝ᵥ (V *ᵥ w) - w ⬝ᵥ w); nlinarith
  have hpos : 0 < 1 + δ := by linarith
  calc lb / (1 + δ) * ((V *ᵥ w) ⬝ᵥ (V *ᵥ w)) ≤ lb / (1 + δ) * ((1 + δ) * (w ⬝ᵥ w)) :=
        mul_le_mul_of_nonneg_left hup (div_nonneg hlb hpos.le)
    _ = lb * (w ⬝ᵥ w) := by field_simp
    _ ≤ _ := hg

/-- Weighted-norm contraction (`cert_contraction` in `cert_scf.py`): if `Vᵀ (q² X - Mᵀ X M) V` passes the
Gershgorin test with bound `lb ≥ 0` and `V` has orthogonality defect `δ < 1`, then `‖M u‖_X² ≤ q² ‖u‖_X²`. -/
theorem contraction (X M V : Matrix n n ℝ) (hX : Xᵀ = X) (q lb δ : ℝ) (hlb : 0 ≤ lb) (hδ : δ < 1)
    (hG : ∀ i, lb + ∑ j ∈ univ.erase i, |(Vᵀ * (q ^ 2 • X - Mᵀ * X * M) * V) i j|
        ≤ (Vᵀ * (q ^ 2 • X - Mᵀ * X * M) * V) i i)
    (hO : ∀ i, ∑ j, |(Vᵀ * V - 1) i j| ≤ δ) (u : n → ℝ) :
    (M *ᵥ u) ⬝ᵥ (X *ᵥ (M *ᵥ u)) ≤ q ^ 2 * (u ⬝ᵥ (X *ᵥ u)) := by
  have hY : (q ^ 2 • X - Mᵀ * X * M)ᵀ = q ^ 2 • X - Mᵀ * X * M := by
    rw [transpose_sub, transpose_smul, hX, transpose_conj M X hX]
  obtain ⟨w, rfl⟩ := orth_surj V δ hδ hO u
  have hg := gersh_quad _ (transpose_conj V _ hY) lb hG w
  have h0 : 0 ≤ (V *ᵥ w) ⬝ᵥ ((q ^ 2 • X - Mᵀ * X * M) *ᵥ (V *ᵥ w)) := by
    have hw : 0 ≤ w ⬝ᵥ w := dotProduct_self_star_nonneg w
    rw [quad_conj]; exact le_trans (mul_nonneg hlb hw) hg
  have hMM : (V *ᵥ w) ⬝ᵥ ((Mᵀ * X * M) *ᵥ (V *ᵥ w)) = (M *ᵥ (V *ᵥ w)) ⬝ᵥ (X *ᵥ (M *ᵥ (V *ᵥ w))) :=
    (quad_conj M X _).symm
  rw [sub_mulVec, smul_mulVec, dotProduct_sub, dotProduct_smul, smul_eq_mul, hMM] at h0
  linarith

/-- Cauchy–Schwarz for a symmetric positive-semidefinite form. -/
theorem cs_psd (X : Matrix n n ℝ) (hX : Xᵀ = X) (hpsd : ∀ v, 0 ≤ v ⬝ᵥ (X *ᵥ v)) (u v : n → ℝ) :
    (u ⬝ᵥ (X *ᵥ v)) ^ 2 ≤ (u ⬝ᵥ (X *ᵥ u)) * (v ⬝ᵥ (X *ᵥ v)) := by
  have hsym : v ⬝ᵥ (X *ᵥ u) = u ⬝ᵥ (X *ᵥ v) := by
    rw [dotProduct_mulVec, ← mulVec_transpose, hX, dotProduct_comm]
  have hq : ∀ t : ℝ, 0 ≤ (v ⬝ᵥ (X *ᵥ v)) * (t * t) + 2 * (u ⬝ᵥ (X *ᵥ v)) * t + u ⬝ᵥ (X *ᵥ u) := by
    intro t
    have := hpsd (u + t • v)
    simp only [mulVec_add, mulVec_smul, dotProduct_add, add_dotProduct, dotProduct_smul, smul_dotProduct,
      smul_eq_mul, hsym] at this
    nlinarith [this]
  have := discrim_le_zero hq
  unfold discrim at this
  nlinarith [this]

/-- Triangle inequality for the X-seminorm. -/
theorem tri_psd (X : Matrix n n ℝ) (hX : Xᵀ = X) (hpsd : ∀ v, 0 ≤ v ⬝ᵥ (X *ᵥ v)) (u v : n → ℝ) :
    Real.sqrt ((u + v) ⬝ᵥ (X *ᵥ (u + v))) ≤ Real.sqrt (u ⬝ᵥ (X *ᵥ u)) + Real.sqrt (v ⬝ᵥ (X *ᵥ v)) := by
  have hsym : v ⬝ᵥ (X *ᵥ u) = u ⬝ᵥ (X *ᵥ v) := by
    rw [dotProduct_mulVec, ← mulVec_transpose, hX, dotProduct_comm]
  have hu := hpsd u; have hv := hpsd v
  have hcs := cs_psd X hX hpsd u v
  have hexp : (u + v) ⬝ᵥ (X *ᵥ (u + v)) = u ⬝ᵥ (X *ᵥ u) + 2 * (u ⬝ᵥ (X *ᵥ v)) + v ⬝ᵥ (X *ᵥ v) := by
    simp only [mulVec_add, dotProduct_add, add_dotProduct, hsym]; ring
  have hsu := Real.sq_sqrt hu; have hsv := Real.sq_sqrt hv
  have hcross : u ⬝ᵥ (X *ᵥ v) ≤ Real.sqrt (u ⬝ᵥ (X *ᵥ u)) * Real.sqrt (v ⬝ᵥ (X *ᵥ v)) := by
    rw [← Real.sqrt_mul hu]
    exact Real.le_sqrt_of_sq_le hcs
  rw [Real.sqrt_le_left (by positivity)]
  · rw [hexp]; nlinarith [hcross]

/-- Error bound of the contraction certificate: with `λ ‖u‖² ≤ ‖u‖_X²`, `‖M u‖_X ≤ q ‖u‖_X`, `q < 1`, any `e`
with `e = M e + s` satisfies `‖e‖₂ ≤ ‖s‖_X / ((1 - q) √λ)`.  (In `cert_scf.py`: `e` = DIIS error,
`M = (1-a) J + a I`, `s = -(1-a) r`.) -/
theorem error_bound (X M : Matrix n n ℝ) (hX : Xᵀ = X) (lam q : ℝ) (hlam0 : 0 < lam) (hq0 : 0 ≤ q) (hq : q < 1)
    (hlam : ∀ u, lam * (u ⬝ᵥ u) ≤ u ⬝ᵥ (X *ᵥ u))
    (hcon : ∀ u, (M *ᵥ u) ⬝ᵥ (X *ᵥ (M *ᵥ u)) ≤ q ^ 2 * (u ⬝ᵥ (X *ᵥ u)))
    (e s : n → ℝ) (hfix : e = M *ᵥ e + s) :
    Real.sqrt (e ⬝ᵥ e) ≤ Real.sqrt (s ⬝ᵥ (X *ᵥ s)) / ((1 - q) * Real.sqrt lam) := by
  have hpsd : ∀ v, 0 ≤ v ⬝ᵥ (X *ᵥ v) := fun v =>
    le_trans (mul_nonneg hlam0.le (dotProduct_self_star_nonneg v)) (hlam v)
  set N : (n → ℝ) → ℝ := fun v => Real.sqrt (v ⬝ᵥ (X *ᵥ v)) with hN
  have hMe : N (M *ᵥ e) ≤ q * N e := by
    simp only [hN]
    rw [← Real.sqrt_sq hq0, ← Real.sqrt_mul (sq_nonneg q)]
    exact Real.sqrt_le_sqrt (hcon e)
  have htri : N e ≤ N (M *ᵥ e) + N s := by
    have := tri_psd X hX hpsd (M *ᵥ e) s
    simp only [hN]; rw [← hfix] at this; exact this
  have hNe : (1 - q) * N e ≤ N s := by nlinarith
  have hl : Real.sqrt lam * Real.sqrt (e ⬝ᵥ e) ≤ N e := by
    rw [← Real.sqrt_mul hlam0.le]; exact Real.sqrt_le_sqrt (hlam e)
  have hsl : 0 < Real.sqrt lam := Real.sqrt_pos.mpr hlam0
  have h1q : 0 < 1 - q := by linarith
  rw [le_div_iff₀ (mul_pos h1q hsl)]
  nlinarith [Real.sqrt_nonneg (e ⬝ᵥ e)]

/-- Rump's verified linear solve (`cert_solve` in `cert_scf.py`): with `C = I - R A`, every row
`Σ_j |C_ij| ≤ β < 1`, `z = R (b - A x̃)`, `|z_i| ≤ ζ`: `A` is invertible, `A x = b` has a solution, and every
solution satisfies `|x_i - x̃_i| ≤ ζ/(1-β)` and `|x_i - x̃_i| ≤ |z_i| + (Σ_j |C_ij|) ζ/(1-β)`. -/
theorem verified_solve (A R : Matrix n n ℝ) (b xt z : n → ℝ) (β ζ : ℝ)
    (hβ : ∀ i, ∑ j, |(1 - R * A) i j| ≤ β) (hβ1 : β < 1)
    (hz : z = R *ᵥ (b - A *ᵥ xt)) (hζ : ∀ i, |z i| ≤ ζ) :
    IsUnit A ∧ (∃ x, A *ᵥ x = b) ∧
      ∀ x, A *ᵥ x = b → ∀ i, |x i - xt i| ≤ ζ / (1 - β) ∧
        |x i - xt i| ≤ |z i| + (∑ j, |(1 - R * A) i j|) * (ζ / (1 - β)) := by
  set C := 1 - R * A with hC
  -- row bound: |(C d)_i| ≤ (Σ_j |C_ij|) ‖d‖∞
  have hrow : ∀ (d : n → ℝ) i, |(C *ᵥ d) i| ≤ (∑ j, |C i j|) * ‖d‖ := by
    intro d i
    simp only [mulVec, dotProduct]
    refine (abs_sum_le_sum_abs _ _).trans ?_
    rw [Finset.sum_mul]
    refine sum_le_sum fun j _ => ?_
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_left (by simpa [Real.norm_eq_abs] using norm_le_pi_norm d j) (abs_nonneg _)
  have h1β : 0 < 1 - β := by linarith
  have hinj : Function.Injective A.mulVec := by
    intro a a' haa
    rcases isEmpty_or_nonempty n with hne | ⟨⟨i0⟩⟩
    · exact funext fun i => (IsEmpty.false i).elim
    have hb0 : 0 ≤ β := (sum_nonneg fun j _ => abs_nonneg (C i0 j)).trans (hβ i0)
    have hd : C *ᵥ (a - a') = a - a' := by
      rw [hC, sub_mulVec, one_mulVec, ← mulVec_mulVec, mulVec_sub, haa, sub_self, mulVec_zero, sub_zero]
    have hn : ‖a - a'‖ ≤ β * ‖a - a'‖ := by
      refine (pi_norm_le_iff_of_nonneg (mul_nonneg hb0 (norm_nonneg _))).mpr fun i => ?_
      have hdi := congrFun hd i
      rw [Real.norm_eq_abs, ← hdi]
      exact (hrow _ i).trans (mul_le_mul_of_nonneg_right (hβ i) (norm_nonneg _))
    have : ‖a - a'‖ = 0 := by
      have := norm_nonneg (a - a'); nlinarith
    exact sub_eq_zero.mp (norm_eq_zero.mp this)
  have hunit : IsUnit A := Matrix.mulVec_injective_iff_isUnit.mp hinj
  refine ⟨hunit, (Matrix.mulVec_surjective_iff_isUnit.mpr hunit) b, ?_⟩
  intro x hx i
  set d := x - xt with hd
  have hAd : A *ᵥ d = b - A *ᵥ xt := by rw [hd, mulVec_sub, hx]
  have hfix : d = z + C *ᵥ d := by
    rw [hz, hC, sub_mulVec, one_mulVec, ← mulVec_mulVec, hAd]; abel
  have hz0 : 0 ≤ ζ := (abs_nonneg _).trans (hζ i)
  have hβ0 : 0 ≤ β := (sum_nonneg fun j _ => abs_nonneg (C i j)).trans (hβ i)
  have hdk : ∀ k, |d k| ≤ |z k| + (∑ j, |C k j|) * ‖d‖ := fun k => by
    have e : d k = z k + (C *ᵥ d) k := congrFun hfix k
    rw [e]
    exact (abs_add_le _ _).trans (add_le_add le_rfl (hrow d k))
  have hnd : ‖d‖ ≤ ζ + β * ‖d‖ :=
    (pi_norm_le_iff_of_nonneg (add_nonneg hz0 (mul_nonneg hβ0 (norm_nonneg _)))).mpr fun k => by
      rw [Real.norm_eq_abs]
      exact (hdk k).trans (add_le_add (hζ k) (mul_le_mul_of_nonneg_right (hβ k) (norm_nonneg _)))
  have hD : ‖d‖ ≤ ζ / (1 - β) := by rw [le_div_iff₀ h1β]; nlinarith
  have hxi : x i - xt i = d i := rfl
  rw [hxi]
  have hdi : |d i| ≤ ‖d‖ := by simpa [Real.norm_eq_abs] using norm_le_pi_norm d i
  refine ⟨hdi.trans hD, (hdk i).trans (add_le_add le_rfl ?_)⟩
  exact mul_le_mul_of_nonneg_left hD (sum_nonneg fun j _ => abs_nonneg _)

end SCFCert

#print axioms SCFCert.abs_quad_le
#print axioms SCFCert.gersh_quad
#print axioms SCFCert.orth_bounds
#print axioms SCFCert.orth_surj
#print axioms SCFCert.lmin_bound
#print axioms SCFCert.contraction
#print axioms SCFCert.cs_psd
#print axioms SCFCert.tri_psd
#print axioms SCFCert.error_bound
#print axioms SCFCert.verified_solve
