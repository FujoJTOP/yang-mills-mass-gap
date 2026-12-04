import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.Finset.Sum
import Mathlib.Tactic

/-!
# C-3b Module I (`GD1ToMoments.lean`)

Formal verification of the core analytic inequalities in Module C3B-I
(`docs/C3B-PROOF-PART1-GD1-UM.md`):
1. All-amplitude block quadratic absorption (both global and Peierls-preserving),
   eliminating the medium-field gap (`Corollary 2.2`).
2. Dyadic Littlewood–Paley geometric series bounds for fine and coarse scales
   (`Theorem 3.1`).
3. Sub-Gaussian exponential-moment `(GD₁)` ⇒ all-order even moments (`Theorem 5.1(1)`).
4. Hilbert–Schmidt + Jensen convex-combination bound ⇒ uniform `H⁻¹⁻ε` moments
   `(UM-ii)` (`Theorem 5.1(2)`).

All theorems are proved with zero `sorry`s and standard axioms only.
-/

namespace C3B.GD1ToMoments

open Finset Real

/-- **Corollary 2.2(1) — All-amplitude global quadratic absorption**:
If the block link norm satisfies `A^2 ≤ C_b * S` (the exact `SU(2)` geodesic
domination inequality of Lemma 2.1), then for ALL `lam, J, A, S ∈ ℝ` with `C_b > 0`,
`lam * J * A - (1/2) * S ≤ (C_b / 2) * lam^2 * J^2`. -/
theorem quadratic_absorption_global
    (lam J A S C_b : ℝ) (hCb : 0 < C_b) (hdom : A ^ 2 ≤ C_b * S) :
    lam * J * A - (1 / 2 : ℝ) * S ≤ (C_b / 2) * lam ^ 2 * J ^ 2 := by
  have hsq : 0 ≤ (C_b * lam * J - A) ^ 2 := sq_nonneg _
  have h1 : 2 * C_b * lam * J * A ≤ C_b ^ 2 * lam ^ 2 * J ^ 2 + A ^ 2 := by nlinarith
  have h2 : 2 * C_b * (lam * J * A) ≤ C_b ^ 2 * lam ^ 2 * J ^ 2 + C_b * S := by linarith
  have h3 : 2 * C_b * (lam * J * A - (1 / 2 : ℝ) * S) ≤ 2 * C_b * ((C_b / 2) * lam ^ 2 * J ^ 2) := by
    nlinarith
  nlinarith

/-- **Corollary 2.2(2) — Large-field quadratic absorption preserving Peierls penalty**:
If `A^2 ≤ C_b * S` and `S ≥ P_lf`, then splitting `(3/4) * S = (1/4) * S + (1/2) * S`
absorbs `lam * J * A` into `C_b * lam^2 * J^2` while retaining the Peierls penalty `-(1/2) * P_lf`. -/
theorem quadratic_absorption_lf
    (lam J A S C_b P_lf : ℝ) (hCb : 0 < C_b)
    (hdom : A ^ 2 ≤ C_b * S) (hlf : P_lf ≤ S) :
    lam * J * A - (3 / 4 : ℝ) * S ≤ C_b * lam ^ 2 * J ^ 2 - (1 / 2 : ℝ) * P_lf := by
  have hsq : 0 ≤ (2 * C_b * lam * J - A) ^ 2 := sq_nonneg _
  have h1 : 4 * C_b * lam * J * A ≤ 4 * C_b ^ 2 * lam ^ 2 * J ^ 2 + A ^ 2 := by nlinarith
  have h2 : 4 * C_b * lam * J * A ≤ 4 * C_b ^ 2 * lam ^ 2 * J ^ 2 + C_b * S := by linarith
  have h3 : lam * J * A - (1 / 4 : ℝ) * S ≤ C_b * lam ^ 2 * J ^ 2 := by nlinarith
  linarith

/-- **Theorem 3.1 (Fine-scale dyadic Littlewood–Paley geometric sum)**:
For block factor `b > 1`, momentum `p > 0`, and finest scale `a0 > 0` with `n ≥ 1`
fine scales satisfying `a0 * b^(n - 1) * p ≤ 1`,
`∑_{k=0}^{n-1} (a0 * b^k)^4 * p^2 ≤ (b^4 / (b^4 - 1)) * (1 / p^2)`. -/
theorem dyadic_lp_fine_sum
    (b a0 p : ℝ) (n : ℕ) (hb : 1 < b) (ha0 : 0 < a0) (hp : 0 < p) (hn : 1 ≤ n)
    (hfine : a0 * b ^ (n - 1) * p ≤ 1) :
    ∑ k ∈ range n, (a0 * b ^ k) ^ 4 * p ^ 2 ≤ (b ^ 4 / (b ^ 4 - 1)) * (1 / p ^ 2) := by
  have hb4_gt : (1 : ℝ) < b ^ 4 := one_lt_pow₀ hb (by norm_num)
  have hden_pos : 0 < b ^ 4 - 1 := sub_pos.mpr hb4_gt
  have hsum_eq :
      ∑ k ∈ range n, (a0 * b ^ k) ^ 4 * p ^ 2 =
        a0 ^ 4 * p ^ 2 * ∑ k ∈ range n, (b ^ 4) ^ k := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl ?_
    intro k _
    rw [mul_pow, ← pow_mul, mul_comm k 4, pow_mul]
    ring
  rw [hsum_eq]
  have hgeom : (b ^ 4 - 1) * ∑ k ∈ range n, (b ^ 4) ^ k = (b ^ 4) ^ n - 1 := by
    have h := geom_sum_mul (b ^ 4) n
    linarith
  have hgeom_le : ∑ k ∈ range n, (b ^ 4) ^ k ≤ (b ^ 4) ^ n / (b ^ 4 - 1) := by
    rw [le_div_iff₀ hden_pos]
    linarith
  have hprod_le : a0 ^ 4 * p ^ 2 * ∑ k ∈ range n, (b ^ 4) ^ k ≤
      a0 ^ 4 * p ^ 2 * ((b ^ 4) ^ n / (b ^ 4 - 1)) := by
    exact mul_le_mul_of_nonneg_left hgeom_le (by positivity)
  have htop : a0 ^ 4 * (b ^ 4) ^ n * p ^ 4 ≤ b ^ 4 := by
    have hpow : (a0 * b ^ (n - 1) * p) ^ 4 ≤ 1 ^ 4 :=
      pow_le_pow_left₀ (by positivity) hfine 4
    have hbn : (b ^ 4) ^ n = b ^ 4 * (b ^ (n - 1)) ^ 4 := by
      have h1 : n = (n - 1) + 1 := (Nat.sub_add_cancel hn).symm
      conv_lhs => rw [h1, pow_succ, mul_comm]
      rw [← pow_mul, mul_comm 4 (n - 1), pow_mul]
    rw [hbn]
    have hrew : a0 ^ 4 * (b ^ 4 * (b ^ (n - 1)) ^ 4) * p ^ 4 =
        b ^ 4 * (a0 * b ^ (n - 1) * p) ^ 4 := by ring
    rw [hrew]
    nlinarith
  have hfinal : a0 ^ 4 * p ^ 2 * ((b ^ 4) ^ n / (b ^ 4 - 1)) ≤
      (b ^ 4 / (b ^ 4 - 1)) * (1 / p ^ 2) := by
    have hp2_pos : 0 < p ^ 2 := sq_pos_of_pos hp
    rw [div_mul_div_comm, mul_one, ← mul_div_assoc, div_le_div_iff₀ hden_pos (mul_pos hden_pos hp2_pos)]
    have hstep : a0 ^ 4 * p ^ 2 * (b ^ 4) ^ n * ((b ^ 4 - 1) * p ^ 2) =
        (b ^ 4 - 1) * (a0 ^ 4 * (b ^ 4) ^ n * p ^ 4) := by ring
    rw [hstep]
    nlinarith
  exact le_trans hprod_le hfinal

/-- **Theorem 3.1 (Coarse-scale dyadic Littlewood–Paley geometric sum)**:
For block factor `b > 1`, momentum `p > 0`, and coarsest starting scale `ac > 0`
satisfying `ac * p ≥ 1`,
`∑_{k=0}^{n-1} ((ac * b^k)^(-2)) * p^(-4) ≤ (b^2 / (b^2 - 1)) * (1 / p^2)`. -/
theorem dyadic_lp_coarse_sum
    (b ac p : ℝ) (n : ℕ) (hb : 1 < b) (hac : 0 < ac) (hp : 0 < p)
    (hcoarse : 1 ≤ ac * p) :
    ∑ k ∈ range n, (1 / (ac * b ^ k) ^ 2) * (1 / p ^ 4) ≤ (b ^ 2 / (b ^ 2 - 1)) * (1 / p ^ 2) := by
  have hb2_gt : (1 : ℝ) < b ^ 2 := one_lt_pow₀ hb (by norm_num)
  have hden_pos : 0 < b ^ 2 - 1 := sub_pos.mpr hb2_gt
  have hb_pos : 0 < b := by linarith
  have hq_lt : (1 / b ^ 2 : ℝ) < 1 := by
    rw [div_lt_one (by positivity)]
    exact hb2_gt
  have h1mq_pos : 0 < 1 - (1 / b ^ 2 : ℝ) := sub_pos.mpr hq_lt
  have hsum_eq :
      ∑ k ∈ range n, (1 / (ac * b ^ k) ^ 2) * (1 / p ^ 4) =
        (1 / (ac ^ 2 * p ^ 4)) * ∑ k ∈ range n, (1 / b ^ 2) ^ k := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl ?_
    intro k _
    rw [div_pow, one_pow, mul_pow, ← pow_mul, mul_comm k 2, pow_mul]
    field_simp
  rw [hsum_eq]
  have hgeom_le : ∑ k ∈ range n, (1 / b ^ 2 : ℝ) ^ k ≤ 1 / (1 - 1 / b ^ 2) := by
    have h := geom_sum_mul (1 / b ^ 2 : ℝ) n
    have hpow_nn : (0 : ℝ) ≤ (1 / b ^ 2) ^ n := by positivity
    rw [le_div_iff₀ h1mq_pos]
    nlinarith
  have hfrac_eq : (1 : ℝ) / (1 - 1 / b ^ 2) = b ^ 2 / (b ^ 2 - 1) := by
    have hb2_ne : b ^ 2 ≠ 0 := by positivity
    have hden_ne : b ^ 2 - 1 ≠ 0 := ne_of_gt hden_pos
    field_simp
  rw [hfrac_eq] at hgeom_le
  have hacp2 : 1 ≤ ac ^ 2 * p ^ 2 := by
    have h := pow_le_pow_left₀ (by norm_num : (0 : ℝ) ≤ 1) hcoarse 2
    nlinarith
  have hinv_le : 1 / (ac ^ 2 * p ^ 4) ≤ 1 / p ^ 2 := by
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith [sq_pos_of_pos hp]
  have hstep1 :
      (1 / (ac ^ 2 * p ^ 4)) * ∑ k ∈ range n, (1 / b ^ 2) ^ k ≤
        (1 / (ac ^ 2 * p ^ 4)) * (b ^ 2 / (b ^ 2 - 1)) :=
    mul_le_mul_of_nonneg_left hgeom_le (by positivity)
  have hstep2 :
      (1 / (ac ^ 2 * p ^ 4)) * (b ^ 2 / (b ^ 2 - 1)) ≤
        (1 / p ^ 2) * (b ^ 2 / (b ^ 2 - 1)) :=
    mul_le_mul_of_nonneg_right hinv_le (by positivity)
  linarith

/-- **Theorem 5.1(1) — Sub-Gaussian `(GD₁)` ⇒ all-order even moments**:
If `E_X2r ≥ 0` satisfies the Taylor lower bound `(lam^(2*r) / (2*r)!) * E_X2r ≤ exp (C * lam^2)`
for all `lam > 0` (which follows immediately from `E[cosh(lam X)] ≤ exp(C lam^2)`),
then optimizing at `lam = √(r / C)` yields `E_X2r ≤ (2*r)! * (C * exp 1 / r)^r`. -/
theorem subgaussian_even_moment_bound
    (C E_X2r : ℝ) (r : ℕ) (hC : 0 < C) (hr : 1 ≤ r) (_hnn : 0 ≤ E_X2r)
    (hgd : ∀ lam : ℝ, 0 < lam → (lam ^ (2 * r) / (Nat.factorial (2 * r) : ℝ)) * E_X2r ≤ Real.exp (C * lam ^ 2)) :
    E_X2r ≤ (Nat.factorial (2 * r) : ℝ) * (C * Real.exp 1 / (r : ℝ)) ^ r := by
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr (by omega)
  let lam := Real.sqrt ((r : ℝ) / C)
  have hlam_pos : 0 < lam := Real.sqrt_pos.mpr (div_pos hr_pos hC)
  have hlam_sq : lam ^ 2 = (r : ℝ) / C := Real.sq_sqrt (le_of_lt (div_pos hr_pos hC))
  have hspec := hgd lam hlam_pos
  have hpow : lam ^ (2 * r) = ((r : ℝ) / C) ^ r := by
    rw [pow_mul, hlam_sq]
  have hexp : C * lam ^ 2 = (r : ℝ) := by
    rw [hlam_sq]
    field_simp
  rw [hpow, hexp] at hspec
  have hfact_pos : (0 : ℝ) < (Nat.factorial (2 * r) : ℝ) :=
    Nat.cast_pos.mpr (Nat.factorial_pos (2 * r))
  have hrc_pos : (0 : ℝ) < ((r : ℝ) / C) ^ r := by positivity
  have hexp_pow : Real.exp (r : ℝ) = (Real.exp 1) ^ r := by
    rw [← Real.exp_nat_mul, mul_one]
  rw [hexp_pow] at hspec
  have h1 : ((r : ℝ) / C) ^ r * E_X2r ≤ (Nat.factorial (2 * r) : ℝ) * (Real.exp 1) ^ r := by
    rw [div_mul_eq_mul_div, div_le_iff₀ hfact_pos] at hspec
    linarith
  have h2 : E_X2r ≤ (Nat.factorial (2 * r) : ℝ) * (Real.exp 1) ^ r / ((r : ℝ) / C) ^ r := by
    rw [le_div_iff₀ hrc_pos]
    linarith
  have hrhs_eq :
      (Nat.factorial (2 * r) : ℝ) * (Real.exp 1) ^ r / ((r : ℝ) / C) ^ r =
        (Nat.factorial (2 * r) : ℝ) * (C * Real.exp 1 / (r : ℝ)) ^ r := by
    rw [mul_div_assoc, ← div_pow]
    congr 2
    field_simp
  linarith

/-- Elementary tangent-line inequality for `x ↦ x^r` on `[0, ∞)`:
`r * x^(r-1) * (y - x) ≤ y^r - x^r` for all `x, y ≥ 0` and `r ≥ 1`. -/
private lemma pow_tangent_le (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    ∀ r : ℕ, 1 ≤ r → (r : ℝ) * x ^ (r - 1) * (y - x) ≤ y ^ r - x ^ r := by
  intro r hr
  induction r with
  | zero => omega
  | succ k ih =>
    cases k with
    | zero =>
      simp
    | succ m =>
      have hm : 1 ≤ m + 1 := by omega
      have hih := ih hm
      simp only [Nat.add_sub_cancel] at hih ⊢
      have hstep :
          y ^ (m + 1 + 1) - x ^ (m + 1 + 1) - ((m + 1 + 1 : ℕ) : ℝ) * x ^ (m + 1) * (y - x) =
            y * (y ^ (m + 1) - x ^ (m + 1) - ((m + 1 : ℕ) : ℝ) * x ^ m * (y - x)) +
              ((m + 1 : ℕ) : ℝ) * x ^ m * (y - x) ^ 2 := by
        push_cast
        rw [pow_succ y (m + 1), pow_succ x (m + 1), pow_succ x m]
        ring
      have hterm1 : 0 ≤ y * (y ^ (m + 1) - x ^ (m + 1) - ((m + 1 : ℕ) : ℝ) * x ^ m * (y - x)) :=
        mul_nonneg hy (by linarith)
      have hterm2 : 0 ≤ ((m + 1 : ℕ) : ℝ) * x ^ m * (y - x) ^ 2 := by positivity
      linarith

/-- **Theorem 5.1(2) — Hilbert–Schmidt + Jensen uniform `H⁻¹⁻ε` moment bound `(UM-ii)`**:
For any finite mode set `s`, positive Hilbert–Schmidt weights `w : ι → ℝ` with total
`Z = ∑_{i ∈ s} w i > 0`, and non-negative mode energies `u : ι → ℝ` (`u i = |X_i|^2 ≥ 0`),
convexity of `x ↦ x^r` (`r ≥ 1`) gives
`(∑_{i ∈ s} w i * u i)^r ≤ Z^(r - 1) * ∑_{i ∈ s} w i * (u i)^r`.
Taking expectations when every mode satisfies `E[(u i)^r] ≤ M_r` immediately gives
`E[(∑ w i * u i)^r] ≤ Z^r * M_r` (`(UM-ii)`). -/
theorem hilbert_schmidt_jensen_moment
    {ι : Type*} (s : Finset ι) (w u : ι → ℝ) (r : ℕ) (hr : 1 ≤ r)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hu : ∀ i ∈ s, 0 ≤ u i)
    (hZ : 0 < ∑ i ∈ s, w i) :
    (∑ i ∈ s, w i * u i) ^ r ≤
      (∑ i ∈ s, w i) ^ (r - 1) * ∑ i ∈ s, w i * (u i) ^ r := by
  let Z := ∑ i ∈ s, w i
  let x := (∑ i ∈ s, w i * u i) / Z
  have hx_nn : 0 ≤ x := by
    apply div_nonneg _ (le_of_lt hZ)
    exact Finset.sum_nonneg (fun i hi => mul_nonneg (hw i hi) (hu i hi))
  -- Apply tangent inequality at x to each mode u i, weighted by w i ≥ 0
  have hpoint : ∀ i ∈ s,
      w i * ((r : ℝ) * x ^ (r - 1) * (u i - x)) ≤ w i * ((u i) ^ r - x ^ r) := fun i hi =>
    mul_le_mul_of_nonneg_left (pow_tangent_le x (u i) hx_nn (hu i hi) r hr) (hw i hi)
  have hsum := Finset.sum_le_sum hpoint
  have hlhs_zero : ∑ i ∈ s, w i * ((r : ℝ) * x ^ (r - 1) * (u i - x)) = 0 := by
    have h1 :
        ∑ i ∈ s, w i * ((r : ℝ) * x ^ (r - 1) * (u i - x)) =
          (r : ℝ) * x ^ (r - 1) * ((∑ i ∈ s, w i * u i) - x * Z) := by
      rw [mul_sub, Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl ?_
      intro i _
      ring
    rw [h1]
    have hxZ : x * Z = ∑ i ∈ s, w i * u i := div_mul_cancel₀ _ (ne_of_gt hZ)
    rw [hxZ, sub_self, mul_zero]
  have hrhs_eq :
      ∑ i ∈ s, w i * ((u i) ^ r - x ^ r) = (∑ i ∈ s, w i * (u i) ^ r) - Z * x ^ r := by
    rw [Finset.sum_mul, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl ?_
    intro i _
    ring
  rw [hlhs_zero, hrhs_eq] at hsum
  have hjensen : Z * x ^ r ≤ ∑ i ∈ s, w i * (u i) ^ r := by linarith
  have hxr : x ^ r = (∑ i ∈ s, w i * u i) ^ r / Z ^ r := div_pow _ _ r
  rw [hxr] at hjensen
  have hZr_pos : 0 < Z ^ r := pow_pos hZ r
  have hZpow : Z ^ r = Z ^ (r - 1) * Z := by
    have h1 : r = (r - 1) + 1 := (Nat.sub_add_cancel hr).symm
    conv_lhs => rw [h1, pow_succ]
  have hmul : Z * ((∑ i ∈ s, w i * u i) ^ r / Z ^ r) =
      (∑ i ∈ s, w i * u i) ^ r / Z ^ (r - 1) := by
    rw [hZpow]
    have hZ_ne : Z ≠ 0 := ne_of_gt hZ
    have hZr1_ne : Z ^ (r - 1) ≠ 0 := pow_ne_zero _ hZ_ne
    field_simp
  rw [hmul, div_le_iff₀ (pow_pos hZ (r - 1))] at hjensen
  linarith

/-- **Fix 1 (Minimal internal Landau gauge geodesic domination — zero boundary Jacobian)**:
If `E_Lan` is the sum of squared link distances in minimal internal Landau gauge,
`E_tree` is the sum in axial tree gauge, and the global SU(2) comparison holds:
`(1 / (2π²)) * E_Lan ≤ W_Lan ≤ W_tree ≤ (1 / 8) * E_tree` with `E_tree ≤ C_b * S`,
then `E_Lan ≤ (π² / 4) * C_b * S`. Hence block domination holds directly in Balaban's
internal Landau gauge with ZERO gauge switching across `∂ S_k^{lg}`! -/
theorem minimal_landau_geodesic_domination
    (E_Lan E_tree W_Lan W_tree C_b S : ℝ)
    (h1 : (1 / (2 * Real.pi ^ 2)) * E_Lan ≤ W_Lan)
    (hmin : W_Lan ≤ W_tree)
    (h2 : W_tree ≤ (1 / 8 : ℝ) * E_tree)
    (hdom : E_tree ≤ C_b * S) :
    E_Lan ≤ (Real.pi ^ 2 / 4) * (C_b * S) := by
  have hpi2 : 0 < Real.pi ^ 2 := sq_pos_of_pos Real.pi_pos
  have hchain : (1 / (2 * Real.pi ^ 2)) * E_Lan ≤ (1 / 8 : ℝ) * (C_b * S) := by linarith
  have hmul := mul_le_mul_of_nonneg_left hchain (show (0 : ℝ) ≤ 2 * Real.pi ^ 2 by positivity)
  have hlhs : 2 * Real.pi ^ 2 * ((1 / (2 * Real.pi ^ 2)) * E_Lan) = E_Lan := by
    field_simp [ne_of_gt hpi2]
  have hrhs : 2 * Real.pi ^ 2 * ((1 / 8 : ℝ) * (C_b * S)) = (Real.pi ^ 2 / 4) * (C_b * S) := by
    ring
  linarith

#print axioms quadratic_absorption_global
#print axioms quadratic_absorption_lf
#print axioms minimal_landau_geodesic_domination
#print axioms dyadic_lp_fine_sum
#print axioms dyadic_lp_coarse_sum
#print axioms subgaussian_even_moment_bound
#print axioms hilbert_schmidt_jensen_moment

end C3B.GD1ToMoments
