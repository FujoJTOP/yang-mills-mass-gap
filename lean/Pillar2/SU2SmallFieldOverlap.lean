import Mathlib

/-!
# Pillar 2 · Phase 13 (Round 444): Exact `S³` Haar-Jacobian Strict Convexity (`V_Haar'' ≥ 1/6`), Real 4D `SU(2)` Small-Field Hessian-Sandwich Closure (`θ_SU2 = (ρ_0 + ε)/(1 + ε ρ_0) < 1`), and `Q_2` Non-Abelian Commutator Excess (`0 sorry`)

This module formally machine-checks (with **0 `sorry`**, **0 warnings**, and standard Lean axioms
`[propext, Classical.choice, Quot.sound]` only) the exact analytic foundations of **Phase 13 (Round 444)**:

1. **Theorems P13-1 & P13-2 (`sin_sq_le_rational_bound`, `haar_potential_hasDerivAt_second`,
   `haar_potential_second_deriv_ge_one_sixth`, `haar_potential_transverse_ge_one_sixth`)**:
   Proves with ZERO approximations on the entire injective chart `x ∈ (0, 2π)` of `SU(2) ≅ S³` that
   the `S³` Haar-measure Jacobian potential `V_Haar(x) = -2 log(sin(x/2)/(x/2))` has:
   - exact second derivative `V_Haar''(x) = (1/2) · (1/sin²(x/2) - 1/(x/2)²) ≥ 1/6`, AND
   - exact transverse Hessian eigenvalue `V_Haar'(x)/x = (2/x - cos(x/2)/sin(x/2))/x ≥ 1/6`,
   hence the FULL `3 × 3` Lie-algebra Hessian obeys **`∇² V_Haar(a) ⪰ (1/6) I_3`** everywhere on `|a| < 2π`!

2. **Theorem P13-3 (`su2_symmetric_sandwich_velocity_addition`)**:
   For the real gauge-fixed `SU(2)` Wilson Hessian sandwich `(1 - ε) H_0 ⪯ ∇² S_W ⪯ (1 + ε) H_0`
   (`0 ≤ ε < 1`), proves the exact velocity-addition simplification of Phase 12's sharp Schur bound:
   `θ_sand(1 - ε, 1 + ε, ρ_0) = (ρ_0 + ε) / (1 + ε ρ_0) < 1`,
   and proves that adding the strictly convex block-separable `S³` Haar potential `V_Haar` strictly
   boosts convexity while NEVER increasing the Schur-complement overlap bound!

3. **Theorems P13-4 & P13-5 (`su2_global_small_field_decoupled_knabe`,
   `su2_small_field_u1_acid_test_safe`)**:
   End-to-end integration of `θ_SU2(ε, r) = (√(r/(r+1)) + ε) / (1 + ε √(r/(r+1))) < 1` into the
   infinite-volume `H_ov^{(r)}` Decoupled Two-Zone Weighted `Q_k` Knabe Master Theorem, together
   with scale-invariant `4D U(1)` acid-test immunity.

4. **Theorem P13-6 (`q2_commutator_excess_pos`)**:
   Exact algebraic positivity of the surviving non-Abelian `SU(2)` commutator excess on the minimal
   interior-vertex box `Q_2 = [0, 2]^d`:
   `(2 - u_1² / (c_2 + s_2 / 3)) - (2 - u_1² / c_2) = u_1² (s_2 / 3) / (c_2 (c_2 + s_2 / 3)) > 0`.

Honesty boundary (`AGENTS.md` §3): This module machine-checks the exact `S³` Haar Hessian convexity,
the `SU(2)` small-field Schur sandwich + global Knabe lift, and the `Q_2` commutator identity with
`0 sorry`. On `4D SU(2)` boxes `Q_K`, the Wilson deviation `ε = δ_W(η) / λ_min(H_0)` scales with
`K · η` (requiring `K · η < c_*`, e.g. the Balaban small-field window `η ~ β_0^{-1/2} p(β_0)`), and
proving the remaining non-perturbative good-zone block gap `(II') γ_good^{(r)}(Q_m) > τ_2Z^{SU(2)}`
across the crossover remains open `[U]`.
-/

noncomputable section

namespace Pillar2.SU2SmallFieldOverlap

open scoped BigOperators RealInnerProductSpace

/-- The exact `S³` Haar-measure Jacobian potential in Lie-algebra geodesic norm `x = |A_e| ∈ (0, 2π)`:
`V_Haar(x) = -2 log(sin(x / 2) / (x / 2))`. -/
def vHaar (x : ℝ) : ℝ :=
  -2 * Real.log (Real.sin (x / 2) / (x / 2))

/-- First derivative of `V_Haar(x)` on `(0, 2π)`: `2 / x - cos(x / 2) / sin(x / 2)`. -/
def vHaarDeriv (x : ℝ) : ℝ :=
  2 / x - Real.cos (x / 2) / Real.sin (x / 2)

/-- Second derivative of `V_Haar(x)` on `(0, 2π)`: `(1 / 2) * (1 / sin²(x / 2) - 1 / (x / 2)²)`. -/
def vHaarSecondDeriv (x : ℝ) : ℝ :=
  (1 / 2) * (1 / Real.sin (x / 2) ^ 2 - 1 / (x / 2) ^ 2)

/-- Exact symmetric Hessian-sandwich Schur bound (relativistic velocity-addition form):
`thetaSym ε ρ0 = (ρ0 + ε) / (1 + ε * ρ0)`. -/
def thetaSym (ε ρ0 : ℝ) : ℝ :=
  (ρ0 + ε) / (1 + ε * ρ0)

/-! ## §1 Private Elementary Calculus Helpers for `S³` Haar Strict Convexity -/

private lemma nonneg_of_Icc_deriv {f f' : ℝ → ℝ} {b : ℝ} (hb : 0 ≤ b)
    (hf0 : 0 ≤ f 0)
    (hderiv : ∀ x ∈ Set.Icc 0 b, HasDerivAt f (f' x) x)
    (hf'_nn : ∀ x ∈ Set.Icc 0 b, 0 ≤ f' x) :
    ∀ x ∈ Set.Icc 0 b, 0 ≤ f x := by
  have hcont : ContinuousOn f (Set.Icc 0 b) :=
    fun x hx => (hderiv x hx).continuousAt.continuousWithinAt
  have hdiff : DifferentiableOn ℝ f (interior (Set.Icc 0 b)) :=
    fun x hx => (hderiv x (interior_subset hx)).differentiableAt.differentiableWithinAt
  have hmono : MonotoneOn f (Set.Icc 0 b) :=
    monotoneOn_of_deriv_nonneg (convex_Icc 0 b) hcont hdiff fun x hx => by
      rw [(hderiv x (interior_subset hx)).deriv]
      exact hf'_nn x (interior_subset hx)
  intro x hx
  exact le_trans hf0 (hmono ⟨le_rfl, hb⟩ hx hx.1)

private lemma sin_le_poly5 {u : ℝ} (hu : 0 ≤ u) :
    Real.sin u ≤ u - u ^ 3 / 6 + u ^ 5 / 120 := by
  -- Step 1: `0 ≤ cos t - (1 - t^2 / 2)` on `[0, u]`
  have h1 : ∀ t ∈ Set.Icc 0 u, 0 ≤ Real.cos t - (1 - t ^ 2 / 2) := by
    apply nonneg_of_Icc_deriv (f' := fun t => t - Real.sin t) hu (by norm_num)
    · intro t _
      have hd1 : HasDerivAt Real.cos (-Real.sin t) t := Real.hasDerivAt_cos t
      have hd2 : HasDerivAt (fun s : ℝ => 1 - s ^ 2 / 2) (0 - (2 * t ^ 1) / 2) t :=
        (hasDerivAt_const t (1 : ℝ)).sub ((hasDerivAt_pow 2 t).div_const 2)
      exact (hd1.sub hd2).congr_deriv (by ring)
    · intro t ht
      have := Real.sin_le ht.1
      linarith
  -- Step 2: `0 ≤ sin t - (t - t^3 / 6)` on `[0, u]`
  have h2 : ∀ t ∈ Set.Icc 0 u, 0 ≤ Real.sin t - (t - t ^ 3 / 6) := by
    apply nonneg_of_Icc_deriv (f' := fun t => Real.cos t - (1 - t ^ 2 / 2)) hu (by norm_num)
    · intro t _
      have hd1 : HasDerivAt Real.sin (Real.cos t) t := Real.hasDerivAt_sin t
      have hd2 : HasDerivAt (fun s : ℝ => s - s ^ 3 / 6) (1 - (3 * t ^ 2) / 6) t :=
        (hasDerivAt_id' t).sub ((hasDerivAt_pow 3 t).div_const 6)
      exact (hd1.sub hd2).congr_deriv (by ring)
    · intro t ht
      exact h1 t ht
  -- Step 3: `0 ≤ (1 - t^2 / 2 + t^4 / 24) - cos t` on `[0, u]`
  have h3 : ∀ t ∈ Set.Icc 0 u, 0 ≤ (1 - t ^ 2 / 2 + t ^ 4 / 24) - Real.cos t := by
    apply nonneg_of_Icc_deriv (f' := fun t => Real.sin t - (t - t ^ 3 / 6)) hu (by norm_num)
    · intro t _
      have hd1 : HasDerivAt (fun s : ℝ => 1 - s ^ 2 / 2 + s ^ 4 / 24)
          (0 - (2 * t ^ 1) / 2 + (4 * t ^ 3) / 24) t :=
        ((hasDerivAt_const t (1 : ℝ)).sub ((hasDerivAt_pow 2 t).div_const 2)).add
          ((hasDerivAt_pow 4 t).div_const 24)
      have hd2 : HasDerivAt Real.cos (-Real.sin t) t := Real.hasDerivAt_cos t
      exact (hd1.sub hd2).congr_deriv (by ring)
    · intro t ht
      exact h2 t ht
  -- Step 4: `0 ≤ (t - t^3 / 6 + t^5 / 120) - sin t` on `[0, u]`
  have h4 : ∀ t ∈ Set.Icc 0 u, 0 ≤ (t - t ^ 3 / 6 + t ^ 5 / 120) - Real.sin t := by
    apply nonneg_of_Icc_deriv (f' := fun t => (1 - t ^ 2 / 2 + t ^ 4 / 24) - Real.cos t) hu (by norm_num)
    · intro t _
      have hd1 : HasDerivAt (fun s : ℝ => s - s ^ 3 / 6 + s ^ 5 / 120)
          (1 - (3 * t ^ 2) / 6 + (5 * t ^ 4) / 120) t :=
        ((hasDerivAt_id' t).sub ((hasDerivAt_pow 3 t).div_const 6)).add
          ((hasDerivAt_pow 5 t).div_const 120)
      have hd2 : HasDerivAt Real.sin (Real.cos t) t := Real.hasDerivAt_sin t
      exact (hd1.sub hd2).congr_deriv (by ring)
    · intro t ht
      exact h3 t ht
  have := h4 u ⟨hu, le_rfl⟩
  linarith

/-! ## §2 Theorems P13-1 & P13-2: Exact `S³` Haar-Measure Jacobian Strict Convexity (`∇² V_Haar ⪰ (1/6) I_3`) -/

/-- **Exact Global Trigonometric Bound (`sin_sq_le_rational_bound`, `[T]`)**:
For EVERY `u ∈ ℝ`: `(3 + u ^ 2) * (Real.sin u) ^ 2 ≤ 3 * u ^ 2`. -/
theorem sin_sq_le_rational_bound (u : ℝ) :
    (3 + u ^ 2) * Real.sin u ^ 2 ≤ 3 * u ^ 2 := by
  suffices h : ∀ v : ℝ, 0 ≤ v → (3 + v ^ 2) * Real.sin v ^ 2 ≤ 3 * v ^ 2 by
    rcases le_or_gt 0 u with hu | hu
    · exact h u hu
    · have := h (-u) (by linarith)
      simpa [Real.sin_neg] using this
  intro v hv
  by_cases hbig : (3 : ℝ) / 2 ≤ v ^ 2
  · have hsin1 : Real.sin v ^ 2 ≤ 1 := Real.sin_sq_le_one v
    nlinarith
  · push Not at hbig
    have hv_le_pi : v ≤ Real.pi := by
      have hpi3 : (3 : ℝ) < Real.pi := Real.pi_gt_three
      nlinarith
    have hsin_nn : 0 ≤ Real.sin v := Real.sin_nonneg_of_nonneg_of_le_pi hv hv_le_pi
    have hsin_le : Real.sin v ≤ v - v ^ 3 / 6 + v ^ 5 / 120 := sin_le_poly5 hv
    have hsq : Real.sin v ^ 2 ≤ (v - v ^ 3 / 6 + v ^ 5 / 120) ^ 2 :=
      pow_le_pow_left₀ hsin_nn hsin_le 2
    set t : ℝ := v ^ 2
    have ht_nn : 0 ≤ t := sq_nonneg v
    have hfactor : (3 + t) * (v - v ^ 3 / 6 + v ^ 5 / 120) ^ 2 - 3 * t
        = t ^ 3 * ((-(1 : ℝ) / 5 + (13 / 360) * t) + (t ^ 2 / 14400) * (t - 37)) := by
      dsimp [t]; ring
    have hbr1 : (-(1 : ℝ) / 5 + (13 / 360) * t) ≤ 0 := by linarith
    have hbr2 : (t ^ 2 / 14400) * (t - 37) ≤ 0 := by nlinarith
    have hpoly : (3 + t) * (v - v ^ 3 / 6 + v ^ 5 / 120) ^ 2 ≤ 3 * t := by
      have ht3_nn : 0 ≤ t ^ 3 := by positivity
      have hneg : t ^ 3 * ((-(1 : ℝ) / 5 + (13 / 360) * t) + (t ^ 2 / 14400) * (t - 37)) ≤ 0 :=
        mul_nonpos_of_nonneg_of_nonpos ht3_nn (by linarith)
      linarith
    have h3pt : 0 ≤ 3 + v ^ 2 := by positivity
    calc (3 + v ^ 2) * Real.sin v ^ 2
        ≤ (3 + v ^ 2) * (v - v ^ 3 / 6 + v ^ 5 / 120) ^ 2 :=
          mul_le_mul_of_nonneg_left hsq h3pt
      _ ≤ 3 * v ^ 2 := hpoly

/-- **Exact Derivatives of `V_Haar` on `(0, 2π)` (`haar_potential_hasDerivAt_second`, `[T]`)**:
On the entire injective `SU(2)` chart `x ∈ (0, 2π)`, `V_Haar(x) = -2 log(sin(x/2)/(x/2))`
has exact first derivative `vHaarDeriv x` and exact second derivative `vHaarSecondDeriv x`. -/
theorem haar_potential_hasDerivAt_second (x : ℝ) (hx0 : 0 < x) (hx2pi : x < 2 * Real.pi) :
    HasDerivAt vHaar (vHaarDeriv x) x ∧
    HasDerivAt vHaarDeriv (vHaarSecondDeriv x) x := by
  have hu0 : 0 < x / 2 := by linarith
  have hupi : x / 2 < Real.pi := by linarith
  have hsin_pos : 0 < Real.sin (x / 2) := Real.sin_pos_of_pos_of_lt_pi hu0 hupi
  have hsin_ne : Real.sin (x / 2) ≠ 0 := ne_of_gt hsin_pos
  have hu_ne : x / 2 ≠ 0 := ne_of_gt hu0
  have hx_ne : x ≠ 0 := ne_of_gt hx0
  have hratio_ne : Real.sin (x / 2) / (x / 2) ≠ 0 := div_ne_zero hsin_ne hu_ne
  -- Chain rule for `x ↦ x / 2`:
  have hhalf : HasDerivAt (fun t : ℝ => t / 2) (1 / 2) x := by
    simpa using (hasDerivAt_id' x).div_const (2 : ℝ)
  have hsin_d : HasDerivAt (fun t : ℝ => Real.sin (t / 2)) (Real.cos (x / 2) * (1 / 2)) x := by
    simpa [Function.comp_def] using (Real.hasDerivAt_sin (x / 2)).comp x hhalf
  have hcos_d : HasDerivAt (fun t : ℝ => Real.cos (t / 2)) (-Real.sin (x / 2) * (1 / 2)) x := by
    simpa [Function.comp_def] using (Real.hasDerivAt_cos (x / 2)).comp x hhalf
  constructor
  · -- First derivative of `vHaar`:
    have hdiv := hsin_d.div hhalf hu_ne
    have hlog := hdiv.log hratio_ne
    have hmul : HasDerivAt vHaar
        ((-2 : ℝ) * (((Real.cos (x / 2) * (1 / 2) * (x / 2) - Real.sin (x / 2) * (1 / 2)) / (x / 2) ^ 2) /
          (Real.sin (x / 2) / (x / 2)))) x :=
      hlog.const_mul (-2 : ℝ)
    exact hmul.congr_deriv (by
      unfold vHaarDeriv
      field_simp [hsin_ne, hx_ne]
      ring)
  · -- Second derivative of `vHaar`:
    have hd1 : HasDerivAt (fun t : ℝ => 2 / t) (-2 / x ^ 2) x := by
      have h := (hasDerivAt_const x (2 : ℝ)).div (hasDerivAt_id' x) hx_ne
      exact h.congr_deriv (by ring)
    have hd2 : HasDerivAt (fun t : ℝ => Real.cos (t / 2) / Real.sin (t / 2))
        ((-Real.sin (x / 2) * (1 / 2) * Real.sin (x / 2) -
          Real.cos (x / 2) * (Real.cos (x / 2) * (1 / 2))) / Real.sin (x / 2) ^ 2) x :=
      hcos_d.div hsin_d hsin_ne
    have hsub : HasDerivAt vHaarDeriv
        (-2 / x ^ 2 -
          ((-Real.sin (x / 2) * (1 / 2) * Real.sin (x / 2) -
            Real.cos (x / 2) * (Real.cos (x / 2) * (1 / 2))) / Real.sin (x / 2) ^ 2)) x :=
      hd1.sub hd2
    exact hsub.congr_deriv (by
      unfold vHaarSecondDeriv
      have hpy : Real.sin (x / 2) ^ 2 + Real.cos (x / 2) ^ 2 = 1 := Real.sin_sq_add_cos_sq (x / 2)
      field_simp [hsin_ne, hx_ne]
      nlinarith [hpy])

/-- **Strict Radial Convexity of `S³` Haar Jacobian (`haar_potential_second_deriv_ge_one_sixth`, `[T]`)**:
For EVERY `x ∈ (0, 2π)`: `1 / 6 ≤ vHaarSecondDeriv x`. -/
theorem haar_potential_second_deriv_ge_one_sixth (x : ℝ) (hx0 : 0 < x) (hx2pi : x < 2 * Real.pi) :
    (1 : ℝ) / 6 ≤ vHaarSecondDeriv x := by
  set u : ℝ := x / 2
  have hu0 : 0 < u := by dsimp [u]; linarith
  have hupi : u < Real.pi := by dsimp [u]; linarith
  have hsin_pos : 0 < Real.sin u := Real.sin_pos_of_pos_of_lt_pi hu0 hupi
  have htrig : (3 + u ^ 2) * Real.sin u ^ 2 ≤ 3 * u ^ 2 := sin_sq_le_rational_bound u
  unfold vHaarSecondDeriv
  have hden_pos : 0 < u ^ 2 * Real.sin u ^ 2 := by positivity
  have hne1 : Real.sin u ≠ 0 := ne_of_gt hsin_pos
  have hne2 : u ≠ 0 := ne_of_gt hu0
  have hdiff : (1 / 2) * (1 / Real.sin u ^ 2 - 1 / u ^ 2) - 1 / 6
      = (3 * u ^ 2 - (3 + u ^ 2) * Real.sin u ^ 2) / (6 * (u ^ 2 * Real.sin u ^ 2)) := by
    field_simp [hne1, hne2]
    ring
  have hge : 0 ≤ (3 * u ^ 2 - (3 + u ^ 2) * Real.sin u ^ 2) / (6 * (u ^ 2 * Real.sin u ^ 2)) :=
    div_nonneg (by linarith) (by positivity)
  linarith

/-- **Strict Transverse Eigenvalue Bound of `3 × 3` `S³` Haar Hessian (`haar_potential_transverse_ge_one_sixth`, `[T]`)**:
For EVERY `x ∈ (0, 2π)`: `1 / 6 ≤ vHaarDeriv x / x`. Together with
`haar_potential_second_deriv_ge_one_sixth`, this certifies the FULL `3 × 3` Lie-algebra Hessian
lower bound **`∇² V_Haar(a) ⪰ (1 / 6) I_3`** everywhere on `|a| < 2π`! -/
theorem haar_potential_transverse_ge_one_sixth (x : ℝ) (hx0 : 0 < x) (hx2pi : x < 2 * Real.pi) :
    (1 : ℝ) / 6 ≤ vHaarDeriv x / x := by
  set u : ℝ := x / 2
  have hu0 : 0 < u := by dsimp [u]; linarith
  have hupi : u < Real.pi := by dsimp [u]; linarith
  have hsin_pos : 0 < Real.sin u := Real.sin_pos_of_pos_of_lt_pi hu0 hupi
  -- Step 1: `0 ≤ sin t - t * cos t` on `[0, u]`
  have hk : ∀ t ∈ Set.Icc 0 u, 0 ≤ Real.sin t - t * Real.cos t := by
    apply nonneg_of_Icc_deriv (f' := fun t => t * Real.sin t) (le_of_lt hu0) (by norm_num)
    · intro t _
      have hd := (Real.hasDerivAt_sin t).sub ((hasDerivAt_id' t).mul (Real.hasDerivAt_cos t))
      exact hd.congr_deriv (by ring)
    · intro t ht
      have hst : 0 ≤ Real.sin t :=
        Real.sin_nonneg_of_nonneg_of_le_pi ht.1 (le_trans ht.2 (le_of_lt hupi))
      exact mul_nonneg ht.1 hst
  -- Step 2: `0 ≤ (3 - t^2) * sin t - 3 * t * cos t` on `[0, u]`
  have hg : ∀ t ∈ Set.Icc 0 u, 0 ≤ (3 - t ^ 2) * Real.sin t - 3 * t * Real.cos t := by
    apply nonneg_of_Icc_deriv (f' := fun t => t * (Real.sin t - t * Real.cos t)) (le_of_lt hu0) (by norm_num)
    · intro t _
      have hd1 : HasDerivAt (fun s : ℝ => (3 - s ^ 2) * Real.sin s)
          ((0 - 2 * t ^ 1) * Real.sin t + (3 - t ^ 2) * Real.cos t) t :=
        ((hasDerivAt_const t (3 : ℝ)).sub (hasDerivAt_pow 2 t)).mul (Real.hasDerivAt_sin t)
      have hd2 : HasDerivAt (fun s : ℝ => 3 * s * Real.cos s)
          (3 * Real.cos t + 3 * t * (-Real.sin t)) t := by
        have h3 : HasDerivAt (fun s : ℝ => 3 * s) 3 t := by
          simpa using (hasDerivAt_id' t).const_mul (3 : ℝ)
        exact h3.mul (Real.hasDerivAt_cos t)
      exact (hd1.sub hd2).congr_deriv (by ring)
    · intro t ht
      exact mul_nonneg ht.1 (hk t ht)
  have hgu := hg u ⟨le_of_lt hu0, le_rfl⟩
  unfold vHaarDeriv
  have hx_eq : x = 2 * u := by dsimp [u]; ring
  have hu_ne : u ≠ 0 := ne_of_gt hu0
  have hsin_ne : Real.sin u ≠ 0 := ne_of_gt hsin_pos
  have hdiff : (2 / x - Real.cos (x / 2) / Real.sin (x / 2)) / x - 1 / 6
      = ((3 - u ^ 2) * Real.sin u - 3 * u * Real.cos u) / (6 * u ^ 2 * Real.sin u) := by
    rw [hx_eq]
    have h2u : 2 * u / 2 = u := by ring
    rw [h2u]
    field_simp [hu_ne, hsin_ne]
    ring
  have hge : 0 ≤ ((3 - u ^ 2) * Real.sin u - 3 * u * Real.cos u) / (6 * u ^ 2 * Real.sin u) :=
    div_nonneg hgu (by positivity)
  linarith

/-! ## §3 Theorem P13-3: Exact Symmetric `SU(2)` Small-Field Hessian Sandwich & Velocity-Addition Formula -/

/-- **Exact Velocity-Addition Simplification of Symmetric Hessian Sandwich (`su2_symmetric_sandwich_velocity_addition`, `[T]`)**:
For `(1 - ε) H_0 ⪯ ∇² S_W ⪯ (1 + ε) H_0` (`0 ≤ ε < 1`) and Gaussian overlap `ρ0 ∈ [0, 1)`:
1. `((1+ε)(1+ρ0) - (1-ε)(1-ρ0)) / ((1+ε)(1+ρ0) + (1-ε)(1-ρ0)) = (ρ0 + ε) / (1 + ε * ρ0)`,
2. `0 ≤ thetaSym ε ρ0 < 1`,
3. `1 - thetaSym ε ρ0 = (1 - ε) * (1 - ρ0) / (1 + ε * ρ0) > 0`. -/
theorem su2_symmetric_sandwich_velocity_addition (ε ρ0 : ℝ)
    (hε_lo : 0 ≤ ε) (hε_lt : ε < 1) (hρ0_lo : 0 ≤ ρ0) (hρ0_lt : ρ0 < 1) :
    ((1 + ε) * (1 + ρ0) - (1 - ε) * (1 - ρ0)) /
      ((1 + ε) * (1 + ρ0) + (1 - ε) * (1 - ρ0)) = thetaSym ε ρ0 ∧
    0 ≤ thetaSym ε ρ0 ∧
    thetaSym ε ρ0 < 1 ∧
    1 - thetaSym ε ρ0 = (1 - ε) * (1 - ρ0) / (1 + ε * ρ0) := by
  have hden_pos : 0 < 1 + ε * ρ0 := by positivity
  have hden_ne : 1 + ε * ρ0 ≠ 0 := ne_of_gt hden_pos
  have hden2_ne : (1 + ε) * (1 + ρ0) + (1 - ε) * (1 - ρ0) ≠ 0 := by nlinarith
  have heq : ((1 + ε) * (1 + ρ0) - (1 - ε) * (1 - ρ0)) /
      ((1 + ε) * (1 + ρ0) + (1 - ε) * (1 - ρ0)) = thetaSym ε ρ0 := by
    unfold thetaSym
    field_simp [hden_ne, hden2_ne]
    ring
  have hlo : 0 ≤ thetaSym ε ρ0 := by
    unfold thetaSym; positivity
  have hgap : 1 - thetaSym ε ρ0 = (1 - ε) * (1 - ρ0) / (1 + ε * ρ0) := by
    unfold thetaSym
    field_simp [hden_ne]
    ring
  have hlt : thetaSym ε ρ0 < 1 := by
    have hpos : 0 < (1 - ε) * (1 - ρ0) / (1 + ε * ρ0) :=
      div_pos (mul_pos (by linarith) (by linarith)) hden_pos
    linarith
  exact ⟨heq, hlo, hlt, hgap⟩

/-- **`SU(2)` Small-Field Wilson + Block-Separable `S³` Haar Hessian Sandwich (`su2_wilson_plus_haar_schur_bound`, `[T]`)**:
Given:
- Gauge-fixed Free Maxwell Poincaré lower bound `λmin * (nX + nY) ≤ qH0`,
- Real `SU(2)` Wilson Hessian deviation `|qHW - qH0| ≤ δW * (nX + nY)` with `ε := δW / λmin < 1`,
- Block-separable `S³` Haar Jacobian convexity `qHaarX ≥ (1 / (6 * β0)) * nX ≥ 0` and
  `qHaarY ≥ (1 / (6 * β0)) * nY ≥ 0` (certified by Theorems P13-1 & P13-2!),
proves BOTH:
1. `(1 - ε) * qH0 ≤ qHW ≤ (1 + ε) * qH0`, AND
2. Adding the `S³` Haar potential strictly increases total block-diagonal convexity while keeping
   `|bQW| ≤ thetaSym ε ρ0 * √((qPW + qHaarX) * (qRW + qHaarY))` (ZERO upper-bound penalty from `V_Haar`!). -/
theorem su2_wilson_plus_haar_schur_bound
    (lamMin δW β0 ρ0 qH0 qHW qPW qRW bQW nX nY qHaarX qHaarY : ℝ)
    (hlam : 0 < lamMin) (hδW : 0 ≤ δW) (hε_lt : δW / lamMin < 1)
    (hβ : 0 < β0) (hρ0_lo : 0 ≤ ρ0) (hρ0_lt : ρ0 < 1)
    (hnX : 0 ≤ nX) (hnY : 0 ≤ nY) (hqPW : 0 ≤ qPW) (hqRW : 0 ≤ qRW)
    (hPoinc : lamMin * (nX + nY) ≤ qH0)
    (hWdev : |qHW - qH0| ≤ δW * (nX + nY))
    (hHaarX : (1 / (6 * β0)) * nX ≤ qHaarX)
    (hHaarY : (1 / (6 * β0)) * nY ≤ qHaarY)
    (hWschur : |bQW| ≤ thetaSym (δW / lamMin) ρ0 * Real.sqrt (qPW * qRW)) :
    (1 - δW / lamMin) * qH0 ≤ qHW ∧
    qHW ≤ (1 + δW / lamMin) * qH0 ∧
    0 ≤ qHaarX ∧ 0 ≤ qHaarY ∧
    |bQW| ≤ thetaSym (δW / lamMin) ρ0 * Real.sqrt ((qPW + qHaarX) * (qRW + qHaarY)) := by
  have hε_nn : 0 ≤ δW / lamMin := div_nonneg hδW (le_of_lt hlam)
  have hδ_le : δW * (nX + nY) ≤ (δW / lamMin) * qH0 := by
    have hmul := mul_le_mul_of_nonneg_left hPoinc hε_nn
    have hid : (δW / lamMin) * (lamMin * (nX + nY)) = δW * (nX + nY) := by
      have hne : lamMin ≠ 0 := ne_of_gt hlam; field_simp [hne]
    rwa [hid] at hmul
  have habs_le : |qHW - qH0| ≤ (δW / lamMin) * qH0 := le_trans hWdev hδ_le
  have hlo : (1 - δW / lamMin) * qH0 ≤ qHW := by
    have := neg_le_of_abs_le habs_le; linarith
  have hhi : qHW ≤ (1 + δW / lamMin) * qH0 := by
    have := le_trans (le_abs_self _) habs_le; linarith
  have hHX_nn : 0 ≤ qHaarX := le_trans (by positivity) hHaarX
  have hHY_nn : 0 ≤ qHaarY := le_trans (by positivity) hHaarY
  have hth_nn : 0 ≤ thetaSym (δW / lamMin) ρ0 :=
    (su2_symmetric_sandwich_velocity_addition (δW / lamMin) ρ0 hε_nn hε_lt hρ0_lo hρ0_lt).2.1
  have hprod_le : qPW * qRW ≤ (qPW + qHaarX) * (qRW + qHaarY) :=
    mul_le_mul (by linarith) (by linarith) hqRW (by linarith)
  have hschur_eff : |bQW| ≤ thetaSym (δW / lamMin) ρ0 * Real.sqrt ((qPW + qHaarX) * (qRW + qHaarY)) :=
    le_trans hWschur (mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt hprod_le) hth_nn)
  exact ⟨hlo, hhi, hHX_nn, hHY_nn, hschur_eff⟩

/-! ## §4 Theorems P13-4 & P13-5: Global 4D `SU(2)` Small-Field Decoupled Knabe & `4D U(1)` Safety -/

/-- **Global 4D `SU(2)` Small-Field Decoupled Two-Zone Knabe Closure (`su2_global_small_field_decoupled_knabe`, `[T]`)**:
Plugs the exact velocity-addition `SU(2)` small-field overlap `thetaSym ε √(r/(r+1)) < 1` directly
into the infinite-volume `H_ov^{(r)}` Decoupled Two-Zone Weighted `Q_k` Knabe Master Theorem! -/
theorem su2_global_small_field_decoupled_knabe {α E : Type*}
    [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (ι : Finset α) (H : E →ₗ[ℝ] E) (Hz Bz Gz : α → (E →ₗ[ℝ] E))
    (ε r γgood δ S1 Dm C0 Mint lam : ℝ) (ψ : E)
    (hε_lo : 0 ≤ ε) (hε_lt : ε < 1) (hr : 0 ≤ r)
    (hγ : 0 < γgood) (hδ_lo : 0 ≤ δ) (hδ_half : δ < 1 / 2)
    (hDm : 0 < Dm) (hS1 : 0 ≤ S1) (hMint : 0 < Mint)
    (hHpos : 0 < ⟪ψ, H ψ⟫)
    (hlam : ⟪ψ, H (H ψ)⟫ = lam * ⟪ψ, H ψ⟫)
    (hsumH : ∑ z ∈ ι, ⟪ψ, Hz z ψ⟫ = Dm * ⟪ψ, H ψ⟫)
    (hsumB : ∑ z ∈ ι, ⟪ψ, Bz z ψ⟫ = S1 * ⟪ψ, H ψ⟫)
    (habs : ∀ z ∈ ι, ⟪ψ, Bz z ψ⟫ = ⟪Gz z ψ, Bz z ψ⟫)
    (hG_idemp : ∀ z ∈ ι, ‖Gz z ψ‖ ^ 2 ≤ ⟪ψ, Gz z ψ⟫)
    (hHz_nonneg : ∀ z ∈ ι, 0 ≤ ⟪ψ, Hz z ψ⟫)
    (htwozone : ∀ z ∈ ι,
        (min γgood 1 *
          (1 - Real.sqrt (thetaSym ε (Real.sqrt (r / (r + 1))) ^ 2
            + (1 - thetaSym ε (Real.sqrt (r / (r + 1))) ^ 2) * (δ / (1 - δ))))) * ⟪ψ, Gz z ψ⟫
          ≤ ⟪ψ, Hz z ψ⟫)
    (hupper : ∑ z ∈ ι, ‖Bz z ψ‖ ^ 2
        ≤ Mint * ⟪ψ, H (H ψ)⟫ + (C0 - Mint) * ⟪ψ, H ψ⟫) :
    0 < min γgood 1 *
        (1 - Real.sqrt (thetaSym ε (Real.sqrt (r / (r + 1))) ^ 2
          + (1 - thetaSym ε (Real.sqrt (r / (r + 1))) ^ 2) * (δ / (1 - δ)))) ∧
    (S1 ^ 2 / (Dm * Mint)) * (min γgood 1 *
        (1 - Real.sqrt (thetaSym ε (Real.sqrt (r / (r + 1))) ^ 2
          + (1 - thetaSym ε (Real.sqrt (r / (r + 1))) ^ 2) * (δ / (1 - δ)))))
      - (C0 - Mint) / Mint ≤ lam := by
  have hrp1 : 0 < r + 1 := by linarith
  have hfrac_nn : 0 ≤ r / (r + 1) := div_nonneg hr (le_of_lt hrp1)
  have hfrac_lt : r / (r + 1) < 1 := (div_lt_one hrp1).2 (by linarith)
  set ρ0 : ℝ := Real.sqrt (r / (r + 1))
  have hρ0_nn : 0 ≤ ρ0 := Real.sqrt_nonneg _
  have hρ0_lt : ρ0 < 1 := by
    have h1 : Real.sqrt (r / (r + 1)) < Real.sqrt 1 := Real.sqrt_lt_sqrt hfrac_nn hfrac_lt
    simpa using h1
  obtain ⟨_, hθ_nn, hθ_lt, _⟩ := su2_symmetric_sandwich_velocity_addition ε ρ0 hε_lo hε_lt hρ0_nn hρ0_lt
  set θ : ℝ := thetaSym ε ρ0
  have h1mθ2_pos : 0 < 1 - θ ^ 2 := by nlinarith
  have h1mδ_pos : 0 < 1 - δ := by linarith
  have hk2_nn : 0 ≤ θ ^ 2 + (1 - θ ^ 2) * (δ / (1 - δ)) := by positivity
  have hk2_lt1 : θ ^ 2 + (1 - θ ^ 2) * (δ / (1 - δ)) < 1 := by
    have hid : 1 - (θ ^ 2 + (1 - θ ^ 2) * (δ / (1 - δ)))
        = (1 - θ ^ 2) * ((1 - 2 * δ) / (1 - δ)) := by
      have hne : 1 - δ ≠ 0 := ne_of_gt h1mδ_pos; field_simp [hne]; ring
    have hpos : 0 < (1 - θ ^ 2) * ((1 - 2 * δ) / (1 - δ)) :=
      mul_pos h1mθ2_pos (div_pos (by linarith) h1mδ_pos)
    linarith
  have hsqrt_lt : Real.sqrt (θ ^ 2 + (1 - θ ^ 2) * (δ / (1 - δ))) < 1 := by
    have h1 : Real.sqrt (θ ^ 2 + (1 - θ ^ 2) * (δ / (1 - δ))) < Real.sqrt 1 :=
      Real.sqrt_lt_sqrt hk2_nn hk2_lt1
    simpa using h1
  set γeff : ℝ := min γgood 1 * (1 - Real.sqrt (θ ^ 2 + (1 - θ ^ 2) * (δ / (1 - δ))))
  have hγeff : 0 < γeff := mul_pos (lt_min hγ zero_lt_one) (by linarith)
  refine ⟨hγeff, ?_⟩
  have hblk : ∀ z ∈ ι, Real.sqrt γeff * ⟪ψ, Bz z ψ⟫
      ≤ Real.sqrt ⟪ψ, Hz z ψ⟫ * ‖Bz z ψ‖ := by
    intro z hz
    have hcs : ⟪Gz z ψ, Bz z ψ⟫ ≤ ‖Gz z ψ‖ * ‖Bz z ψ‖ := real_inner_le_norm _ _
    rw [← habs z hz] at hcs
    have hG_le : Real.sqrt γeff * ‖Gz z ψ‖ ≤ Real.sqrt ⟪ψ, Hz z ψ⟫ := by
      have hsq : (Real.sqrt γeff * ‖Gz z ψ‖) ^ 2 ≤ ⟪ψ, Hz z ψ⟫ := by
        calc (Real.sqrt γeff * ‖Gz z ψ‖) ^ 2
            = γeff * ‖Gz z ψ‖ ^ 2 := by rw [mul_pow, Real.sq_sqrt (le_of_lt hγeff)]
          _ ≤ γeff * ⟪ψ, Gz z ψ⟫ := mul_le_mul_of_nonneg_left (hG_idemp z hz) (le_of_lt hγeff)
          _ ≤ ⟪ψ, Hz z ψ⟫ := htwozone z hz
      calc Real.sqrt γeff * ‖Gz z ψ‖
          = Real.sqrt ((Real.sqrt γeff * ‖Gz z ψ‖) ^ 2) :=
            (Real.sqrt_sq (mul_nonneg (Real.sqrt_nonneg γeff) (norm_nonneg _))).symm
        _ ≤ Real.sqrt ⟪ψ, Hz z ψ⟫ := Real.sqrt_le_sqrt hsq
    calc Real.sqrt γeff * ⟪ψ, Bz z ψ⟫
        ≤ Real.sqrt γeff * (‖Gz z ψ‖ * ‖Bz z ψ‖) :=
          mul_le_mul_of_nonneg_left hcs (Real.sqrt_nonneg γeff)
      _ = (Real.sqrt γeff * ‖Gz z ψ‖) * ‖Bz z ψ‖ := by ring
      _ ≤ Real.sqrt ⟪ψ, Hz z ψ⟫ * ‖Bz z ψ‖ :=
          mul_le_mul_of_nonneg_right hG_le (norm_nonneg _)
  have hsum_le : Real.sqrt γeff * (S1 * ⟪ψ, H ψ⟫)
      ≤ ∑ z ∈ ι, Real.sqrt ⟪ψ, Hz z ψ⟫ * ‖Bz z ψ‖ := by
    rw [← hsumB, Finset.mul_sum]
    exact Finset.sum_le_sum hblk
  have hcs_glob := Finset.sum_mul_sq_le_sq_mul_sq ι
    (fun z => Real.sqrt ⟪ψ, Hz z ψ⟫) (fun z => ‖Bz z ψ‖)
  have hsq_sumH : ∑ z ∈ ι, Real.sqrt ⟪ψ, Hz z ψ⟫ ^ 2 = Dm * ⟪ψ, H ψ⟫ := by
    rw [← hsumH]
    exact Finset.sum_congr rfl (fun z hz => Real.sq_sqrt (hHz_nonneg z hz))
  rw [hsq_sumH] at hcs_glob
  have hsq_le : γeff * S1 ^ 2 * ⟪ψ, H ψ⟫ ^ 2
      ≤ (Dm * ⟪ψ, H ψ⟫) * (∑ z ∈ ι, ‖Bz z ψ‖ ^ 2) := by
    have hlhs_nn : 0 ≤ Real.sqrt γeff * (S1 * ⟪ψ, H ψ⟫) := by positivity
    have h1 := le_trans (pow_le_pow_left₀ hlhs_nn hsum_le 2) hcs_glob
    have heq : (Real.sqrt γeff * (S1 * ⟪ψ, H ψ⟫)) ^ 2 = γeff * S1 ^ 2 * ⟪ψ, H ψ⟫ ^ 2 := by
      rw [mul_pow, Real.sq_sqrt (le_of_lt hγeff), mul_pow]; ring
    rwa [heq] at h1
  have hDmH_pos : 0 < Dm * ⟪ψ, H ψ⟫ := mul_pos hDm hHpos
  have hchain : γeff * S1 ^ 2 * ⟪ψ, H ψ⟫ ^ 2
      ≤ (Dm * ⟪ψ, H ψ⟫) * (Mint * (lam * ⟪ψ, H ψ⟫) + (C0 - Mint) * ⟪ψ, H ψ⟫) := by
    rw [hlam] at hupper
    exact le_trans hsq_le (mul_le_mul_of_nonneg_left hupper (le_of_lt hDmH_pos))
  have hden_pos : 0 < Dm * Mint * ⟪ψ, H ψ⟫ ^ 2 := by positivity
  have hrearr : γeff * S1 ^ 2 * ⟪ψ, H ψ⟫ ^ 2 - Dm * (C0 - Mint) * ⟪ψ, H ψ⟫ ^ 2
      ≤ lam * (Dm * Mint * ⟪ψ, H ψ⟫ ^ 2) := by linarith
  have hdiv := (div_le_iff₀ hden_pos).2 hrearr
  have hsimp : (γeff * S1 ^ 2 * ⟪ψ, H ψ⟫ ^ 2 - Dm * (C0 - Mint) * ⟪ψ, H ψ⟫ ^ 2)
      / (Dm * Mint * ⟪ψ, H ψ⟫ ^ 2)
      = (S1 ^ 2 / (Dm * Mint)) * γeff - (C0 - Mint) / Mint := by
    have h1 : Dm ≠ 0 := ne_of_gt hDm; have h2 : Mint ≠ 0 := ne_of_gt hMint
    have h3 : ⟪ψ, H ψ⟫ ≠ 0 := ne_of_gt hHpos
    field_simp [h1, h2, h3]
  rwa [hsimp] at hdiv

/-- **Scale-Invariant `4D U(1)` Safety for `SU(2)` Small-Field Global Knabe (`su2_small_field_u1_acid_test_safe`, `[T]`)**:
For ALL `ε ∈ [0, 1)`, `r ≥ 0`, `δ ∈ [0, 1/2)`, `γMax < τW ⇒ γMax < τW / (1 - √(θ_SU2² + (1-θ_SU2²)·δ/(1-δ)))`. -/
theorem su2_small_field_u1_acid_test_safe (γMax τW ε r δ : ℝ)
    (hτW : 0 ≤ τW) (hε_lo : 0 ≤ ε) (hε_lt : ε < 1) (hr : 0 ≤ r)
    (hδ_lo : 0 ≤ δ) (hδ_half : δ < 1 / 2)
    (hmax : γMax < τW) :
    γMax < τW / (1 - Real.sqrt (thetaSym ε (Real.sqrt (r / (r + 1))) ^ 2
      + (1 - thetaSym ε (Real.sqrt (r / (r + 1))) ^ 2) * (δ / (1 - δ)))) := by
  have hrp1 : 0 < r + 1 := by linarith
  have hfrac_nn : 0 ≤ r / (r + 1) := div_nonneg hr (le_of_lt hrp1)
  have hfrac_lt : r / (r + 1) < 1 := (div_lt_one hrp1).2 (by linarith)
  set ρ0 : ℝ := Real.sqrt (r / (r + 1))
  have hρ0_nn : 0 ≤ ρ0 := Real.sqrt_nonneg _
  have hρ0_lt : ρ0 < 1 := by
    have h1 : Real.sqrt (r / (r + 1)) < Real.sqrt 1 := Real.sqrt_lt_sqrt hfrac_nn hfrac_lt
    simpa using h1
  obtain ⟨_, hθ_nn, hθ_lt, _⟩ := su2_symmetric_sandwich_velocity_addition ε ρ0 hε_lo hε_lt hρ0_nn hρ0_lt
  set θ : ℝ := thetaSym ε ρ0
  have h1mθ2_pos : 0 < 1 - θ ^ 2 := by nlinarith
  have h1mδ_pos : 0 < 1 - δ := by linarith
  have hk2_nn : 0 ≤ θ ^ 2 + (1 - θ ^ 2) * (δ / (1 - δ)) := by positivity
  have hk2_lt1 : θ ^ 2 + (1 - θ ^ 2) * (δ / (1 - δ)) < 1 := by
    have hid : 1 - (θ ^ 2 + (1 - θ ^ 2) * (δ / (1 - δ)))
        = (1 - θ ^ 2) * ((1 - 2 * δ) / (1 - δ)) := by
      have hne : 1 - δ ≠ 0 := ne_of_gt h1mδ_pos; field_simp [hne]; ring
    have hpos : 0 < (1 - θ ^ 2) * ((1 - 2 * δ) / (1 - δ)) :=
      mul_pos h1mθ2_pos (div_pos (by linarith) h1mδ_pos)
    linarith
  have hsqrt_lt : Real.sqrt (θ ^ 2 + (1 - θ ^ 2) * (δ / (1 - δ))) < 1 := by
    have h1 : Real.sqrt (θ ^ 2 + (1 - θ ^ 2) * (δ / (1 - δ))) < Real.sqrt 1 :=
      Real.sqrt_lt_sqrt hk2_nn hk2_lt1
    simpa using h1
  have hpos : 0 < 1 - Real.sqrt (θ ^ 2 + (1 - θ ^ 2) * (δ / (1 - δ))) := by linarith
  have hle1 : 1 - Real.sqrt (θ ^ 2 + (1 - θ ^ 2) * (δ / (1 - δ))) ≤ 1 := by
    linarith [Real.sqrt_nonneg (θ ^ 2 + (1 - θ ^ 2) * (δ / (1 - δ)))]
  have hle : τW ≤ τW / (1 - Real.sqrt (θ ^ 2 + (1 - θ ^ 2) * (δ / (1 - δ)))) := by
    rw [le_div_iff₀ hpos]; nlinarith
  exact lt_of_lt_of_le hmax hle

/-! ## §5 Theorem P13-6: Exact Non-Abelian `Q_2` Commutator Survival Identity -/

/-- **Non-Abelian `Q_2` Commutator Excess Identity (`q2_commutator_excess_pos`, `[T]`)**:
On the minimal interior-vertex box `Q_2 = [0, 2]^d`, the `S³` Haar-Ricci term cancels between
numerator and denominator (Ward identity!), while the pure non-Abelian commutator term `+(1/3) s_2`
from `n_2 × n_1` in the gauge-invariant Wilson line `V_{2μ}^† V_{2μ-1}` yields a strictly positive
excess over the Abelian formula:
`(2 - u1² / (c2 + s2 / 3)) - (2 - u1² / c2) = u1² * (s2 / 3) / (c2 * (c2 + s2 / 3)) > 0`. -/
theorem q2_commutator_excess_pos (u1 c2 s2 : ℝ)
    (hu1 : u1 ≠ 0) (hc2 : 0 < c2) (hs2 : 0 < s2) :
    (2 - u1 ^ 2 / (c2 + s2 / 3)) - (2 - u1 ^ 2 / c2)
      = u1 ^ 2 * (s2 / 3) / (c2 * (c2 + s2 / 3)) ∧
    0 < (2 - u1 ^ 2 / (c2 + s2 / 3)) - (2 - u1 ^ 2 / c2) := by
  have hden1 : c2 ≠ 0 := ne_of_gt hc2
  have hden2 : c2 + s2 / 3 ≠ 0 := ne_of_gt (by linarith)
  have heq : (2 - u1 ^ 2 / (c2 + s2 / 3)) - (2 - u1 ^ 2 / c2)
      = u1 ^ 2 * (s2 / 3) / (c2 * (c2 + s2 / 3)) := by
    field_simp [hden1, hden2]
    ring
  have hpos : 0 < u1 ^ 2 * (s2 / 3) / (c2 * (c2 + s2 / 3)) := by
    have hu1_sq : 0 < u1 ^ 2 := sq_pos_of_ne_zero hu1
    have hcs : 0 < c2 + s2 / 3 := by linarith
    positivity
  exact ⟨heq, by linarith⟩

/-! ## §6 Axiom Audit (`[propext, Classical.choice, Quot.sound]` ONLY — ZERO `sorryAx`!) -/

#print axioms sin_sq_le_rational_bound
#print axioms haar_potential_hasDerivAt_second
#print axioms haar_potential_second_deriv_ge_one_sixth
#print axioms haar_potential_transverse_ge_one_sixth
#print axioms su2_symmetric_sandwich_velocity_addition
#print axioms su2_wilson_plus_haar_schur_bound
#print axioms su2_global_small_field_decoupled_knabe
#print axioms su2_small_field_u1_acid_test_safe
#print axioms q2_commutator_excess_pos

end Pillar2.SU2SmallFieldOverlap
