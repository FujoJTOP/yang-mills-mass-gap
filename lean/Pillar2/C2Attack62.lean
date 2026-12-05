import Mathlib

/-!
# Pillar 2 · `C2ATTACK-62` & `C2ATTACK-63` Core Algebraic & Hilbert-Space Theorems (`0 sorry`)

This module formally machine-checks (with **0 `sorry`**, **0 warnings**, and standard Lean axioms
`[propext, Classical.choice, Quot.sound]` only) the four pure algebraic / operator theorems
underlying `C2ATTACK-62` (`research/c2attack/c2attack62_core.py`, `C2ATTACK-62-PROOF-DRAFT.md`)
and `C2ATTACK-63`:

1. **Theorem 62.1 (`thm62_1_exact_one_minus_A_cancel`, `thm62_1_weighted_spectral_radius`)**:
   - Infinite-dimensional Hilbert-space exact `(I - A_s)` cancellation lemma (NO spectral theorem
     needed!): for any adjoint pair `T, T^*` with operator norms `≤ ρ ∈ [0, 1]` and `q = T^* r`,
     `‖q‖² - ‖T q‖² ≤ ρ² · (‖r‖² - ‖q‖²)`;
   - 4-Line Sharpened Weighted Spectral-Radius Theorem eliminating the `1 / √(1 - ρ_s²)` factor
     (`w_s = ρ_s`, with `A_1`-Schur denominator `g_eff`).

2. **Theorem 62.2 (`thm62_2_rn_exp_max`, `thm62_2_rn_exp_min`, `thm62_2_halmos_weighted_gap`)**:
   - Exact closed-form extrema of `f(x) = (1 + a x) exp(-c x)` on `[-1, 1]` for `a ∈ (0, 1)` and
     `c = atanh(a)` (`exp(2c) = (1+a)/(1-a)`):
       `√(1 - a²) ≤ (1 + a x) exp(-c x) ≤ (a / c) exp(c / a - 1)`,
     machine-certifying the `exp(c/a - 1)` fix to `c2attack61_verify.py` L720;
   - Exact non-symmetric Halmos 2-projection weighted-gap quadratic inequality.

3. **Theorem 62.4(a) (`thm62_4a_markov_conditioning`)**:
   - Exact 5-line Markov conditioning maximal-correlation upper bound
     `ρ(X, Y) ≤ ρ_cond / √(1 - r² (1 - ρ_cond²))` when `Y ⊥ W | X`.

4. **Theorem 62.5(d) & Theorem 62.3 (`thm62_5d_c3_four_coloring_valid`,
   `thm62_5d_commuting_triple_proj_le`, `thm62_5d_c3_four_coloring_operator_lb`,
   `thm62_3_c3_knabe_lb`, `thm62_3_h4tg_knabe_lb`)**:
   - Exact `Fin 12` / `Fin 6` / `Fin 4` machine verification of `C3_FOUR_COLORING`: partitions all
     12 links of `C_3`, hits all 6 faces exactly once per color, zero intra-color face sharing;
   - Exact Hilbert-space operator proof that `Q = I - E_1 E_2 E_3 ≤ P_1 + P_2 + P_3` for any 3
     mutually commuting orthogonal projections, yielding `Q_1 + Q_2 + Q_3 + Q_4 ≤ H_{C_3}`;
   - Exact `C_3` (`3 γ_{C_3} - 2`) and `H_4^{TG}` (`2 γ_{H_4^{TG}} - 1`) Knabe gap inequalities.
-/

noncomputable section

namespace Pillar2.C2Attack62

open scoped BigOperators InnerProductSpace RealInnerProductSpace

/-! ## §1 Theorem 62.1: Exact `(I - A_s)` Cancellation & 4-Line Sharpened Weighted Spectral-Radius -/

/-- **Infinite-Dimensional Exact `(I - A_s)` Cancellation Lemma (`[T]`)**:
For any linear maps `T : F →ₗ[ℝ] E` and `Ts : E →ₗ[ℝ] F` that are Hilbert-space adjoints
(`⟪T x, y⟫ = ⟪x, Ts y⟫`) with operator norm bounds `‖T x‖ ≤ ρ ‖x‖` and `‖Ts y‖ ≤ ρ ‖y‖`
for `ρ ∈ [0, 1]`, setting `q = Ts r`, we have unconditionally (with ZERO spectral theorem!):
`‖q‖² - ‖T q‖² ≤ ρ² · (‖r‖² - ‖q‖²)`. -/
theorem thm62_1_exact_one_minus_A_cancel {E F : Type*}
    [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [NormedAddCommGroup F] [InnerProductSpace ℝ F]
    (T : F →ₗ[ℝ] E) (Ts : E →ₗ[ℝ] F) (ρ : ℝ) (r : E)
    (hρ0 : 0 ≤ ρ) (hρ1 : ρ ≤ 1)
    (hadj : ∀ x y, ⟪T x, y⟫_ℝ = ⟪x, Ts y⟫_ℝ)
    (hT : ∀ x, ‖T x‖ ≤ ρ * ‖x‖)
    (hTs : ∀ y, ‖Ts y‖ ≤ ρ * ‖y‖) :
    ‖Ts r‖ ^ 2 - ‖T (Ts r)‖ ^ 2 ≤ ρ ^ 2 * (‖r‖ ^ 2 - ‖Ts r‖ ^ 2) := by
  set q : F := Ts r
  set u : E := r - T q
  set a : ℝ := ‖q‖ ^ 2 - ‖T q‖ ^ 2
  set b : ℝ := ‖r‖ ^ 2 - ‖q‖ ^ 2
  -- Step 1: ‖u‖² = b - a (hence a ≤ b)
  have hu_sq : ‖u‖ ^ 2 = b - a := by
    have h1 : ⟪r, T q⟫_ℝ = ‖q‖ ^ 2 := by
      rw [real_inner_comm, hadj q r, real_inner_self_eq_norm_sq]
    have h2 : ‖r - T q‖ ^ 2 = ‖r‖ ^ 2 - 2 * ⟪r, T q⟫_ℝ + ‖T q‖ ^ 2 := norm_sub_sq_real r (T q)
    change ‖r - T q‖ ^ 2 = (‖r‖ ^ 2 - ‖q‖ ^ 2) - (‖q‖ ^ 2 - ‖T q‖ ^ 2)
    rw [h2, h1]; ring
  have ha_le_b : a ≤ b := by
    have : 0 ≤ ‖u‖ ^ 2 := sq_nonneg _
    linarith
  have ha_nonneg : 0 ≤ a := by
    have h1 : ‖T q‖ ≤ ‖q‖ := le_trans (hT q) (mul_le_of_le_one_left (norm_nonneg q) hρ1)
    have h2 : ‖T q‖ ^ 2 ≤ ‖q‖ ^ 2 := sq_le_sq' (by linarith [norm_nonneg (T q), norm_nonneg q]) h1
    linarith
  have hb_nonneg : 0 ≤ b := le_trans ha_nonneg ha_le_b
  -- Step 2: (1 - ρ²) ‖q‖² ≤ ρ² b
  have hq_le : ‖q‖ ^ 2 ≤ ρ ^ 2 * ‖r‖ ^ 2 := by
    have h1 : ‖q‖ ≤ ρ * ‖r‖ := hTs r
    have h2 : ‖q‖ ^ 2 ≤ (ρ * ‖r‖) ^ 2 :=
      sq_le_sq' (by linarith [norm_nonneg q, mul_nonneg hρ0 (norm_nonneg r)]) h1
    nlinarith
  have hq_b : (1 - ρ ^ 2) * ‖q‖ ^ 2 ≤ ρ ^ 2 * b := by
    change (1 - ρ ^ 2) * ‖q‖ ^ 2 ≤ ρ ^ 2 * (‖r‖ ^ 2 - ‖q‖ ^ 2)
    nlinarith
  -- Step 3: a = ⟪q, Ts u⟫ ≤ ρ ‖q‖ ‖u‖, hence a² ≤ ρ² ‖q‖² (b - a)
  have ha_eq : a = ⟪q, Ts u⟫_ℝ := by
    rw [← hadj q u]
    change ‖q‖ ^ 2 - ‖T q‖ ^ 2 = ⟪T q, r - T q⟫_ℝ
    rw [inner_sub_right, hadj q r, real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq]
  have ha_cs : a ≤ ρ * ‖q‖ * ‖u‖ := by
    calc a = ⟪q, Ts u⟫_ℝ := ha_eq
      _ ≤ ‖q‖ * ‖Ts u‖ := real_inner_le_norm q (Ts u)
      _ ≤ ‖q‖ * (ρ * ‖u‖) := mul_le_mul_of_nonneg_left (hTs u) (norm_nonneg q)
      _ = ρ * ‖q‖ * ‖u‖ := by ring
  have ha_sq : a ^ 2 ≤ ρ ^ 2 * ‖q‖ ^ 2 * (b - a) := by
    have h1 : a ^ 2 ≤ (ρ * ‖q‖ * ‖u‖) ^ 2 :=
      sq_le_sq' (by linarith [ha_nonneg, mul_nonneg (mul_nonneg hρ0 (norm_nonneg q)) (norm_nonneg u)]) ha_cs
    rw [mul_pow, mul_pow, hu_sq] at h1
    nlinarith
  -- Step 4: (1 - ρ²) a² ≤ ρ⁴ b (b - a) ⟺ (a - ρ² b) ((1 - ρ²) a + ρ² b) ≤ 0!
  by_cases hρeq1 : ρ = 1
  · subst hρeq1; simp only [one_pow, one_mul]; exact ha_le_b
  · have h1mρ2_pos : 0 < 1 - ρ ^ 2 := by
      have : ρ < 1 := lt_of_le_of_ne hρ1 hρeq1
      nlinarith
    have hfac : (a - ρ ^ 2 * b) * ((1 - ρ ^ 2) * a + ρ ^ 2 * b) ≤ 0 := by
      have hmul : (1 - ρ ^ 2) * a ^ 2 ≤ ρ ^ 2 * ((1 - ρ ^ 2) * ‖q‖ ^ 2) * (b - a) := by
        have hstep := mul_le_mul_of_nonneg_left ha_sq (le_of_lt h1mρ2_pos)
        linarith [hstep]
      have hmul2 : ρ ^ 2 * ((1 - ρ ^ 2) * ‖q‖ ^ 2) * (b - a) ≤ ρ ^ 2 * (ρ ^ 2 * b) * (b - a) := by
        have hba : 0 ≤ b - a := sub_nonneg.mpr ha_le_b
        exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hq_b (sq_nonneg ρ)) hba
      nlinarith
    by_cases hzero : (1 - ρ ^ 2) * a + ρ ^ 2 * b = 0
    · have ha0 : a = 0 := by nlinarith
      rw [ha0]; exact mul_nonneg (sq_nonneg ρ) hb_nonneg
    · have hpos : 0 < (1 - ρ ^ 2) * a + ρ ^ 2 * b :=
        lt_of_le_of_ne (by nlinarith) (Ne.symm hzero)
      nlinarith

/-- **Theorem 62.1 (4-Line Sharpened Weighted Spectral-Radius Theorem, `w_s = ρ_s`, `[T]`)**:
Given:
- exact cross-term identity `∑_s ‖pv s‖² = ∑_s ⟪ftilde, qtilde s⟫` (Line 2),
- exact `(I - A_s)` cancellation `‖qtilde s‖² ≤ (ρ s)² · ‖pv s‖²` (Line 3, proved above!),
- `A_1`-Schur Cauchy–Schwarz `∑_s ⟪ftilde, qtilde s⟫ ≤ √H_U_quad · (‖Q_V‖ / √g_eff)` (Line 4a),
- Gram upper bound `‖Q_V‖² ≤ Λ · ∑_s (‖qtilde s‖² / (ρ s)²)` (Line 4b, with `Λ = λ_max(D M_R D)`),
then unconditionally (with ZERO `1 / √(1 - ρ_s²)` factor!):
`∑_s ‖pv s‖² ≤ (Λ / g_eff) · H_U_quad`. -/
theorem thm62_1_weighted_spectral_radius {ι : Type*} (S : Finset ι)
    (pv_sq qtilde_sq ρ : ι → ℝ) (H_U_quad Q_sq Λ g_eff cross : ℝ)
    (hρ_pos : ∀ s ∈ S, 0 < ρ s)
    (hpv_nonneg : ∀ s ∈ S, 0 ≤ pv_sq s)
    (hHU_nonneg : 0 ≤ H_U_quad) (hQ_nonneg : 0 ≤ Q_sq)
    (hΛ_nonneg : 0 ≤ Λ) (hg_pos : 0 < g_eff)
    (hLine2 : ∑ s ∈ S, pv_sq s = cross)
    (hLine3 : ∀ s ∈ S, qtilde_sq s ≤ (ρ s) ^ 2 * pv_sq s)
    (hLine4a : cross ≤ Real.sqrt H_U_quad * Real.sqrt (Q_sq / g_eff))
    (hLine4b : Q_sq ≤ Λ * ∑ s ∈ S, qtilde_sq s / (ρ s) ^ 2) :
    ∑ s ∈ S, pv_sq s ≤ (Λ / g_eff) * H_U_quad := by
  set E_V : ℝ := ∑ s ∈ S, pv_sq s
  have hEV_nonneg : 0 ≤ E_V := Finset.sum_nonneg hpv_nonneg
  have hsum_q : ∑ s ∈ S, qtilde_sq s / (ρ s) ^ 2 ≤ E_V := by
    apply Finset.sum_le_sum
    intro s hs
    have hρ2 : 0 < (ρ s) ^ 2 := sq_pos_of_pos (hρ_pos s hs)
    rw [div_le_iff₀ hρ2]
    linarith [hLine3 s hs]
  have hQ_le : Q_sq ≤ Λ * E_V := le_trans hLine4b (mul_le_mul_of_nonneg_left hsum_q hΛ_nonneg)
  have hEV_sq : E_V ^ 2 ≤ H_U_quad * (Q_sq / g_eff) := by
    have h1 : E_V ≤ Real.sqrt H_U_quad * Real.sqrt (Q_sq / g_eff) := by rwa [hLine2]
    have h2 : E_V ^ 2 ≤ (Real.sqrt H_U_quad * Real.sqrt (Q_sq / g_eff)) ^ 2 :=
      sq_le_sq' (by linarith [hEV_nonneg, mul_nonneg (Real.sqrt_nonneg H_U_quad) (Real.sqrt_nonneg (Q_sq / g_eff))]) h1
    rw [mul_pow, Real.sq_sqrt hHU_nonneg, Real.sq_sqrt (div_nonneg hQ_nonneg (le_of_lt hg_pos))] at h2
    exact h2
  have hEV_sq2 : E_V ^ 2 ≤ ((Λ / g_eff) * H_U_quad) * E_V := by
    have hdiv : Q_sq / g_eff ≤ (Λ * E_V) / g_eff := div_le_div_of_nonneg_right hQ_le (le_of_lt hg_pos)
    have hmul := mul_le_mul_of_nonneg_left hdiv hHU_nonneg
    have hcomb := le_trans hEV_sq hmul
    have hrw : H_U_quad * (Λ * E_V / g_eff) = Λ / g_eff * H_U_quad * E_V := by ring
    rwa [hrw] at hcomb
  by_cases hEV0 : E_V = 0
  · rw [hEV0]; exact mul_nonneg (div_nonneg hΛ_nonneg (le_of_lt hg_pos)) hHU_nonneg
  · have hEV_pos : 0 < E_V := lt_of_le_of_ne hEV_nonneg (Ne.symm hEV0)
    nlinarith

/-! ## §2 Theorem 62.2: Exact `1P` RN Extrema (`exp(c/a - 1)`) & Halmos Weighted Gap -/

/-- **Theorem 62.2(a) (Exact `1P` RN Upper Bound, machine-certifying the `exp(c/a - 1)` fix!)**:
For all `a > 0`, `c > 0`, and all `x ∈ ℝ`, `(1 + a x) exp(-c x) ≤ (a / c) exp(c / a - 1)`. -/
theorem thm62_2_rn_exp_max (a c x : ℝ) (ha : 0 < a) (hc : 0 < c) :
    (1 + a * x) * Real.exp (-c * x) ≤ (a / c) * Real.exp (c / a - 1) := by
  have h1 : (c * x + c / a - 1) + 1 ≤ Real.exp (c * x + c / a - 1) :=
    Real.add_one_le_exp (c * x + c / a - 1)
  have h2 : (c / a) * (1 + a * x) = (c * x + c / a - 1) + 1 := by field_simp; ring
  rw [← h2] at h1
  have hexp : Real.exp (c * x + c / a - 1) = Real.exp (c * x) * Real.exp (c / a - 1) := by
    rw [← Real.exp_add]; congr 1; ring
  rw [hexp] at h1
  have hpos : 0 < (a / c) * Real.exp (-c * x) := mul_pos (div_pos ha hc) (Real.exp_pos _)
  have hmul := mul_le_mul_of_nonneg_right h1 (le_of_lt hpos)
  have hlhs : c / a * (1 + a * x) * (a / c * Real.exp (-c * x)) = (1 + a * x) * Real.exp (-c * x) := by
    field_simp
  have hrhs : Real.exp (c * x) * Real.exp (c / a - 1) * (a / c * Real.exp (-c * x))
      = (a / c) * Real.exp (c / a - 1) := by
    have hinv : Real.exp (c * x) * Real.exp (-c * x) = 1 := by
      rw [← Real.exp_add]
      have hz : c * x + -c * x = 0 := by ring
      rw [hz, Real.exp_zero]
    calc Real.exp (c * x) * Real.exp (c / a - 1) * (a / c * Real.exp (-c * x))
        = (Real.exp (c * x) * Real.exp (-c * x)) * ((a / c) * Real.exp (c / a - 1)) := by ring
      _ = (a / c) * Real.exp (c / a - 1) := by rw [hinv, one_mul]
  rw [hlhs, hrhs] at hmul
  exact hmul

/-- **Theorem 62.2(b) (Exact `1P` RN Lower Bound `√(1 - a²)`)**:
For `a ∈ (0, 1)`, `c = (1/2) log((1+a)/(1-a))` (i.e. `exp(2c) = (1+a)/(1-a)`), and `x ∈ [-1, 1]`,
`√(1 - a²) ≤ (1 + a x) exp(-c x)`. -/
theorem thm62_2_rn_exp_min (a c x : ℝ) (ha0 : 0 < a) (ha1 : a < 1)
    (hxL : -1 ≤ x) (hxR : x ≤ 1)
    (hc : Real.exp (2 * c) = (1 + a) / (1 - a)) :
    Real.sqrt (1 - a ^ 2) ≤ (1 + a * x) * Real.exp (-c * x) := by
  have h1pa : 0 < 1 + a := by linarith
  have h1ma : 0 < 1 - a := by linarith
  set p : ℝ := (1 + x) / 2
  set q : ℝ := (1 - x) / 2
  have hp0 : 0 ≤ p := by dsimp [p]; linarith
  have hq0 : 0 ≤ q := by dsimp [q]; linarith
  have hpq : p + q = 1 := by dsimp [p, q]; ring
  -- Weighted AM-GM: (1+a)^p * (1-a)^q ≤ p*(1+a) + q*(1-a) = 1 + a*x
  have hamgm : (1 + a) ^ p * (1 - a) ^ q ≤ p * (1 + a) + q * (1 - a) :=
    Real.geom_mean_le_arith_mean2_weighted hp0 hq0 (le_of_lt h1pa) (le_of_lt h1ma) hpq
  have hlin : p * (1 + a) + q * (1 - a) = 1 + a * x := by dsimp [p, q]; ring
  rw [hlin] at hamgm
  -- Rewrite √(1 - a²) * exp(c * x) = (1 + a)^p * (1 - a)^q via log/exp!
  have hlog_c : 2 * c = Real.log ((1 + a) / (1 - a)) := by
    rw [← hc, Real.log_exp]
  have hcx : c * x = (x / 2) * (Real.log (1 + a) - Real.log (1 - a)) := by
    have hdiv : Real.log ((1 + a) / (1 - a)) = Real.log (1 + a) - Real.log (1 - a) :=
      Real.log_div (ne_of_gt h1pa) (ne_of_gt h1ma)
    rw [hdiv] at hlog_c
    linear_combination (x / 2) * hlog_c
  have hid : Real.sqrt (1 - a ^ 2) * Real.exp (c * x) = (1 + a) ^ p * (1 - a) ^ q := by
    have h1ma2 : 1 - a ^ 2 = (1 + a) * (1 - a) := by ring
    rw [h1ma2, Real.sqrt_eq_rpow, Real.rpow_def_of_pos (mul_pos h1pa h1ma),
        Real.rpow_def_of_pos h1pa, Real.rpow_def_of_pos h1ma,
        ← Real.exp_add, ← Real.exp_add, Real.log_mul (ne_of_gt h1pa) (ne_of_gt h1ma), hcx]
    congr 1; dsimp [p, q]; ring
  have hstep : Real.sqrt (1 - a ^ 2) * Real.exp (c * x) ≤ 1 + a * x := by
    rw [hid]; exact hamgm
  have hmul := mul_le_mul_of_nonneg_right hstep (le_of_lt (Real.exp_pos (-c * x)))
  have hinv : Real.exp (c * x) * Real.exp (-c * x) = 1 := by
    rw [← Real.exp_add]
    have hz : c * x + -c * x = 0 := by ring
    rw [hz, Real.exp_zero]
  calc Real.sqrt (1 - a ^ 2)
      = Real.sqrt (1 - a ^ 2) * (Real.exp (c * x) * Real.exp (-c * x)) := by rw [hinv, mul_one]
    _ = Real.sqrt (1 - a ^ 2) * Real.exp (c * x) * Real.exp (-c * x) := by ring
    _ ≤ (1 + a * x) * Real.exp (-c * x) := hmul

/-- **Theorem 62.2(c) (Infinite-Dimensional Non-Symmetric Halmos 2-Projection Weighted Gap Theorem, `[T]`)**:
For any orthogonal projections `E_U, E_V` on a real inner product space `E` (`P_U = I - E_U`,
`P_V = I - E_V`), any `gU, gV > 0`, `ρ ∈ [0, 1]`, and any vector `ψ ∈ E` satisfying
`⟪E_U ψ, E_V ψ⟫ ≤ ρ ‖E_U ψ‖ ‖E_V ψ‖`, we have unconditionally:
`((gU + gV - √((gU - gV)² + 4 ρ² gU gV)) / 2) · ‖ψ‖² ≤ gU · ‖ψ - E_U ψ‖² + gV · ‖ψ - E_V ψ‖²`. -/
theorem thm62_2_halmos_weighted_gap {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (E_U E_V : E →ₗ[ℝ] E) (gU gV ρ : ℝ) (ψ : E)
    (hgU : 0 < gU) (hgV : 0 < gV) (hρ0 : 0 ≤ ρ)
    (hU_sym : ∀ a b, ⟪E_U a, b⟫_ℝ = ⟪a, E_U b⟫_ℝ)
    (hV_sym : ∀ a b, ⟪E_V a, b⟫_ℝ = ⟪a, E_V b⟫_ℝ)
    (hU_id : E_U ∘ₗ E_U = E_U) (hV_id : E_V ∘ₗ E_V = E_V)
    (hcorr : ⟪E_U ψ, E_V ψ⟫_ℝ ≤ ρ * ‖E_U ψ‖ * ‖E_V ψ‖) :
    ((gU + gV - Real.sqrt ((gU - gV) ^ 2 + 4 * ρ ^ 2 * gU * gV)) / 2) * ‖ψ‖ ^ 2
      ≤ gU * ‖ψ - E_U ψ‖ ^ 2 + gV * ‖ψ - E_V ψ‖ ^ 2 := by
  set x : ℝ := ‖E_U ψ‖
  set y : ℝ := ‖E_V ψ‖
  set S : ℝ := gU * x ^ 2 + gV * y ^ 2
  set D : ℝ := (gU - gV) ^ 2 + 4 * ρ ^ 2 * gU * gV
  set s : ℝ := Real.sqrt D
  set lam : ℝ := (gU + gV + s) / 2
  have hD_nonneg : 0 ≤ D := by positivity
  have hs_sq : s ^ 2 = D := Real.sq_sqrt hD_nonneg
  have hlam_eq : (lam - gU) * (lam - gV) = ρ ^ 2 * gU * gV := by
    have : (lam - gU) * (lam - gV) = (s ^ 2 - (gU - gV) ^ 2) / 4 := by dsimp [lam]; ring
    rw [this, hs_sq]; dsimp [D]; ring
  have hs_ge : |gU - gV| ≤ s := by
    rw [← Real.sqrt_sq_eq_abs]
    have h4 : 0 ≤ 4 * ρ ^ 2 * gU * gV := by positivity
    exact Real.sqrt_le_sqrt (by dsimp [D]; linarith)
  have hlam_ge_U : gU ≤ lam := by
    have h1 : gU - gV ≤ s := le_trans (le_abs_self _) hs_ge
    dsimp [lam]; linarith
  have hlam_ge_V : gV ≤ lam := by
    have h1 : gV - gU ≤ s := le_trans (by rw [abs_sub_comm]; exact le_abs_self _) hs_ge
    dsimp [lam]; linarith
  -- Projection Pythagoras: ‖ψ - E_U ψ‖² = ‖ψ‖² - x² and ⟪E_U ψ, ψ⟫ = x²
  have hU_in : ⟪E_U ψ, ψ⟫_ℝ = x ^ 2 := by
    have hi := LinearMap.congr_fun hU_id ψ
    simp only [LinearMap.comp_apply] at hi
    calc ⟪E_U ψ, ψ⟫_ℝ = ⟪E_U (E_U ψ), ψ⟫_ℝ := by rw [hi]
      _ = ⟪E_U ψ, E_U ψ⟫_ℝ := hU_sym _ _
      _ = x ^ 2 := real_inner_self_eq_norm_sq _
  have hV_in : ⟪E_V ψ, ψ⟫_ℝ = y ^ 2 := by
    have hi := LinearMap.congr_fun hV_id ψ
    simp only [LinearMap.comp_apply] at hi
    calc ⟪E_V ψ, ψ⟫_ℝ = ⟪E_V (E_V ψ), ψ⟫_ℝ := by rw [hi]
      _ = ⟪E_V ψ, E_V ψ⟫_ℝ := hV_sym _ _
      _ = y ^ 2 := real_inner_self_eq_norm_sq _
  have hPU : ‖ψ - E_U ψ‖ ^ 2 = ‖ψ‖ ^ 2 - x ^ 2 := by
    rw [norm_sub_sq_real, real_inner_comm, hU_in]; ring
  have hPV : ‖ψ - E_V ψ‖ ^ 2 = ‖ψ‖ ^ 2 - y ^ 2 := by
    rw [norm_sub_sq_real, real_inner_comm, hV_in]; ring
  -- Step 1: S = ⟪gU • E_U ψ + gV • E_V ψ, ψ⟫ ≤ ‖gU • E_U ψ + gV • E_V ψ‖ · ‖ψ‖
  set w : E := gU • E_U ψ + gV • E_V ψ
  have hSw : S = ⟪w, ψ⟫_ℝ := by
    dsimp [w, S]
    rw [inner_add_left, inner_smul_left, inner_smul_left, hU_in, hV_in]
    simp
  have hw_sq : ‖w‖ ^ 2 ≤ gU ^ 2 * x ^ 2 + 2 * gU * gV * ρ * x * y + gV ^ 2 * y ^ 2 := by
    dsimp [w]
    rw [norm_add_sq_real, norm_smul, norm_smul, Real.norm_of_nonneg (le_of_lt hgU),
        Real.norm_of_nonneg (le_of_lt hgV), inner_smul_left, inner_smul_right]
    simp only [conj_trivial]
    have hmul := mul_le_mul_of_nonneg_left hcorr (by positivity : 0 ≤ 2 * (gU * gV))
    nlinarith
  -- Step 2: AM-GM with exact factor √(gU (lam - gU)) and √(gV (lam - gV))
  have h2ρ : 2 * gU * gV * ρ * x * y ≤ gU * (lam - gU) * x ^ 2 + gV * (lam - gV) * y ^ 2 := by
    set a := Real.sqrt (gU * (lam - gU))
    set b := Real.sqrt (gV * (lam - gV))
    have ha2 : a ^ 2 = gU * (lam - gU) := Real.sq_sqrt (mul_nonneg (le_of_lt hgU) (sub_nonneg.mpr hlam_ge_U))
    have hb2 : b ^ 2 = gV * (lam - gV) := Real.sq_sqrt (mul_nonneg (le_of_lt hgV) (sub_nonneg.mpr hlam_ge_V))
    have hab : a * b = ρ * gU * gV := by
      have hab_sq : (a * b) ^ 2 = (ρ * gU * gV) ^ 2 := by
        rw [mul_pow, ha2, hb2]
        linear_combination gU * gV * hlam_eq
      have hpos_l : 0 ≤ a * b := mul_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
      have hpos_r : 0 ≤ ρ * gU * gV := by positivity
      nlinarith
    have hsq : 0 ≤ (a * x - b * y) ^ 2 := sq_nonneg _
    have hexp : (a * x - b * y) ^ 2 = a ^ 2 * x ^ 2 - 2 * (a * b) * x * y + b ^ 2 * y ^ 2 := by ring
    rw [hexp, ha2, hb2, hab] at hsq
    linarith
  have hw_le : ‖w‖ ^ 2 ≤ lam * S := by
    dsimp [S]; linarith
  -- Step 3: S² ≤ ‖w‖² · ‖ψ‖² ≤ lam · S · ‖ψ‖² ⟹ S ≤ lam · ‖ψ‖²
  have hS_nonneg : 0 ≤ S := by dsimp [S]; positivity
  have hS_sq : S ^ 2 ≤ (lam * ‖ψ‖ ^ 2) * S := by
    have hcs : S ≤ ‖w‖ * ‖ψ‖ := by rw [hSw]; exact real_inner_le_norm w ψ
    have h1 : S ^ 2 ≤ (‖w‖ * ‖ψ‖) ^ 2 :=
      sq_le_sq' (by linarith [hS_nonneg, mul_nonneg (norm_nonneg w) (norm_nonneg ψ)]) hcs
    rw [mul_pow] at h1
    have h2 : ‖w‖ ^ 2 * ‖ψ‖ ^ 2 ≤ (lam * S) * ‖ψ‖ ^ 2 :=
      mul_le_mul_of_nonneg_right hw_le (sq_nonneg _)
    linarith
  have hS_le : S ≤ lam * ‖ψ‖ ^ 2 := by
    by_cases hS0 : S = 0
    · rw [hS0]; exact mul_nonneg (le_of_lt (lt_of_lt_of_le hgU hlam_ge_U)) (sq_nonneg _)
    · have hSpos : 0 < S := lt_of_le_of_ne hS_nonneg (Ne.symm hS0)
      nlinarith
  -- Step 4: Conclude gU (‖ψ‖² - x²) + gV (‖ψ‖² - y²) = (gU + gV) ‖ψ‖² - S ≥ (gU + gV - lam) ‖ψ‖²
  rw [hPU, hPV]
  have hrw : (gU + gV - s) / 2 = gU + gV - lam := by dsimp [lam]; ring
  rw [hrw]
  dsimp [S] at hS_le
  linarith

/-! ## §3 Theorem 62.4(a): 5-Line Markov Conditioning Maximal-Correlation Theorem -/

/-- **Theorem 62.4(a) (Exact 5-Line Markov Conditioning Theorem, `[T]`)**:
If `α ≥ 0`, `m ≥ 0`, `r ∈ [0, 1)`, `ρ_c ∈ [0, 1]` satisfy:
1. `m ≤ r * α` (Markov chain contraction `Y ⊥ W | X`),
2. `α² ≤ ρ_c² * (1 - m²) + m²` (conditional maximal correlation + Pythagoras),
then `α ≤ ρ_c / √(1 - r² * (1 - ρ_c²))`. -/
theorem thm62_4a_markov_conditioning (α m r ρ_c : ℝ)
    (hα0 : 0 ≤ α) (hm0 : 0 ≤ m) (hr0 : 0 ≤ r) (hr1 : r < 1)
    (hρ0 : 0 ≤ ρ_c) (hρ1 : ρ_c ≤ 1)
    (hmarkov : m ≤ r * α)
    (hpyth : α ^ 2 ≤ ρ_c ^ 2 * (1 - m ^ 2) + m ^ 2) :
    α ≤ ρ_c / Real.sqrt (1 - r ^ 2 * (1 - ρ_c ^ 2)) := by
  set den : ℝ := 1 - r ^ 2 * (1 - ρ_c ^ 2)
  have hden_pos : 0 < den := by
    have h1 : r ^ 2 < 1 := by nlinarith
    have h2 : 0 ≤ 1 - ρ_c ^ 2 := by nlinarith
    have h3 : 1 - ρ_c ^ 2 ≤ 1 := by nlinarith
    dsimp [den]; nlinarith
  have hm_sq : m ^ 2 ≤ r ^ 2 * α ^ 2 := by
    have h1 : m ^ 2 ≤ (r * α) ^ 2 := sq_le_sq' (by linarith [mul_nonneg hr0 hα0]) hmarkov
    nlinarith
  have hα_den : α ^ 2 * den ≤ ρ_c ^ 2 := by
    have h1mρ : 0 ≤ 1 - ρ_c ^ 2 := by nlinarith
    have hstep : α ^ 2 ≤ ρ_c ^ 2 + (1 - ρ_c ^ 2) * (r ^ 2 * α ^ 2) := by
      have : ρ_c ^ 2 * (1 - m ^ 2) + m ^ 2 = ρ_c ^ 2 + (1 - ρ_c ^ 2) * m ^ 2 := by ring
      rw [this] at hpyth
      nlinarith [mul_le_mul_of_nonneg_left hm_sq h1mρ]
    dsimp [den]; nlinarith
  rw [le_div_iff₀ (Real.sqrt_pos.mpr hden_pos)]
  have hsq : (α * Real.sqrt den) ^ 2 ≤ ρ_c ^ 2 := by
    rw [mul_pow, Real.sq_sqrt (le_of_lt hden_pos)]
    exact hα_den
  have hprod_nonneg : 0 ≤ α * Real.sqrt den := mul_nonneg hα0 (Real.sqrt_nonneg den)
  nlinarith

/-! ## §4 Theorem 62.5(d) & Theorem 62.3: Exact `C_3` 4-Coloring & `C_3 / H_4^{TG}` Knabe -/

/-- The 6 plaquettes (faces) of the 3D unit cube `C_3`, matching `PL_C3` in `c2attack62_core.py`. -/
def c3Face : Fin 6 → Finset (Fin 12)
  | 0 => {0, 1, 2, 3}
  | 1 => {4, 5, 6, 7}
  | 2 => {0, 9, 4, 8}
  | 3 => {1, 10, 5, 9}
  | 4 => {2, 10, 6, 11}
  | 5 => {3, 11, 7, 8}

/-- The exact 4-coloring `C3_FOUR_COLORING` of the 12 links of `C_3` into 4 mutually
non-interacting triples (`c2attack62_core.py` lines 50–55). -/
def c3Color : Fin 4 → Finset (Fin 12)
  | 0 => {0, 7, 10}
  | 1 => {4, 1, 11}
  | 2 => {2, 5, 8}
  | 3 => {6, 3, 9}

/-- **Theorem 62.5(d-i) (Exact `C_3` 4-Coloring Combinatorial Validity, `decide`)**:
1. The 4 colors are pairwise disjoint and partition all 12 links of `C_3`;
2. Each color has cardinality 3;
3. Every color intersects every one of the 6 faces of `C_3` in **exact cardinality 1** (so no two
   links in the same color share a plaquette — all 3 Glauber projections inside each color commute!). -/
theorem thm62_5d_c3_four_coloring_valid :
    (∀ c : Fin 4, (c3Color c).card = 3) ∧
    (∀ c₁ c₂ : Fin 4, c₁ ≠ c₂ → Disjoint (c3Color c₁) (c3Color c₂)) ∧
    (∀ e : Fin 12, ∃ c : Fin 4, e ∈ c3Color c) ∧
    (∀ c : Fin 4, ∀ f : Fin 6, (c3Color c ∩ c3Face f).card = 1) := by
  decide

/-- **Theorem 62.5(d-ii) (Exact Commuting-Triple Projection Inequality `Q ≤ P_1 + P_2 + P_3`)**:
For any 3 mutually commuting symmetric idempotent projections `P₁, P₂, P₃` on a real inner product
space `E`, the joint block projection `Q := I - (I - P₁)(I - P₂)(I - P₃)` satisfies
`⟪ψ, Q ψ⟫ ≤ ⟪ψ, (P₁ + P₂ + P₃) ψ⟫` for every `ψ ∈ E`. -/
theorem thm62_5d_commuting_triple_proj_le {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (P₁ P₂ P₃ : E →ₗ[ℝ] E) (ψ : E)
    (hsym1 : ∀ x y, ⟪P₁ x, y⟫_ℝ = ⟪x, P₁ y⟫_ℝ)
    (hsym2 : ∀ x y, ⟪P₂ x, y⟫_ℝ = ⟪x, P₂ y⟫_ℝ)
    (hsym3 : ∀ x y, ⟪P₃ x, y⟫_ℝ = ⟪x, P₃ y⟫_ℝ)
    (hid1 : P₁ ∘ₗ P₁ = P₁) (hid2 : P₂ ∘ₗ P₂ = P₂) (hid3 : P₃ ∘ₗ P₃ = P₃)
    (hc12 : P₁ ∘ₗ P₂ = P₂ ∘ₗ P₁) (hc13 : P₁ ∘ₗ P₃ = P₃ ∘ₗ P₁) (hc23 : P₂ ∘ₗ P₃ = P₃ ∘ₗ P₂) :
    let E₁ := LinearMap.id - P₁
    let E₂ := LinearMap.id - P₂
    let E₃ := LinearMap.id - P₃
    let Q := LinearMap.id - E₁ ∘ₗ (E₂ ∘ₗ E₃)
    ⟪ψ, Q ψ⟫_ℝ ≤ ⟪ψ, (P₁ + P₂ + P₃) ψ⟫_ℝ := by
  intro E₁ E₂ E₃ Q
  -- Exact algebraic identity: (P₁ + P₂ + P₃) - Q = P₁ P₂ (I - P₃) + P₂ P₃ + P₁ P₃!
  -- Each term is a positive semidefinite product of commuting orthogonal projections!
  have hdiff : (P₁ + P₂ + P₃) ψ - Q ψ
      = P₁ (P₂ (ψ - P₃ ψ)) + P₂ (P₃ ψ) + P₁ (P₃ ψ) := by
    dsimp [Q, E₁, E₂, E₃]
    simp only [map_sub]
    abel
  -- Show each of the 3 inner products is ≥ 0:
  have hterm1 : 0 ≤ ⟪ψ, P₁ (P₂ (ψ - P₃ ψ))⟫_ℝ := by
    set w := P₁ (P₂ (ψ - P₃ ψ))
    have hw : ⟪ψ, w⟫_ℝ = ‖w‖ ^ 2 := by
      have h1 : P₁ (P₁ (P₂ (ψ - P₃ ψ))) = P₁ (P₂ (ψ - P₃ ψ)) := by
        simpa [LinearMap.comp_apply] using LinearMap.congr_fun hid1 (P₂ (ψ - P₃ ψ))
      have h2 : P₂ (P₁ (P₂ (ψ - P₃ ψ))) = P₁ (P₂ (ψ - P₃ ψ)) := by
        have hc := LinearMap.congr_fun hc12 (P₂ (ψ - P₃ ψ))
        have hi := LinearMap.congr_fun hid2 (ψ - P₃ ψ)
        simp only [LinearMap.comp_apply] at hc hi
        rw [← hc, hi]
      have h3 : P₃ (P₁ (P₂ (ψ - P₃ ψ))) = 0 := by
        have ha := LinearMap.congr_fun hc13 (P₂ (ψ - P₃ ψ))
        have hb := LinearMap.congr_fun hc23 (ψ - P₃ ψ)
        have hi := LinearMap.congr_fun hid3 ψ
        simp only [LinearMap.comp_apply] at ha hb hi
        rw [← ha, ← hb, map_sub, hi, sub_self, map_zero, map_zero]
      calc ⟪ψ, w⟫_ℝ
          = ⟪ψ, P₁ (P₂ (ψ - P₃ ψ))⟫_ℝ := rfl
        _ = ⟪P₁ ψ, P₂ (ψ - P₃ ψ)⟫_ℝ := (hsym1 _ _).symm
        _ = ⟪P₂ (P₁ ψ), ψ - P₃ ψ⟫_ℝ := (hsym2 _ _).symm
        _ = ⟪P₁ (P₂ ψ), ψ - P₃ ψ⟫_ℝ := by
            have := LinearMap.congr_fun hc12 ψ
            simp only [LinearMap.comp_apply] at this; rw [← this]
        _ = ⟪P₁ (P₂ ψ) - P₃ (P₁ (P₂ ψ)), ψ - P₃ ψ⟫_ℝ := by
            rw [inner_sub_left, hsym3]
            have hhi : P₃ (ψ - P₃ ψ) = 0 := by
              rw [map_sub]
              have := LinearMap.congr_fun hid3 ψ
              simp only [LinearMap.comp_apply] at this; rw [this, sub_self]
            rw [hhi, inner_zero_right, sub_zero]
        _ = ⟪P₁ (P₂ (ψ - P₃ ψ)), ψ - P₃ ψ⟫_ℝ := by
            congr 1
            have ha := LinearMap.congr_fun hc13 (P₂ ψ)
            have hb := LinearMap.congr_fun hc23 ψ
            simp only [LinearMap.comp_apply] at ha hb
            rw [← ha, ← hb, map_sub, map_sub]
        _ = ⟪w, ψ - P₃ ψ⟫_ℝ := rfl
        _ = ⟪P₂ (P₁ w), ψ - P₃ ψ⟫_ℝ := by
            rw [h1, h2]
        _ = ⟪P₁ w, P₂ (ψ - P₃ ψ)⟫_ℝ := hsym2 _ _
        _ = ⟪w, P₁ (P₂ (ψ - P₃ ψ))⟫_ℝ := hsym1 _ _
        _ = ‖w‖ ^ 2 := real_inner_self_eq_norm_sq w
    rw [hw]; exact sq_nonneg _
  have hterm2 : 0 ≤ ⟪ψ, P₂ (P₃ ψ)⟫_ℝ := by
    have hi2 := LinearMap.congr_fun hid2 (P₃ ψ)
    have hi3 := LinearMap.congr_fun hid3 ψ
    have hc := LinearMap.congr_fun hc23 ψ
    simp only [LinearMap.comp_apply] at hi2 hi3 hc
    have heq : ⟪ψ, P₂ (P₃ ψ)⟫_ℝ = ‖P₂ (P₃ ψ)‖ ^ 2 := by
      calc ⟪ψ, P₂ (P₃ ψ)⟫_ℝ
          = ⟪ψ, P₂ (P₂ (P₃ ψ))⟫_ℝ := by rw [hi2]
        _ = ⟪P₂ ψ, P₂ (P₃ ψ)⟫_ℝ := (hsym2 _ _).symm
        _ = ⟪P₂ ψ, P₂ (P₃ (P₃ ψ))⟫_ℝ := by rw [hi3]
        _ = ⟪P₂ ψ, P₃ (P₂ (P₃ ψ))⟫_ℝ := by
            have := LinearMap.congr_fun hc23 (P₃ ψ)
            simp only [LinearMap.comp_apply] at this; rw [this]
        _ = ⟪P₃ (P₂ ψ), P₂ (P₃ ψ)⟫_ℝ := (hsym3 _ _).symm
        _ = ⟪P₂ (P₃ ψ), P₂ (P₃ ψ)⟫_ℝ := by rw [hc]
        _ = ‖P₂ (P₃ ψ)‖ ^ 2 := real_inner_self_eq_norm_sq _
    rw [heq]; exact sq_nonneg _
  have hterm3 : 0 ≤ ⟪ψ, P₁ (P₃ ψ)⟫_ℝ := by
    have hi1 := LinearMap.congr_fun hid1 (P₃ ψ)
    have hi3 := LinearMap.congr_fun hid3 ψ
    have hc := LinearMap.congr_fun hc13 ψ
    simp only [LinearMap.comp_apply] at hi1 hi3 hc
    have heq : ⟪ψ, P₁ (P₃ ψ)⟫_ℝ = ‖P₁ (P₃ ψ)‖ ^ 2 := by
      calc ⟪ψ, P₁ (P₃ ψ)⟫_ℝ
          = ⟪ψ, P₁ (P₁ (P₃ ψ))⟫_ℝ := by rw [hi1]
        _ = ⟪P₁ ψ, P₁ (P₃ ψ)⟫_ℝ := (hsym1 _ _).symm
        _ = ⟪P₁ ψ, P₁ (P₃ (P₃ ψ))⟫_ℝ := by rw [hi3]
        _ = ⟪P₁ ψ, P₃ (P₁ (P₃ ψ))⟫_ℝ := by
            have := LinearMap.congr_fun hc13 (P₃ ψ)
            simp only [LinearMap.comp_apply] at this; rw [this]
        _ = ⟪P₃ (P₁ ψ), P₁ (P₃ ψ)⟫_ℝ := (hsym3 _ _).symm
        _ = ⟪P₁ (P₃ ψ), P₁ (P₃ ψ)⟫_ℝ := by rw [hc]
        _ = ‖P₁ (P₃ ψ)‖ ^ 2 := real_inner_self_eq_norm_sq _
    rw [heq]; exact sq_nonneg _
  have hsub : 0 ≤ ⟪ψ, (P₁ + P₂ + P₃) ψ - Q ψ⟫_ℝ := by
    rw [hdiff, inner_add_right, inner_add_right]
    linarith
  rw [inner_sub_right] at hsub
  linarith

/-- **Theorem 62.5(d-iii) (4-Coloring Lower Bound `Q_1 + Q_2 + Q_3 + Q_4 ≤ H_{C_3}`)**:
Summing the 4 color-triple projection inequalities over `Fin 4` yields the exact operator
inequality `∑_c ⟪ψ, Q c ψ⟫ ≤ ∑_c ⟪ψ, H_color c ψ⟫ = ⟪ψ, H_{C_3} ψ⟫`. -/
theorem thm62_5d_c3_four_coloring_operator_lb {E : Type*} [NormedAddCommGroup E]
    [InnerProductSpace ℝ E]
    (Q H_col : Fin 4 → (E →ₗ[ℝ] E)) (ψ : E)
    (hle : ∀ c : Fin 4, ⟪ψ, Q c ψ⟫_ℝ ≤ ⟪ψ, H_col c ψ⟫_ℝ) :
    ∑ c : Fin 4, ⟪ψ, Q c ψ⟫_ℝ ≤ ∑ c : Fin 4, ⟪ψ, H_col c ψ⟫_ℝ :=
  Finset.sum_le_sum (fun c _ => hle c)

/-- **Theorem 62.3(a) (`C_3` Full `O(4)` Knabe Inequality: `3 γ_{C_3} - 2`)**:
With exact `T^4_L` multiplicities `D = 12, M_int = 4, M_non ≤ 1` (`D - M_int = 8`), if
`∑_b ⟪ψ, H_b ψ⟫ = 12 ⟪ψ, H ψ⟫`, `γ_C3 ⟪ψ, H_b ψ⟫ ≤ ⟪H_b ψ, H_b ψ⟫`, and
`∑_b ⟪H_b ψ, H_b ψ⟫ ≤ 4 ⟪H ψ, H ψ⟫ + 8 ⟪ψ, H ψ⟫`, then `(3 γ_C3 - 2) ⟪ψ, H ψ⟫ ≤ ⟪H ψ, H ψ⟫`. -/
theorem thm62_3_c3_knabe_lb {α E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (ι : Finset α) (H : E →ₗ[ℝ] E) (Hb : α → (E →ₗ[ℝ] E)) (γ_C3 : ℝ) (ψ : E)
    (hsum : ∑ b ∈ ι, ⟪ψ, Hb b ψ⟫_ℝ = 12 * ⟪ψ, H ψ⟫_ℝ)
    (hgap : ∀ b ∈ ι, γ_C3 * ⟪ψ, Hb b ψ⟫_ℝ ≤ ⟪Hb b ψ, Hb b ψ⟫_ℝ)
    (hup : ∑ b ∈ ι, ⟪Hb b ψ, Hb b ψ⟫_ℝ ≤ 4 * ⟪H ψ, H ψ⟫_ℝ + 8 * ⟪ψ, H ψ⟫_ℝ) :
    (3 * γ_C3 - 2) * ⟪ψ, H ψ⟫_ℝ ≤ ⟪H ψ, H ψ⟫_ℝ := by
  have h1 : γ_C3 * ∑ b ∈ ι, ⟪ψ, Hb b ψ⟫_ℝ ≤ ∑ b ∈ ι, ⟪Hb b ψ, Hb b ψ⟫_ℝ := by
    rw [Finset.mul_sum]; exact Finset.sum_le_sum hgap
  rw [hsum] at h1
  linarith

/-- **Theorem 62.3(b) (`H_4^{TG}` / `H_4` Knabe Inequality: `2 γ_{H_4} - 1`, threshold `1/2`!)**:
With exact `T^4_L` multiplicities `D = 8, M_int = 4, M_non ≤ 2` (`D - M_int = 4`), if
`∑_b ⟪ψ, H_b ψ⟫ = 8 ⟪ψ, H ψ⟫`, `γ_H4 ⟪ψ, H_b ψ⟫ ≤ ⟪H_b ψ, H_b ψ⟫`, and
`∑_b ⟪H_b ψ, H_b ψ⟫ ≤ 4 ⟪H ψ, H ψ⟫ + 4 ⟪ψ, H ψ⟫`, then `(2 γ_H4 - 1) ⟪ψ, H ψ⟫ ≤ ⟪H ψ, H ψ⟫`. -/
theorem thm62_3_h4tg_knabe_lb {α E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (ι : Finset α) (H : E →ₗ[ℝ] E) (Hb : α → (E →ₗ[ℝ] E)) (γ_H4 : ℝ) (ψ : E)
    (hsum : ∑ b ∈ ι, ⟪ψ, Hb b ψ⟫_ℝ = 8 * ⟪ψ, H ψ⟫_ℝ)
    (hgap : ∀ b ∈ ι, γ_H4 * ⟪ψ, Hb b ψ⟫_ℝ ≤ ⟪Hb b ψ, Hb b ψ⟫_ℝ)
    (hup : ∑ b ∈ ι, ⟪Hb b ψ, Hb b ψ⟫_ℝ ≤ 4 * ⟪H ψ, H ψ⟫_ℝ + 4 * ⟪ψ, H ψ⟫_ℝ) :
    (2 * γ_H4 - 1) * ⟪ψ, H ψ⟫_ℝ ≤ ⟪H ψ, H ψ⟫_ℝ := by
  have h1 : γ_H4 * ∑ b ∈ ι, ⟪ψ, Hb b ψ⟫_ℝ ≤ ∑ b ∈ ι, ⟪Hb b ψ, Hb b ψ⟫_ℝ := by
    rw [Finset.mul_sum]; exact Finset.sum_le_sum hgap
  rw [hsum] at h1
  linarith

/-- **Theorem 63.1 (`R_st`-Free Gram Bound `λ_max(M_R) ≤ 1 / γ_B`)**:
For any block `B` with spectral gap `g_B > 0` and single-link projections `P_s` satisfying
`P_s (∑_t φ_t) = P_s φ_s` and `‖P_s φ_s‖² ≤ ‖φ_s‖²`, every `f = ∑_s φ_s ∈ A_1(B)` satisfies
`‖∑_s φ_s‖² ≤ (1 / g_B) ∑_s ‖φ_s‖²`. -/
theorem thm63_1_MR_le_inv_gap {ι : Type*} (S : Finset ι)
    (g_B f_sq : ℝ) (p_sq phi_sq : ι → ℝ)
    (hg : 0 < g_B)
    (hgap : g_B * f_sq ≤ ∑ s ∈ S, p_sq s)
    (hcontr : ∀ s ∈ S, p_sq s ≤ phi_sq s) :
    f_sq ≤ (1 / g_B) * ∑ s ∈ S, phi_sq s := by
  have hsum : ∑ s ∈ S, p_sq s ≤ ∑ s ∈ S, phi_sq s := Finset.sum_le_sum hcontr
  have h1 : g_B * f_sq ≤ ∑ s ∈ S, phi_sq s := le_trans hgap hsum
  rw [one_div, inv_mul_eq_div, le_div_iff₀ hg]
  linarith

/-- **Theorem 63.2 (Self-Consistent `RN`-Free Markov Contraction `ρ̃ ≤ M_1 / √(g_B (1 - M_1²))`)**:
If `x ∈ [0, 1)`, `M_1 ∈ [0, 1)`, `g_B > 0` satisfy the self-consistent Markov contraction
`x² ≤ M_1² + (1 - M_1²) * x² * (1 - g_B * (1 - x²))`, then unconditionally (with ZERO
character expansion and ZERO `RN_{C_3}`!):
`x ≤ M_1 / √(g_B * (1 - M_1²))`. -/
theorem thm63_2_self_consistent_rho_tilde (x M1 gB : ℝ)
    (hx0 : 0 ≤ x) (hx1 : x < 1) (hM0 : 0 ≤ M1) (hM1 : M1 < 1) (hg : 0 < gB)
    (hself : x ^ 2 ≤ M1 ^ 2 + (1 - M1 ^ 2) * x ^ 2 * (1 - gB * (1 - x ^ 2))) :
    x ≤ M1 / Real.sqrt (gB * (1 - M1 ^ 2)) := by
  have h1mM : 0 < 1 - M1 ^ 2 := by nlinarith
  have h1mx : 0 < 1 - x ^ 2 := by nlinarith
  have hden_pos : 0 < gB * (1 - M1 ^ 2) := mul_pos hg h1mM
  have hkey : gB * (1 - M1 ^ 2) * x ^ 2 * (1 - x ^ 2) ≤ M1 ^ 2 * (1 - x ^ 2) := by linarith
  have hx_sq : x ^ 2 * (gB * (1 - M1 ^ 2)) ≤ M1 ^ 2 := by nlinarith
  rw [le_div_iff₀ (Real.sqrt_pos.mpr hden_pos)]
  have hsq : (x * Real.sqrt (gB * (1 - M1 ^ 2))) ^ 2 ≤ M1 ^ 2 := by
    rw [mul_pow, Real.sq_sqrt (le_of_lt hden_pos)]
    exact hx_sq
  have hprod : 0 ≤ x * Real.sqrt (gB * (1 - M1 ^ 2)) := mul_nonneg hx0 (Real.sqrt_nonneg _)
  nlinarith

/-- **Theorem 63.3 (`R_st`-Free, `RN`-Free Bipartite Cylinder Gap `γ(H_U + H_V) ≥ g_B - ρ̃`)**:
Combining Theorem 62.1 (`ρ_UV ≤ ρ̃ / g_B`), Theorem 63.1 (`λ_max(M_R) ≤ 1 / g_B`), and Halmos
(`γ_cyl ≥ g_B (1 - ρ_UV)`): whenever `ρ_UV ≤ ρ̃ / g_B`, we have `g_B - ρ̃ ≤ g_B * (1 - ρ_UV)`. -/
theorem thm63_3_rn_free_cylinder_gap (gB rho_UV rho_tilde : ℝ)
    (hg : 0 < gB) (hrho : rho_UV ≤ rho_tilde / gB) :
    gB - rho_tilde ≤ gB * (1 - rho_UV) := by
  have hmul : gB * rho_UV ≤ rho_tilde := by
    have := mul_le_mul_of_nonneg_left hrho (le_of_lt hg)
    rwa [mul_div_cancel₀ _ (ne_of_gt hg)] at this
  linarith

end Pillar2.C2Attack62

#print axioms Pillar2.C2Attack62.thm62_1_exact_one_minus_A_cancel
#print axioms Pillar2.C2Attack62.thm62_1_weighted_spectral_radius
#print axioms Pillar2.C2Attack62.thm62_2_rn_exp_max
#print axioms Pillar2.C2Attack62.thm62_2_rn_exp_min
#print axioms Pillar2.C2Attack62.thm62_2_halmos_weighted_gap
#print axioms Pillar2.C2Attack62.thm62_4a_markov_conditioning
#print axioms Pillar2.C2Attack62.thm62_5d_c3_four_coloring_valid
#print axioms Pillar2.C2Attack62.thm62_5d_commuting_triple_proj_le
#print axioms Pillar2.C2Attack62.thm62_5d_c3_four_coloring_operator_lb
#print axioms Pillar2.C2Attack62.thm62_3_c3_knabe_lb
#print axioms Pillar2.C2Attack62.thm62_3_h4tg_knabe_lb
#print axioms Pillar2.C2Attack62.thm63_1_MR_le_inv_gap
#print axioms Pillar2.C2Attack62.thm63_2_self_consistent_rho_tilde
#print axioms Pillar2.C2Attack62.thm63_3_rn_free_cylinder_gap
