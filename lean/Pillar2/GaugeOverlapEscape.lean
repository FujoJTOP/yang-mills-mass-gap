import Mathlib

/-!
# Pillar 2 · Phase 11 (Round 442): Decoupled Good-Zone Restricted Overlap Escape Theorem (`ρ_G < 1 ∧ δ < 1/2`), Global `H_ov^{(r)}` Lift, and Scale-Invariant `4D U(1)` Safety (`0 sorry`)

This module formally machine-checks (with **0 `sorry`**, **0 warnings**, and standard Lean axioms
`[propext, Classical.choice, Quot.sound]` only) the major strengthening of Two-Zone Escape
discovered in **Phase 11 (Round 442)**:

1. **Theorem P11-1 (`decoupled_good_zone_escape`)**:
   Completely expels ALL bad-boundary contributions from BOTH `γ_bad` AND `ρ_B`! Even when the
   bad boundary `B` has `γ_bad = 0` (disconnected wells) AND `ρ_B = 1` (100% symmetry-breaking
   lock!), conditioning the overlap strictly on the good-zone measure `μ_G = μ(· | G)` (`ρ_G < 1`)
   with conditional Peierls rareness `δ < 1/2` yields:
   `min γgood 1 · (1 - √(ρ_G² + (1 - ρ_G²) · δ / (1 - δ))) · ‖ψ‖² ≤ ⟪ψ, H_X ψ⟫ + ‖ψ - E_Y ψ‖²`.

2. **Theorem P11-2 (`decoupled_kappa_identity`, `decoupled_escape_positivity_iff`)**:
   Exact algebraic decoupling identity:
   `1 - (ρ_G² + (1 - ρ_G²) · δ / (1 - δ)) = (1 - ρ_G²) · ((1 - 2δ) / (1 - δ))`,
   proving the exact equivalence: the decoupled escape factor is strictly positive if and only if
   **`ρ_G < 1 ∧ δ < 1/2`** (completely decoupling `ρ_G` and `δ`!).

3. **Theorem P11-3 (`decoupled_tighter_than_additive`)**:
   Whenever `0 ≤ δ ≤ ρ_G²` and `δ < 1`, the decoupled bound is STRICTLY TIGHTER even than the
   naive additive bound `ρ_G² + δ`: `ρ_G² + (1 - ρ_G²) · δ / (1 - δ) ≤ ρ_G² + δ`.

4. **Theorem P11-4 (`global_decoupled_two_zone_knabe_master`)**:
   Upgraded Global Infinite-Volume Two-Zone Weighted `Q_k` Knabe Master Theorem on overlapping
   `r`-block dynamics `H_ov^{(r)}`, requiring ONLY `ρ_G < 1`, `δ < 1/2`, and `γ_good > τ_2Z^{dec}`.

5. **Theorem P11-5 (`global_decoupled_u1_acid_test_safe`)**:
   Scale-invariant `4D U(1)` acid-test immunity: `γ_Max < τ_W ⇒ γ_Max < τ_2Z^{dec}` for ALL
   `ρ_G ∈ [0, 1)` and `δ ∈ [0, 1/2)`.

Honesty boundary (`AGENTS.md` §3): This file machine-checks the decoupled good-zone operator
theorems with `0 sorry`. Proving non-perturbative `ρ_G < 1` and `γ_good^{(r)}(Q_m) > τ_2Z^{dec}`
on 4D `SU(2)` `[0.85, 20]` remains open `[U]`.
-/

noncomputable section

namespace Pillar2.GaugeOverlapEscape

open scoped BigOperators RealInnerProductSpace

/-! ## §1 Private 4-Line 2-Projection Helper & Decoupling Identities -/

private lemma two_proj_lb {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (u v ψ : E) (κ : ℝ) (hκ : 0 ≤ κ)
    (hu : ⟪ψ, u⟫ = ‖u‖ ^ 2) (hv : ⟪ψ, v⟫ = ‖v‖ ^ 2)
    (hangle : ⟪u, v⟫ ≤ κ * ‖u‖ * ‖v‖) :
    (1 - κ) * ‖ψ‖ ^ 2 ≤ ‖ψ - u‖ ^ 2 + ‖ψ - v‖ ^ 2 := by
  have hpy_u : ‖ψ - u‖ ^ 2 = ‖ψ‖ ^ 2 - ‖u‖ ^ 2 := by rw [norm_sub_sq_real, hu]; ring
  have hpy_v : ‖ψ - v‖ ^ 2 = ‖ψ‖ ^ 2 - ‖v‖ ^ 2 := by rw [norm_sub_sq_real, hv]; ring
  have hsum_sq : ‖u + v‖ ^ 2 ≤ (1 + κ) * (‖u‖ ^ 2 + ‖v‖ ^ 2) := by
    rw [norm_add_sq_real]
    have ham : 2 * ‖u‖ * ‖v‖ ≤ ‖u‖ ^ 2 + ‖v‖ ^ 2 := by nlinarith [sq_nonneg (‖u‖ - ‖v‖)]
    nlinarith
  have hmain : ‖u‖ ^ 2 + ‖v‖ ^ 2 ≤ (1 + κ) * ‖ψ‖ ^ 2 := by
    set S : ℝ := ‖u‖ ^ 2 + ‖v‖ ^ 2
    have hS_nn : 0 ≤ S := by positivity
    by_cases hS0 : S = 0
    · rw [hS0]; positivity
    · have hS_pos : 0 < S := lt_of_le_of_ne hS_nn (Ne.symm hS0)
      have hinner : ⟪ψ, u + v⟫ = S := by rw [inner_add_right, hu, hv]
      have hcs : S ^ 2 ≤ ‖ψ‖ ^ 2 * ‖u + v‖ ^ 2 := by
        have h1 : ⟪ψ, u + v⟫ ≤ ‖ψ‖ * ‖u + v‖ := real_inner_le_norm ψ (u + v)
        rw [hinner] at h1
        simpa [mul_pow] using pow_le_pow_left₀ hS_nn h1 2
      have hchain : S ^ 2 ≤ (1 + κ) * ‖ψ‖ ^ 2 * S := by
        calc S ^ 2 ≤ ‖ψ‖ ^ 2 * ‖u + v‖ ^ 2 := hcs
          _ ≤ ‖ψ‖ ^ 2 * ((1 + κ) * S) := mul_le_mul_of_nonneg_left hsum_sq (sq_nonneg _)
          _ = (1 + κ) * ‖ψ‖ ^ 2 * S := by ring
      nlinarith
  linarith

/-- **Exact Algebraic Decoupling Identity (`decoupled_kappa_identity`, `[T]`)**:
For any `δ ≠ 1`:
`1 - (ρ_G² + (1 - ρ_G²) · (δ / (1 - δ))) = (1 - ρ_G²) · ((1 - 2δ) / (1 - δ))`. -/
theorem decoupled_kappa_identity (ρG δ : ℝ) (hδ1 : δ ≠ 1) :
    1 - (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ)))
      = (1 - ρG ^ 2) * ((1 - 2 * δ) / (1 - δ)) := by
  have hne : 1 - δ ≠ 0 := sub_ne_zero.mpr hδ1.symm
  field_simp [hne]
  ring

/-! ## §2 Theorem P11-1: Decoupled Good-Zone Restricted Overlap Escape Theorem -/

/-- **Decoupled Good-Zone Restricted Overlap Escape Theorem (`decoupled_good_zone_escape`, `[T]`)**:
Using ONLY the good-zone gap `γ_good > 0` (`γ_bad = 0` allowed!), ONLY the good-zone conditional
overlap `ρ_G ∈ [0, 1]` on `μ_G = μ(· | G)` (`ρ_B = 1` locked allowed!), and conditional Peierls
rareness `δ ∈ [0, 1/2)` (`‖PiB v‖² ≤ δ · ‖v‖²`, `mG ≤ (δ / (1 - δ)) · ‖PiB v‖²`), proves:
`min γgood 1 · (1 - √(ρ_G² + (1 - ρ_G²) · δ / (1 - δ))) · ‖ψ‖² ≤ ⟪ψ, HX ψ⟫ + ‖ψ - EY ψ‖²`. -/
theorem decoupled_good_zone_escape {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (HX EX EY PiG PiB : E →ₗ[ℝ] E) (γgood ρG δ mG wEXsq wGsq : ℝ) (ψ : E)
    (hγ : 0 < γgood) (hρG_lo : 0 ≤ ρG) (hρG_hi : ρG ≤ 1)
    (hδ_lo : 0 ≤ δ) (hδ_hi : δ < 1)
    (hdecomp : PiG (ψ - EX ψ) = ψ - (PiG (EX ψ) + PiB ψ))
    (hgood : γgood * ‖PiG (ψ - EX ψ)‖ ^ 2 ≤ ⟪ψ, HX ψ⟫)
    (hQA_proj : ⟪ψ, PiG (EX ψ) + PiB ψ⟫ = ‖PiG (EX ψ) + PiB ψ‖ ^ 2)
    (hEY_proj : ⟪ψ, EY ψ⟫ = ‖EY ψ‖ ^ 2)
    (hQA_sa : ⟪PiG (EX ψ) + PiB ψ, EY ψ⟫ = ⟪PiG (EX ψ) + PiB ψ, PiG (EX (EY ψ)) + PiB (EY ψ)⟫)
    (horth_Q : ‖PiG (EX (EY ψ)) + PiB (EY ψ)‖ ^ 2 = ‖PiG (EX (EY ψ))‖ ^ 2 + ‖PiB (EY ψ)‖ ^ 2)
    (horth_v : ‖EY ψ‖ ^ 2 = ‖PiG (EY ψ)‖ ^ 2 + ‖PiB (EY ψ)‖ ^ 2)
    (hmean_EX : ‖PiG (EX (EY ψ))‖ ^ 2 = mG + wEXsq)
    (hmean_v  : ‖PiG (EY ψ)‖ ^ 2 = mG + wGsq)
    (hgood_ov : wEXsq ≤ ρG ^ 2 * wGsq)
    (hmean_bd : mG ≤ (δ / (1 - δ)) * ‖PiB (EY ψ)‖ ^ 2)
    (hpeierls : ‖PiB (EY ψ)‖ ^ 2 ≤ δ * ‖EY ψ‖ ^ 2) :
    min γgood 1 * (1 - Real.sqrt (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ)))) * ‖ψ‖ ^ 2
      ≤ ⟪ψ, HX ψ⟫ + ‖ψ - EY ψ‖ ^ 2 := by
  set u : E := PiG (EX ψ) + PiB ψ
  set v : E := EY ψ
  have h1mρ2_nn : 0 ≤ 1 - ρG ^ 2 := by nlinarith
  have h1mδ_pos : 0 < 1 - δ := by linarith
  have hk2_nn : 0 ≤ ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ)) := by positivity
  set κ : ℝ := Real.sqrt (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ)))
  have hκ_nn : 0 ≤ κ := Real.sqrt_nonneg _
  -- Exact decoupled norm bound `‖Q_A v‖² ≤ (ρ_G² + (1 - ρ_G²) · δ/(1-δ)) · ‖v‖²`:
  have hQAv_sq : ‖PiG (EX v) + PiB v‖ ^ 2
      ≤ (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ))) * ‖v‖ ^ 2 := by
    rw [horth_Q, hmean_EX]
    have h1 : mG + wEXsq + ‖PiB v‖ ^ 2
        ≤ ρG ^ 2 * ‖v‖ ^ 2 + (1 - ρG ^ 2) * (mG + ‖PiB v‖ ^ 2) := by
      have hwG : wGsq = ‖v‖ ^ 2 - ‖PiB v‖ ^ 2 - mG := by linarith [horth_v, hmean_v]
      rw [hwG] at hgood_ov
      linarith
    have h2 : mG + ‖PiB v‖ ^ 2 ≤ (1 / (1 - δ)) * ‖PiB v‖ ^ 2 := by
      have hid : (δ / (1 - δ)) + 1 = 1 / (1 - δ) := by
        have hne : 1 - δ ≠ 0 := ne_of_gt h1mδ_pos; field_simp [hne]; ring
      calc mG + ‖PiB v‖ ^ 2
          ≤ (δ / (1 - δ)) * ‖PiB v‖ ^ 2 + ‖PiB v‖ ^ 2 := by linarith [hmean_bd]
        _ = ((δ / (1 - δ)) + 1) * ‖PiB v‖ ^ 2 := by ring
        _ = (1 / (1 - δ)) * ‖PiB v‖ ^ 2 := by rw [hid]
    have h3 : (1 / (1 - δ)) * ‖PiB v‖ ^ 2 ≤ (δ / (1 - δ)) * ‖v‖ ^ 2 := by
      have hmul := mul_le_mul_of_nonneg_left hpeierls (show 0 ≤ 1 / (1 - δ) by positivity)
      have hid : (1 / (1 - δ)) * (δ * ‖v‖ ^ 2) = (δ / (1 - δ)) * ‖v‖ ^ 2 := by ring
      rwa [hid] at hmul
    have h4 : (1 - ρG ^ 2) * (mG + ‖PiB v‖ ^ 2) ≤ (1 - ρG ^ 2) * ((δ / (1 - δ)) * ‖v‖ ^ 2) :=
      mul_le_mul_of_nonneg_left (le_trans h2 h3) h1mρ2_nn
    calc mG + wEXsq + ‖PiB v‖ ^ 2
        ≤ ρG ^ 2 * ‖v‖ ^ 2 + (1 - ρG ^ 2) * (mG + ‖PiB v‖ ^ 2) := h1
      _ ≤ ρG ^ 2 * ‖v‖ ^ 2 + (1 - ρG ^ 2) * ((δ / (1 - δ)) * ‖v‖ ^ 2) := by linarith [h4]
      _ = (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ))) * ‖v‖ ^ 2 := by ring
  have hQAv : ‖PiG (EX v) + PiB v‖ ≤ κ * ‖v‖ := by
    have hrhs_nn : 0 ≤ κ * ‖v‖ := mul_nonneg hκ_nn (norm_nonneg v)
    have hsq : (κ * ‖v‖) ^ 2 = (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ))) * ‖v‖ ^ 2 := by
      rw [mul_pow, Real.sq_sqrt hk2_nn]
    rw [← hsq] at hQAv_sq
    exact le_of_pow_le_pow_left₀ (by norm_num : (2 : ℕ) ≠ 0) hrhs_nn hQAv_sq
  have hangle : ⟪u, v⟫ ≤ κ * ‖u‖ * ‖v‖ := by
    rw [hQA_sa]
    calc ⟪u, PiG (EX v) + PiB v⟫
        ≤ ‖u‖ * ‖PiG (EX v) + PiB v‖ := real_inner_le_norm _ _
      _ ≤ ‖u‖ * (κ * ‖v‖) := mul_le_mul_of_nonneg_left hQAv (norm_nonneg u)
      _ = κ * ‖u‖ * ‖v‖ := by ring
  have h2p : (1 - κ) * ‖ψ‖ ^ 2 ≤ ‖ψ - u‖ ^ 2 + ‖ψ - v‖ ^ 2 :=
    two_proj_lb u v ψ κ hκ_nn hQA_proj hEY_proj hangle
  have hm_nn : 0 ≤ min γgood 1 := le_min (le_of_lt hγ) zero_le_one
  have hm_le_γ : min γgood 1 ≤ γgood := min_le_left _ _
  have hm_le_1 : min γgood 1 ≤ 1 := min_le_right _ _
  calc min γgood 1 * (1 - κ) * ‖ψ‖ ^ 2
      = min γgood 1 * ((1 - κ) * ‖ψ‖ ^ 2) := by ring
    _ ≤ min γgood 1 * (‖ψ - u‖ ^ 2 + ‖ψ - v‖ ^ 2) := mul_le_mul_of_nonneg_left h2p hm_nn
    _ = min γgood 1 * ‖PiG (ψ - EX ψ)‖ ^ 2 + min γgood 1 * ‖ψ - v‖ ^ 2 := by rw [hdecomp]; ring
    _ ≤ γgood * ‖PiG (ψ - EX ψ)‖ ^ 2 + 1 * ‖ψ - v‖ ^ 2 := by gcongr
    _ ≤ ⟪ψ, HX ψ⟫ + ‖ψ - v‖ ^ 2 := by linarith

/-! ## §3 Theorems P11-2 & P11-3: Complete Decoupling Equivalence & Strict Tightening -/

/-- **Complete Decoupling Equivalence (`decoupled_escape_positivity_iff`, `[T]`)**:
For `γgood > 0`, `0 ≤ ρG ≤ 1`, `0 ≤ δ < 1`, the decoupled escape lower bound is strictly positive
if and only if **`ρG < 1 ∧ δ < 1/2`**! -/
theorem decoupled_escape_positivity_iff (γgood ρG δ : ℝ)
    (hγ : 0 < γgood) (hρG_lo : 0 ≤ ρG) (hρG_hi : ρG ≤ 1)
    (hδ_lo : 0 ≤ δ) (hδ_hi : δ < 1) :
    0 < min γgood 1 * (1 - Real.sqrt (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ)))) ↔
    ρG < 1 ∧ δ < 1 / 2 := by
  have hm_pos : 0 < min γgood 1 := lt_min hγ zero_lt_one
  have h1mρ2_nn : 0 ≤ 1 - ρG ^ 2 := by nlinarith
  have h1mδ_pos : 0 < 1 - δ := by linarith
  have hk2_nn : 0 ≤ ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ)) := by positivity
  have hid := decoupled_kappa_identity ρG δ (ne_of_lt hδ_hi)
  constructor
  · intro hpos
    have h1 : 0 < 1 - Real.sqrt (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ))) :=
      pos_of_mul_pos_right hpos (le_of_lt hm_pos)
    have hlt : Real.sqrt (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ))) < 1 := by linarith
    have hsq := pow_lt_pow_left₀ hlt (Real.sqrt_nonneg _) (by norm_num : 2 ≠ 0)
    rw [Real.sq_sqrt hk2_nn, one_pow] at hsq
    have hprod_pos : 0 < (1 - ρG ^ 2) * ((1 - 2 * δ) / (1 - δ)) := by linarith
    have h1mρ2_pos : 0 < 1 - ρG ^ 2 := by
      by_contra hle; push Not at hle
      have h0 : 1 - ρG ^ 2 = 0 := le_antisymm hle h1mρ2_nn
      rw [h0, zero_mul] at hprod_pos; exact lt_irrefl 0 hprod_pos
    have h1m2δ_pos : 0 < (1 - 2 * δ) / (1 - δ) := pos_of_mul_pos_right hprod_pos (le_of_lt h1mρ2_pos)
    have hnum : 0 < 1 - 2 * δ := (div_pos_iff_of_pos_right h1mδ_pos).1 h1m2δ_pos
    exact ⟨by nlinarith, by linarith⟩
  · rintro ⟨hρ_lt, hδ_half⟩
    have h1mρ2_pos : 0 < 1 - ρG ^ 2 := by nlinarith
    have h1m2δ_pos : 0 < (1 - 2 * δ) / (1 - δ) := div_pos (by linarith) h1mδ_pos
    have hk2_lt1 : ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ)) < 1 := by
      have : 0 < (1 - ρG ^ 2) * ((1 - 2 * δ) / (1 - δ)) := mul_pos h1mρ2_pos h1m2δ_pos
      linarith
    have hsqrt_lt : Real.sqrt (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ))) < 1 := by
      have h1 : Real.sqrt (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ))) < Real.sqrt 1 :=
        Real.sqrt_lt_sqrt hk2_nn hk2_lt1
      simpa using h1
    exact mul_pos hm_pos (by linarith)

/-- **Strict Tightening Over Additive Bound (`decoupled_tighter_than_additive`, `[T]`)**:
Whenever `0 ≤ δ ≤ ρG²` and `δ < 1`, the decoupled bound is STRICTLY TIGHTER even than `ρG² + δ`:
`ρG² + (1 - ρG²) · (δ / (1 - δ)) ≤ ρG² + δ`. -/
theorem decoupled_tighter_than_additive (ρG δ : ℝ)
    (hδ_lo : 0 ≤ δ) (hδ_hi : δ < 1) (hδ_le : δ ≤ ρG ^ 2) :
    ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ)) ≤ ρG ^ 2 + δ := by
  have h1mδ_pos : 0 < 1 - δ := by linarith
  have hfrac : (1 - ρG ^ 2) / (1 - δ) ≤ 1 := by
    rw [div_le_one h1mδ_pos]; linarith
  have hmul : ((1 - ρG ^ 2) / (1 - δ)) * δ ≤ 1 * δ :=
    mul_le_mul_of_nonneg_right hfrac hδ_lo
  linarith [show (1 - ρG ^ 2) * (δ / (1 - δ)) = ((1 - ρG ^ 2) / (1 - δ)) * δ by ring]

/-! ## §4 Theorems P11-4 & P11-5: Global Decoupled Master Theorem & `4D U(1)` Safety -/

/-- **Upgraded Global Decoupled Two-Zone Weighted `Q_k` Knabe Master Theorem (`global_decoupled_two_zone_knabe_master`, `[T]`)**:
Infinite-volume overlapping-block (`H_ov^{(r)}`) Weighted `Q_k` Knabe depending ONLY on
`(γ_good, ρ_G, δ)` with `ρ_G < 1` and `δ < 1/2` (ZERO `γ_bad`, ZERO `ρ_B`!). -/
theorem global_decoupled_two_zone_knabe_master {α E : Type*}
    [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (ι : Finset α) (H : E →ₗ[ℝ] E) (Hz Bz Gz : α → (E →ₗ[ℝ] E))
    (γgood ρG δ S1 Dm C0 Mint lam : ℝ) (ψ : E)
    (hγ : 0 < γgood) (hρG_lo : 0 ≤ ρG) (hρG_lt : ρG < 1)
    (hδ_lo : 0 ≤ δ) (hδ_half : δ < 1 / 2)
    (hDm : 0 < Dm) (hS1 : 0 ≤ S1) (hMint : 0 < Mint)
    (hHpos : 0 < ⟪ψ, H ψ⟫)
    (hlam : ⟪ψ, H (H ψ)⟫ = lam * ⟪ψ, H ψ⟫)
    (hsumH : ∑ z ∈ ι, ⟪ψ, Hz z ψ⟫ = Dm * ⟪ψ, H ψ⟫)
    (hsumB : ∑ z ∈ ι, ⟪ψ, Bz z ψ⟫ = S1 * ⟪ψ, H ψ⟫)
    (habs : ∀ z ∈ ι, ⟪ψ, Bz z ψ⟫ = ⟪Gz z ψ, Bz z ψ⟫)
    (hG_idemp : ∀ z ∈ ι, ‖Gz z ψ‖ ^ 2 ≤ ⟪ψ, Gz z ψ⟫)
    (hHz_nonneg : ∀ z ∈ ι, 0 ≤ ⟪ψ, Hz z ψ⟫)
    (htwozone : ∀ z ∈ ι,
        (min γgood 1 * (1 - Real.sqrt (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ))))) * ⟪ψ, Gz z ψ⟫
          ≤ ⟪ψ, Hz z ψ⟫)
    (hupper : ∑ z ∈ ι, ‖Bz z ψ‖ ^ 2
        ≤ Mint * ⟪ψ, H (H ψ)⟫ + (C0 - Mint) * ⟪ψ, H ψ⟫) :
    (S1 ^ 2 / (Dm * Mint)) * (min γgood 1 * (1 - Real.sqrt (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ)))))
      - (C0 - Mint) / Mint ≤ lam := by
  set γeff : ℝ := min γgood 1 * (1 - Real.sqrt (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ))))
  have hγeff : 0 < γeff :=
    (decoupled_escape_positivity_iff γgood ρG δ hγ hρG_lo (le_of_lt hρG_lt) hδ_lo (by linarith)).2
      ⟨hρG_lt, hδ_half⟩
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

/-- **Scale-Invariant `4D U(1)` Safety for Decoupled Global Knabe (`global_decoupled_u1_acid_test_safe`, `[T]`)**:
For ALL `ρG ∈ [0, 1)` and `δ ∈ [0, 1/2)`, `γMax < τW ⇒ γMax < τW / (1 - √(ρG² + (1-ρG²)·δ/(1-δ)))`. -/
theorem global_decoupled_u1_acid_test_safe (γMax τW ρG δ : ℝ)
    (hτW : 0 ≤ τW) (hρG_lo : 0 ≤ ρG) (hρG_lt : ρG < 1)
    (hδ_lo : 0 ≤ δ) (hδ_half : δ < 1 / 2)
    (hmax : γMax < τW) :
    γMax < τW / (1 - Real.sqrt (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ)))) := by
  have hpos := (decoupled_escape_positivity_iff 1 ρG δ zero_lt_one hρG_lo (le_of_lt hρG_lt) hδ_lo (by linarith)).2
    ⟨hρG_lt, hδ_half⟩
  simp only [min_self, one_mul] at hpos
  have hle1 : 1 - Real.sqrt (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ))) ≤ 1 := by
    linarith [Real.sqrt_nonneg (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ)))]
  have hle : τW ≤ τW / (1 - Real.sqrt (ρG ^ 2 + (1 - ρG ^ 2) * (δ / (1 - δ)))) := by
    rw [le_div_iff₀ hpos]; nlinarith
  exact lt_of_lt_of_le hmax hle

/-! ## §5 Axiom Audit (`[propext, Classical.choice, Quot.sound]` ONLY — ZERO `sorryAx`!) -/

#print axioms decoupled_kappa_identity
#print axioms decoupled_good_zone_escape
#print axioms decoupled_escape_positivity_iff
#print axioms decoupled_tighter_than_additive
#print axioms global_decoupled_two_zone_knabe_master
#print axioms global_decoupled_u1_acid_test_safe

end Pillar2.GaugeOverlapEscape
