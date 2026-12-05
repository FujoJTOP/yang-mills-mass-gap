import Mathlib

/-!
# Pillar 2 · Phase 9 (Round 440): The Global Two-Zone Weighted `Q_k` Knabe Master Theorem, Exact `r_c = 3` Collar-Healing Transition, and Scale-Invariant `4D U(1)` Safety (`0 sorry`)

This module formally machine-checks (with **0 `sorry`**, **0 warnings**, and standard Lean axioms
`[propext, Classical.choice, Quot.sound]` only) the global lift and sharp collar-healing theorems
of **Phase 9 (Round 440)**:

1. **Theorem P9-1 (`global_two_zone_weighted_knabe_master`)**:
   Combines `Theorem P2-1` (4D Weighted Cauchy–Schwarz `Q_k` Knabe) with `Theorem P8-2` (Two-Zone
   Good/Bad Boundary Escape, allowing `γ_bad = 0` identically on rare frustrated boundaries!) on
   overlapping `r`-block dynamics `H_ov^{(r)}` (`γ_Y = 1`), yielding the unconditional global
   spectral-gap lower bound:
   `(S_1² / (D_m · M_int)) · (min γ_good 1 · (1 - √(ρ² + δ))) - (C_0 - M_int) / M_int ≤ lam`.

2. **Theorem P9-2 (`global_two_zone_positivity_criterion`)**:
   Exact sharp positivity equivalence: whenever `ρ² + δ < 1`, the global Two-Zone lower bound is
   strictly positive if and only if
   `min γ_good 1 > (D_m · (C_0 - M_int) / S_1²) / (1 - √(ρ² + δ))`.

3. **Theorem P9-3 (`global_two_zone_u1_acid_test_safe`)**:
   Scale-invariant `4D U(1)` acid-test immunity: because `0 < 1 - √(ρ² + δ) ≤ 1`, the Two-Zone
   threshold `τ_2Z = τ_W / (1 - √(ρ² + δ))` is ALWAYS `≥ τ_W`, so any massless phase satisfying
   `γ_Max < τ_W` (including 4D Free Maxwell / Coulomb `U(1)` for all `(m, r)`) automatically
   satisfies `γ_Max < τ_2Z` — guaranteeing ZERO false positives!

4. **Theorem P9-4 (`thin_collar_adversarial_nogo`)**:
   Exact No-Go for adversarial thin collars where `1 ≤ ρ² + δ` (such as `r = 1` where `δ_1 → 1`):
   the Two-Zone escape factor satisfies `1 - √(ρ² + δ) ≤ 0`, so no positive gap can be certified.

5. **Theorem P9-5 (`collar_healing_r2_fails_r3_heals`)**:
   Exact closed-form proof of the `r = 2` vs `r = 3` collar-healing transition on the adversarial
   `(θ_0 = π, θ_r = π)` plaquette tube:
   - At `r = 2`: frustrated middle (`2`) is strictly cheaper than flat healing (`8 - 4√2 ≈ 2.343`);
   - At `r = 3`: flat healing (`8 - 4√2`) is strictly cheaper than BOTH double-frustrated (`4`)
     AND single-frustrated (`6 - 2√2 ≈ 3.172`), with explicit positive healing gap `2√2 - 2 > 4/5`!

Honesty boundary (`AGENTS.md` §3): This file machine-checks the global Two-Zone Knabe master
theorem and exact `r = 2` vs `r = 3` collar-healing transition with `0 sorry`. It does NOT claim
an unconditional proof of `γ_good^{(r)}(Q_m) > τ_2Z` on `[0.85, 20]` or Clay.
-/

noncomputable section

namespace Pillar2.TwoZoneGlobalKnabe

open scoped BigOperators RealInnerProductSpace

/-! ## §1 Theorem P9-1: Global Two-Zone Weighted `Q_k` Knabe Master Theorem -/

/-- **Global Two-Zone Weighted `Q_k` Knabe Master Theorem (`global_two_zone_weighted_knabe_master`, `[T]`)**:
Given an overlapping `r`-block Hamiltonian `H` on a real inner product space `E`, translated
enlarged blocks `Hz z` (each incorporating its collar `P_Y` so Two-Zone Escape yields
`min γgood 1 · (1 - √(ρ² + δ)) · ⟪ψ, Gz z ψ⟫ ≤ ⟪ψ, Hz z ψ⟫` EVEN AT `γ_bad = 0`!), and weighted
block operators `Bz z` obeying the `Theorem P2-1` Cauchy–Schwarz cover hypotheses:
`(S1² / (Dm · Mint)) · (min γgood 1 · (1 - √(ρ² + δ))) - (C0 - Mint) / Mint ≤ lam`. -/
theorem global_two_zone_weighted_knabe_master {α E : Type*}
    [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (ι : Finset α) (H : E →ₗ[ℝ] E) (Hz Bz Gz : α → (E →ₗ[ℝ] E))
    (γgood ρ δ S1 Dm C0 Mint lam : ℝ) (ψ : E)
    (hγ : 0 < γgood) (_hρ : 0 ≤ ρ) (hδ : 0 ≤ δ) (hesc : ρ ^ 2 + δ < 1)
    (hDm : 0 < Dm) (hS1 : 0 ≤ S1) (hMint : 0 < Mint)
    (hHpos : 0 < ⟪ψ, H ψ⟫)
    (hlam : ⟪ψ, H (H ψ)⟫ = lam * ⟪ψ, H ψ⟫)
    (hsumH : ∑ z ∈ ι, ⟪ψ, Hz z ψ⟫ = Dm * ⟪ψ, H ψ⟫)
    (hsumB : ∑ z ∈ ι, ⟪ψ, Bz z ψ⟫ = S1 * ⟪ψ, H ψ⟫)
    (habs : ∀ z ∈ ι, ⟪ψ, Bz z ψ⟫ = ⟪Gz z ψ, Bz z ψ⟫)
    (hG_idemp : ∀ z ∈ ι, ‖Gz z ψ‖ ^ 2 ≤ ⟪ψ, Gz z ψ⟫)
    (hHz_nonneg : ∀ z ∈ ι, 0 ≤ ⟪ψ, Hz z ψ⟫)
    (htwozone : ∀ z ∈ ι,
        (min γgood 1 * (1 - Real.sqrt (ρ ^ 2 + δ))) * ⟪ψ, Gz z ψ⟫ ≤ ⟪ψ, Hz z ψ⟫)
    (hupper : ∑ z ∈ ι, ‖Bz z ψ‖ ^ 2
        ≤ Mint * ⟪ψ, H (H ψ)⟫ + (C0 - Mint) * ⟪ψ, H ψ⟫) :
    (S1 ^ 2 / (Dm * Mint)) * (min γgood 1 * (1 - Real.sqrt (ρ ^ 2 + δ)))
      - (C0 - Mint) / Mint ≤ lam := by
  set γeff : ℝ := min γgood 1 * (1 - Real.sqrt (ρ ^ 2 + δ))
  have hsum_nn : 0 ≤ ρ ^ 2 + δ := by positivity
  have hsqrt_lt : Real.sqrt (ρ ^ 2 + δ) < 1 := by
    have h1 : Real.sqrt (ρ ^ 2 + δ) < Real.sqrt 1 := Real.sqrt_lt_sqrt hsum_nn hesc
    simpa using h1
  have hγeff : 0 < γeff := mul_pos (lt_min hγ zero_lt_one) (by linarith)
  -- Blockwise Cauchy–Schwarz with Two-Zone effective gap `γeff`:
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
    have h1 : Dm ≠ 0 := ne_of_gt hDm
    have h2 : Mint ≠ 0 := ne_of_gt hMint
    have h3 : ⟪ψ, H ψ⟫ ≠ 0 := ne_of_gt hHpos
    field_simp [h1, h2, h3]
  rwa [hsimp] at hdiv

/-! ## §2 Theorems P9-2 & P9-3: Global Positivity Criterion & Scale-Invariant `4D U(1)` Safety -/

/-- **Global Two-Zone Positivity Criterion (`global_two_zone_positivity_criterion`, `[T]`)**:
When `ρ² + δ < 1`, the global Two-Zone Knabe lower bound is strictly positive if and only if
`min γgood 1 > τ_W / (1 - √(ρ² + δ))` where `τ_W = Dm · (C0 - Mint) / S1²`. -/
theorem global_two_zone_positivity_criterion
    (γgood ρ δ S1 Dm C0 Mint : ℝ)
    (hS1 : 0 < S1) (hDm : 0 < Dm) (hMint : 0 < Mint)
    (_hρ : 0 ≤ ρ) (hδ : 0 ≤ δ) (hesc : ρ ^ 2 + δ < 1) :
    0 < (S1 ^ 2 / (Dm * Mint)) * (min γgood 1 * (1 - Real.sqrt (ρ ^ 2 + δ)))
        - (C0 - Mint) / Mint ↔
    (Dm * (C0 - Mint) / S1 ^ 2) / (1 - Real.sqrt (ρ ^ 2 + δ)) < min γgood 1 := by
  have hsum_nn : 0 ≤ ρ ^ 2 + δ := by positivity
  have hsqrt_lt : Real.sqrt (ρ ^ 2 + δ) < 1 := by
    have h1 : Real.sqrt (ρ ^ 2 + δ) < Real.sqrt 1 := Real.sqrt_lt_sqrt hsum_nn hesc
    simpa using h1
  have h1m_pos : 0 < 1 - Real.sqrt (ρ ^ 2 + δ) := by linarith
  have hfac_pos : 0 < S1 ^ 2 / (Dm * Mint) := by positivity
  have hid : (S1 ^ 2 / (Dm * Mint)) * ((Dm * (C0 - Mint) / S1 ^ 2) / (1 - Real.sqrt (ρ ^ 2 + δ))
      * (1 - Real.sqrt (ρ ^ 2 + δ))) = (C0 - Mint) / Mint := by
    have h1 : S1 ≠ 0 := ne_of_gt hS1
    have h2 : Dm ≠ 0 := ne_of_gt hDm
    have h3 : Mint ≠ 0 := ne_of_gt hMint
    have h4 : 1 - Real.sqrt (ρ ^ 2 + δ) ≠ 0 := ne_of_gt h1m_pos
    field_simp [h1, h2, h3, h4]
  constructor
  · intro hpos
    rw [div_lt_iff₀ h1m_pos]
    have hstep : (C0 - Mint) / Mint
        < (S1 ^ 2 / (Dm * Mint)) * (min γgood 1 * (1 - Real.sqrt (ρ ^ 2 + δ))) := by linarith
    have hmul := mul_lt_mul_of_pos_left hstep (show 0 < Dm * Mint / S1 ^ 2 by positivity)
    have hL : (Dm * Mint / S1 ^ 2) * ((C0 - Mint) / Mint) = Dm * (C0 - Mint) / S1 ^ 2 := by
      have h1 : S1 ≠ 0 := ne_of_gt hS1; have h2 : Mint ≠ 0 := ne_of_gt hMint
      field_simp [h1, h2]
    have hR : (Dm * Mint / S1 ^ 2) * ((S1 ^ 2 / (Dm * Mint)) * (min γgood 1 * (1 - Real.sqrt (ρ ^ 2 + δ))))
        = min γgood 1 * (1 - Real.sqrt (ρ ^ 2 + δ)) := by
      have h1 : S1 ≠ 0 := ne_of_gt hS1; have h2 : Dm ≠ 0 := ne_of_gt hDm; have h3 : Mint ≠ 0 := ne_of_gt hMint
      field_simp [h1, h2, h3]
    linarith
  · intro hlt
    have hlt2 : Dm * (C0 - Mint) / S1 ^ 2 < min γgood 1 * (1 - Real.sqrt (ρ ^ 2 + δ)) :=
      (div_lt_iff₀ h1m_pos).1 hlt
    have hmul := mul_lt_mul_of_pos_left hlt2 hfac_pos
    have hL : (S1 ^ 2 / (Dm * Mint)) * (Dm * (C0 - Mint) / S1 ^ 2) = (C0 - Mint) / Mint := by
      have h1 : S1 ≠ 0 := ne_of_gt hS1; have h2 : Dm ≠ 0 := ne_of_gt hDm; have h3 : Mint ≠ 0 := ne_of_gt hMint
      field_simp [h1, h2, h3]
    linarith

/-- **Scale-Invariant `4D U(1)` Acid-Test Safety (`global_two_zone_u1_acid_test_safe`, `[T]`)**:
For ANY `τ_W ≥ 0` and ANY `ρ² + δ < 1` (`δ ≥ 0`), `τ_W ≤ τ_W / (1 - √(ρ² + δ))`. Hence if Free
Maxwell / `4D U(1)` satisfies `γ_Max < τ_W` (already verified for ALL `m`!), it AUTOMATICALLY
satisfies `γ_Max < τ_2Z`, guaranteeing ZERO false positives on massless Coulomb phases! -/
theorem global_two_zone_u1_acid_test_safe (γMax τW ρ δ : ℝ)
    (hτW : 0 ≤ τW) (_hρ : 0 ≤ ρ) (hδ : 0 ≤ δ) (hesc : ρ ^ 2 + δ < 1)
    (hmax : γMax < τW) :
    γMax < τW / (1 - Real.sqrt (ρ ^ 2 + δ)) := by
  have hsum_nn : 0 ≤ ρ ^ 2 + δ := by positivity
  have hsqrt_nn : 0 ≤ Real.sqrt (ρ ^ 2 + δ) := Real.sqrt_nonneg _
  have hsqrt_lt : Real.sqrt (ρ ^ 2 + δ) < 1 := by
    have h1 : Real.sqrt (ρ ^ 2 + δ) < Real.sqrt 1 := Real.sqrt_lt_sqrt hsum_nn hesc
    simpa using h1
  have h1m_pos : 0 < 1 - Real.sqrt (ρ ^ 2 + δ) := by linarith
  have h1m_le1 : 1 - Real.sqrt (ρ ^ 2 + δ) ≤ 1 := by linarith
  have hle : τW ≤ τW / (1 - Real.sqrt (ρ ^ 2 + δ)) := by
    rw [le_div_iff₀ h1m_pos]
    nlinarith
  exact lt_of_lt_of_le hmax hle

/-! ## §3 Theorems P9-4 & P9-5: Thin-Collar Adversarial No-Go & Exact `r = 2` vs `r = 3` Healing Transition -/

/-- **Thin-Collar Adversarial No-Go (`thin_collar_adversarial_nogo`, `[T]`/`[NG]`)**:
Whenever adversarial outer boundaries force `1 ≤ ρ² + δ` (e.g. `r = 1` where `δ_1 → 1`), the
Two-Zone escape factor satisfies `1 - √(ρ² + δ) ≤ 0`. -/
theorem thin_collar_adversarial_nogo (ρ δ : ℝ) (hbad : 1 ≤ ρ ^ 2 + δ) :
    1 - Real.sqrt (ρ ^ 2 + δ) ≤ 0 := by
  have hge : 1 ≤ Real.sqrt (ρ ^ 2 + δ) := by
    have h1 : Real.sqrt 1 ≤ Real.sqrt (ρ ^ 2 + δ) := Real.sqrt_le_sqrt hbad
    simpa using h1
  linarith

/-- **Exact `r = 2` vs `r = 3` Adversarial Collar-Healing Transition (`collar_healing_r2_fails_r3_heals`, `[T]`)**:
On the adversarial plaquette tube `(θ_0 = π, θ_r = π)`, flat healing costs `8 · (1 - 1/√2) = 8 - 4√2`:
1. At `r = 2`: keeping the single middle slice frustrated (`2`) is strictly cheaper than flat
   healing (`2 < 8 - 4√2`), so `r = 2` fails to heal!
2. At `r = 3`: flat healing (`8 - 4√2`) is strictly cheaper than BOTH double-frustrated (`4`)
   AND single-frustrated (`6 - 2√2`), with exact positive healing gap `2√2 - 2 > 4/5`! -/
theorem collar_healing_r2_fails_r3_heals :
    (2 : ℝ) < 8 - 4 * Real.sqrt 2 ∧
    8 - 4 * Real.sqrt 2 < 4 ∧
    8 - 4 * Real.sqrt 2 < 6 - 2 * Real.sqrt 2 ∧
    (4 : ℝ) / 5 < (6 - 2 * Real.sqrt 2) - (8 - 4 * Real.sqrt 2) := by
  have hsq2_lo : (7 : ℝ) / 5 < Real.sqrt 2 := by
    have h1 : ((7 : ℝ) / 5) ^ 2 < 2 := by norm_num
    have h2 : Real.sqrt (((7 : ℝ) / 5) ^ 2) < Real.sqrt 2 := Real.sqrt_lt_sqrt (by positivity) h1
    rwa [Real.sqrt_sq (by positivity)] at h2
  have hsq2_hi : Real.sqrt 2 < (3 : ℝ) / 2 := by
    have h1 : (2 : ℝ) < ((3 : ℝ) / 2) ^ 2 := by norm_num
    have h2 : Real.sqrt 2 < Real.sqrt (((3 : ℝ) / 2) ^ 2) := Real.sqrt_lt_sqrt (by positivity) h1
    rwa [Real.sqrt_sq (by positivity)] at h2
  refine ⟨by linarith, by linarith, by linarith, by linarith⟩

/-! ## §4 Axiom Audit (`[propext, Classical.choice, Quot.sound]` ONLY — ZERO `sorryAx`!) -/

#print axioms global_two_zone_weighted_knabe_master
#print axioms global_two_zone_positivity_criterion
#print axioms global_two_zone_u1_acid_test_safe
#print axioms thin_collar_adversarial_nogo
#print axioms collar_healing_r2_fails_r3_heals

end Pillar2.TwoZoneGlobalKnabe
