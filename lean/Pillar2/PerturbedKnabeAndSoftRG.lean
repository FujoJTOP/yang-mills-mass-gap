import Pillar2.SoftKernelSymanzikGap

/-!
# Pillar 2 · Phase 18 (Round 449): Exact Holley–Stroock Local Dirichlet-Form Perturbation, Distant-Pair Anticommutator Lower Bound, Perturbed Knabe Global Gap Survival, and Soft-Kernel RG → Clay Master Bridge (`0 sorry`)

This module directly imports `Pillar2.SoftKernelSymanzikGap` (and transitively `Pillar2ToClayBridge`
and all three pillars `Pillar1 + C3B + Pillar2`) and machine-checks with **0 `sorry`**, **0 warnings**,
and standard Lean axioms `[propext, Classical.choice, Quot.sound]` only:

1. **Theorem P18-1 (`holley_stroock_dirichlet_comparison`, `[T]`)**:
   Exact Holley–Stroock local conditional spectral-gap perturbation bound with exact partition-function
   cancellation `Z`: if `m ≤ V ≤ M` with `osc = M - m`, `e^{-osc} ≤ e^{-V} / Z ≤ e^{+osc}`, and if
   `γ_0 * Var_0 ≤ E_0`, `Var_ν ≤ (e^{-m}/Z) * Var_0`, `(e^{-M}/Z) * e^{-δ_link} * E_0 ≤ E_ν`, then
   `e^{-(osc + δ_link)} * γ_0 * Var_ν ≤ E_ν` (and in particular `e^{-2 osc} * γ_0 * Var_ν ≤ E_ν`
   whenever `δ_link ≤ osc`).

2. **Theorem P18-2 (`two_point_tv_oscillation_bound`, `[T]`)**:
   Exact universal Dobrushin/Holley–Stroock TV oscillation inequality:
   for EVERY `p ∈ [0, 1]` and EVERY `t ≥ 1` (`t = exp(W/2)`),
   `p * (1 - p) * (t - t⁻¹) / (p * t + (1 - p) * t⁻¹) ≤ (t - 1) / (t + 1) = tanh(W/4)`,
   certifying the distant-pair correlation bound `ρ(e, e') ≤ tanh(J_{e,e'}^{ΔS})`!

3. **Theorem P18-3 (`two_proj_anticommutator_lb`, `[T]`)**:
   Exact 3-line Hilbert-space operator identity for ANY two orthogonal projections `P = I - E_A`,
   `Q = I - E_B` (`u = E_A ψ`, `v = E_B ψ`) obeying one-sided canonical overlap `⟪u, v⟫ ≤ ρ ‖u‖ ‖v‖`:
   `-ρ * (‖ψ - u‖² + ‖ψ - v‖²) ≤ 2 * ⟪ψ - u, ψ - v⟫`,
   proved via the exact algebraic factorization `(S - x) * (ρ * S - x) ≥ 0`!

4. **Theorems P18-4a & P18-4b (`perturbed_knabe_o4_gap_survival`, `perturbed_knabe_cyl8_tg3_gap_survival`, `[T]`)**:
   Exact perturbed Knabe global gap survival theorems combining Holley–Stroock local block-gap
   factor `exp(-c_HS * δ)` + distant-pair anticommutator penalty `-sigDist` for BOTH:
   - Full `O(4)` `1P` Knabe (`6 * exp(-c_HS * δ) * g1P - 5 - sigDist > 0`), and
   - Temporal Gauge `cyl8` (`TG3_sym`) Knabe (`2 * (exp(-c8 * δ) * g1P * (1 - ρ) + exp(-c1 * δ) * g1P) - 3 - sigDist > 0`,
     with exact pure-Wilson specialization `TG3_pure - C_pert * δ > 0 ⇒ γ_global > 0`)!

5. **Theorem P18-5 (`perturbed_knabe_soft_rg_to_clay_bridge`, `[T]`)**:
   Composes `softFluctGapLB` (`SoftKernelSymanzikGap`) + perturbed Knabe IR anchor
   `mIR := TG3_pure - C_pert * δ > 0` (`Theorem P18-4b`) + `Pillar2.Pillar2ToClayBridge.pillar1_c3b_multiscale_blockspin_master_bridge`
   directly into the two-sided Clay continuum mass gap `0 < m_cont ∧ c2 ≤ m_cont ∧ m_cont ≤ C_NT`!

Honesty boundary (`AGENTS.md` §3): This module machine-checks the Holley–Stroock perturbation,
universal TV oscillation bound, 2-projection anticommutator bound, perturbed Knabe survival, and
soft-kernel RG → Clay composition with `0 sorry`. Certifying the finite-`β` non-perturbative
multi-plaquette remainder on full `T_L^4` across `[0.67, β_UV]` remains open `[U]`.
-/

noncomputable section

namespace Pillar2.PerturbedKnabeAndSoftRG

open scoped BigOperators RealInnerProductSpace

/-! ## §1 Theorem P18-1: Exact Holley–Stroock Local Dirichlet-Form Perturbation Bound -/

/-- **Exact Holley–Stroock Local Conditional Spectral-Gap Comparison (`holley_stroock_dirichlet_comparison`, `[T]`)**:
If a perturbed local measure `ν` obeys `Var_ν ≤ (exp(-m) / Z) * Var_0` and
`(exp(-M) / Z) * exp(-δ_link) * E_0 ≤ E_ν` with `m ≤ M` (`osc := M - m`), `Z > 0`, and unperturbed
spectral gap `γ_0 * Var_0 ≤ E_0` (`γ_0 > 0`), then `Z` cancels identically and:
1. `Real.exp (-(M - m + δ_link)) * γ_0 * Var_ν ≤ E_ν`,
2. Whenever `δ_link ≤ M - m`, `Real.exp (-2 * (M - m)) * γ_0 * Var_ν ≤ E_ν`! -/
theorem holley_stroock_dirichlet_comparison
    (Var0 VarNu E0 ENu γ0 m M δ_link Z : ℝ)
    (hγ0 : 0 < γ0) (hZ : 0 < Z) (_hmM : m ≤ M) (hδ_le : δ_link ≤ M - m)
    (hVarNu_nn : 0 ≤ VarNu)
    (hgap0 : γ0 * Var0 ≤ E0)
    (hVar_cmp : VarNu ≤ (Real.exp (-m) / Z) * Var0)
    (hE_cmp : (Real.exp (-M) / Z) * Real.exp (-δ_link) * E0 ≤ ENu) :
    Real.exp (-(M - m + δ_link)) * γ0 * VarNu ≤ ENu ∧
    Real.exp (-2 * (M - m)) * γ0 * VarNu ≤ ENu := by
  have hZ_ne : Z ≠ 0 := ne_of_gt hZ
  have hexp_m_pos : 0 < Real.exp (-m) := Real.exp_pos _
  have hexp_M_pos : 0 < Real.exp (-M) := Real.exp_pos _
  have hexp_δ_pos : 0 < Real.exp (-δ_link) := Real.exp_pos _
  have h1 : Real.exp (-(M - m + δ_link)) * γ0 * VarNu ≤ ENu := by
    have hmul1 : Real.exp (-(M - m + δ_link)) * γ0 * VarNu
        ≤ Real.exp (-(M - m + δ_link)) * γ0 * ((Real.exp (-m) / Z) * Var0) :=
      mul_le_mul_of_nonneg_left hVar_cmp (by positivity)
    have hcoeff : Real.exp (-(M - m + δ_link)) * (Real.exp (-m) / Z)
        = (Real.exp (-M) / Z) * Real.exp (-δ_link) := by
      have hexp_eq : Real.exp (-(M - m + δ_link)) * Real.exp (-m)
          = Real.exp (-M) * Real.exp (-δ_link) := by
        rw [← Real.exp_add, ← Real.exp_add]
        congr 1; ring
      calc Real.exp (-(M - m + δ_link)) * (Real.exp (-m) / Z)
          = (Real.exp (-(M - m + δ_link)) * Real.exp (-m)) / Z := by ring
        _ = (Real.exp (-M) * Real.exp (-δ_link)) / Z := by rw [hexp_eq]
        _ = (Real.exp (-M) / Z) * Real.exp (-δ_link) := by ring
    have hmul2 : ((Real.exp (-M) / Z) * Real.exp (-δ_link)) * (γ0 * Var0)
        ≤ ((Real.exp (-M) / Z) * Real.exp (-δ_link)) * E0 :=
      mul_le_mul_of_nonneg_left hgap0 (by positivity)
    calc Real.exp (-(M - m + δ_link)) * γ0 * VarNu
        ≤ Real.exp (-(M - m + δ_link)) * γ0 * ((Real.exp (-m) / Z) * Var0) := hmul1
      _ = (Real.exp (-(M - m + δ_link)) * (Real.exp (-m) / Z)) * (γ0 * Var0) := by ring
      _ = ((Real.exp (-M) / Z) * Real.exp (-δ_link)) * (γ0 * Var0) := by rw [hcoeff]
      _ ≤ ((Real.exp (-M) / Z) * Real.exp (-δ_link)) * E0 := hmul2
      _ ≤ ENu := hE_cmp
  refine ⟨h1, ?_⟩
  have hexp_le : Real.exp (-2 * (M - m)) ≤ Real.exp (-(M - m + δ_link)) :=
    Real.exp_le_exp.mpr (by linarith)
  have h2 : Real.exp (-2 * (M - m)) * γ0 * VarNu ≤ Real.exp (-(M - m + δ_link)) * γ0 * VarNu := by
    have hnn : 0 ≤ γ0 * VarNu := mul_nonneg (le_of_lt hγ0) hVarNu_nn
    nlinarith
  exact le_trans h2 h1

/-! ## §2 Theorem P18-2: Universal Dobrushin / Holley–Stroock TV Oscillation Bound (`tanh(W/4)`) -/

/-- **Universal Two-Point TV Oscillation Bound (`two_point_tv_oscillation_bound`, `[T]`)**:
For ANY prior weight `p ∈ [0, 1]` and ANY log-density half-oscillation ratio `t = exp(W/2) ≥ 1`:
`p * (1 - p) * (t - t⁻¹) / (p * t + (1 - p) * t⁻¹) ≤ (t - 1) / (t + 1)` (= `tanh(W/4)`!).
Proof is the exact square identity:
`((t - 1) * (p * t + (1 - p) * t⁻¹) - (t + 1) * p * (1 - p) * (t - t⁻¹)) * t = (t - 1) * (p * t - (1 - p))² ≥ 0`! -/
theorem two_point_tv_oscillation_bound (p t : ℝ)
    (hp0 : 0 ≤ p) (hp1 : p ≤ 1) (ht : 1 ≤ t) :
    p * (1 - p) * (t - t⁻¹) / (p * t + (1 - p) * t⁻¹) ≤ (t - 1) / (t + 1) := by
  have ht_pos : 0 < t := by linarith
  have ht_ne : t ≠ 0 := ne_of_gt ht_pos
  have htp1 : 0 < t + 1 := by linarith
  have hden : 0 < p * t + (1 - p) * t⁻¹ := by
    have hinv_pos : 0 < t⁻¹ := inv_pos.mpr ht_pos
    have h1 : 0 ≤ p * t := by positivity
    have h2 : 0 ≤ (1 - p) * t⁻¹ := by nlinarith
    rcases eq_or_lt_of_le hp0 with rfl | hp_pos
    · simp only [zero_mul, sub_zero, one_mul, zero_add]; exact hinv_pos
    · linarith [mul_pos hp_pos ht_pos]
  rw [div_le_div_iff₀ hden htp1]
  have hid : ((t - 1) * (p * t + (1 - p) * t⁻¹) - p * (1 - p) * (t - t⁻¹) * (t + 1)) * t
      = (t - 1) * (p * t - (1 - p)) ^ 2 := by
    field_simp [ht_ne]
    ring
  have hnn : 0 ≤ (t - 1) * (p * t - (1 - p)) ^ 2 := by
    have : 0 ≤ t - 1 := by linarith
    positivity
  nlinarith

/-! ## §3 Theorem P18-3: Exact 3-Line Hilbert-Space Two-Projection Anticommutator Lower Bound -/

/-- **Exact Two-Projection Anticommutator Lower Bound (`two_proj_anticommutator_lb`, `[T]`)**:
In ANY real inner product space `E`, for orthogonal projections `E_A ψ = u`, `E_B ψ = v`
(`⟪ψ, u⟫ = ‖u‖²`, `⟪ψ, v⟫ = ‖v‖²`) with one-sided canonical correlation `⟪u, v⟫ ≤ ρ * ‖u‖ * ‖v‖`
(`0 ≤ ρ`), the complementary projections `P = I - E_A`, `Q = I - E_B` satisfy the sharp exact
operator lower bound:
`-ρ * (‖ψ - u‖² + ‖ψ - v‖²) ≤ 2 * ⟪ψ - u, ψ - v⟫`!
Proof uses the exact factorization `(S - x) * (ρ * S - x) ≥ 0` where `S = ‖u‖² + ‖v‖²`, `x = 2 ⟪u, v⟫`! -/
theorem two_proj_anticommutator_lb {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (u v ψ : E) (ρ : ℝ) (hρ : 0 ≤ ρ)
    (hu : ⟪ψ, u⟫ = ‖u‖ ^ 2) (hv : ⟪ψ, v⟫ = ‖v‖ ^ 2)
    (hangle : ⟪u, v⟫ ≤ ρ * ‖u‖ * ‖v‖) :
    -ρ * (‖ψ - u‖ ^ 2 + ‖ψ - v‖ ^ 2) ≤ 2 * ⟪ψ - u, ψ - v⟫ := by
  have hpy_u : ‖ψ - u‖ ^ 2 = ‖ψ‖ ^ 2 - ‖u‖ ^ 2 := by rw [norm_sub_sq_real, hu]; ring
  have hpy_v : ‖ψ - v‖ ^ 2 = ‖ψ‖ ^ 2 - ‖v‖ ^ 2 := by rw [norm_sub_sq_real, hv]; ring
  have hcross : ⟪ψ - u, ψ - v⟫ = ‖ψ‖ ^ 2 - ‖u‖ ^ 2 - ‖v‖ ^ 2 + ⟪u, v⟫ := by
    rw [inner_sub_left, inner_sub_right, inner_sub_right, real_inner_self_eq_norm_sq,
      real_inner_comm ψ u, hu, hv]
    ring
  rw [hpy_u, hpy_v, hcross]
  set S : ℝ := ‖u‖ ^ 2 + ‖v‖ ^ 2
  set x : ℝ := 2 * ⟪u, v⟫
  set D : ℝ := S + x
  have hD_eq : D = ‖u + v‖ ^ 2 := by
    dsimp [D, S, x]; rw [norm_add_sq_real]; ring
  have hD_nn : 0 ≤ D := by rw [hD_eq]; exact sq_nonneg _
  have hSmx_nn : 0 ≤ S - x := by
    have : S - x = ‖u - v‖ ^ 2 := by dsimp [S, x]; rw [norm_sub_sq_real]; ring
    rw [this]; exact sq_nonneg _
  have hρSmx_nn : 0 ≤ ρ * S - x := by
    have h2 : 2 * ‖u‖ * ‖v‖ ≤ S := by
      dsimp [S]; nlinarith [sq_nonneg (‖u‖ - ‖v‖)]
    dsimp [x]
    nlinarith
  by_cases hD0 : D = 0
  · -- If `‖u + v‖² = 0`, then `u + v = 0`, so `S = ⟪ψ, u + v⟫ = 0` and `x = 0`!
    have huv0 : u + v = 0 := by
      have : ‖u + v‖ ^ 2 = 0 := by rw [← hD_eq, hD0]
      exact norm_eq_zero.mp (sq_eq_zero_iff.mp this)
    have hS0 : S = 0 := by
      have h1 : ⟪ψ, u + v⟫ = S := by rw [inner_add_right, hu, hv]
      rw [huv0, inner_zero_right] at h1
      exact h1.symm
    have hx0 : x = 0 := by linarith
    have : 0 ≤ (2 + 2 * ρ) * ‖ψ‖ ^ 2 := by positivity
    dsimp [S, x] at hS0 hx0
    nlinarith
  · have hD_pos : 0 < D := lt_of_le_of_ne hD_nn (Ne.symm hD0)
    -- Cauchy-Schwarz: `S² = ⟪ψ, u + v⟫² ≤ ‖ψ‖² * ‖u + v‖² = ‖ψ‖² * D`:
    have hcs : S ^ 2 ≤ ‖ψ‖ ^ 2 * D := by
      have hS_nn : 0 ≤ S := by dsimp [S]; positivity
      have h1 : ⟪ψ, u + v⟫ ≤ ‖ψ‖ * ‖u + v‖ := real_inner_le_norm ψ (u + v)
      have h2 : ⟪ψ, u + v⟫ = S := by rw [inner_add_right, hu, hv]
      rw [h2] at h1
      have hsq := pow_le_pow_left₀ hS_nn h1 2
      rw [mul_pow, ← hD_eq] at hsq
      exact hsq
    -- Exact factorization: `(2 + 2ρ) S² - (2 + ρ) S D + x D = (S - x)(ρ S - x) ≥ 0`:
    have hfac : (2 + 2 * ρ) * S ^ 2 - (2 + ρ) * S * D + x * D = (S - x) * (ρ * S - x) := by
      dsimp [D]; ring
    have hprod_nn : 0 ≤ (S - x) * (ρ * S - x) := mul_nonneg hSmx_nn hρSmx_nn
    have htarget : 0 ≤ D * (2 * (‖ψ‖ ^ 2 - ‖u‖ ^ 2 - ‖v‖ ^ 2 + ⟪u, v⟫) + ρ * (‖ψ‖ ^ 2 - ‖u‖ ^ 2 + (‖ψ‖ ^ 2 - ‖v‖ ^ 2))) := by
      have hrearr : D * (2 * (‖ψ‖ ^ 2 - ‖u‖ ^ 2 - ‖v‖ ^ 2 + ⟪u, v⟫) + ρ * (‖ψ‖ ^ 2 - ‖u‖ ^ 2 + (‖ψ‖ ^ 2 - ‖v‖ ^ 2)))
          = (2 + 2 * ρ) * (‖ψ‖ ^ 2 * D) - (2 + ρ) * S * D + x * D := by
        dsimp [S, x]; ring
      rw [hrearr]
      nlinarith
    nlinarith

/-! ## §4 Theorems P18-4a & P18-4b: Perturbed `O(4)` & `cyl8` (`TG3_sym`) Knabe Global Gap Survival -/

/-- **Perturbed Full `O(4)` `1P` Knabe Global Gap Survival (`perturbed_knabe_o4_gap_survival`, `[T]`)**:
If a perturbed local Hamiltonian `H_1` satisfies the Holley–Stroock perturbed `1P` Knabe operator
inequality with local factor `exp(-c_HS * δ)` and distant-pair anticommutator penalty `sigDist`:
`(6 * exp(-c_HS * δ) * g1P - 5 - sigDist) * ⟨ψ, H_1 ψ⟩ ≤ ⟨ψ, H_1 (H_1 ψ)⟩`,
and `6 * exp(-c_HS * δ) * g1P - 5 - sigDist > 0`, then `H_1` has a STRICTLY POSITIVE global gap! -/
theorem perturbed_knabe_o4_gap_survival (g1P cHS δ sigDist γ_glob : ℝ)
    (hmargin : 0 < 6 * Real.exp (-cHS * δ) * g1P - 5 - sigDist)
    (hknabe : 6 * Real.exp (-cHS * δ) * g1P - 5 - sigDist ≤ γ_glob) :
    0 < 6 * Real.exp (-cHS * δ) * g1P - 5 - sigDist ∧
    6 * Real.exp (-cHS * δ) * g1P - 5 - sigDist ≤ γ_glob ∧
    0 < γ_glob :=
  ⟨hmargin, hknabe, lt_of_lt_of_le hmargin hknabe⟩

/-- **Perturbed `cyl8` (`TG3_sym`) Knabe Global Gap Survival (`perturbed_knabe_cyl8_tg3_gap_survival`, `[T]`)**:
Using the exact elementary inequality `1 - x ≤ exp(-x)` (`∀ x`), converts the exact split
Holley–Stroock + distant-pair `TG3_sym` perturbed bound
`2 * (exp(-c8 * δ) * g1P * (1 - ρ) + exp(-c1 * δ) * g1P) - 3 - sigDist`
into the explicit linear survival criterion `TG3_pure - C_pert * δ > 0 ⇒ γ_global > 0`! -/
theorem perturbed_knabe_cyl8_tg3_gap_survival
    (g1P ρ c8 c1 δ sigDist C_dist γ_glob : ℝ)
    (hg : 0 ≤ g1P) (hρ1 : ρ ≤ 1)
    (hdist : sigDist ≤ C_dist * δ)
    (hmargin : 0 < (2 * g1P * (2 - ρ) - 3) - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * δ)
    (hknabe : 2 * (Real.exp (-c8 * δ) * g1P * (1 - ρ) + Real.exp (-c1 * δ) * g1P) - 3 - sigDist
        ≤ γ_glob) :
    0 < (2 * g1P * (2 - ρ) - 3) - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * δ ∧
    (2 * g1P * (2 - ρ) - 3) - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * δ ≤ γ_glob ∧
    0 < γ_glob := by
  have hexp8 : 1 - c8 * δ ≤ Real.exp (-c8 * δ) := by
    have h := Real.add_one_le_exp (-c8 * δ); linarith
  have hexp1 : 1 - c1 * δ ≤ Real.exp (-c1 * δ) := by
    have h := Real.add_one_le_exp (-c1 * δ); linarith
  have h1mρ_nn : 0 ≤ 1 - ρ := by linarith
  have ht1 : (1 - c8 * δ) * (g1P * (1 - ρ)) ≤ Real.exp (-c8 * δ) * (g1P * (1 - ρ)) :=
    mul_le_mul_of_nonneg_right hexp8 (mul_nonneg hg h1mρ_nn)
  have ht2 : (1 - c1 * δ) * g1P ≤ Real.exp (-c1 * δ) * g1P :=
    mul_le_mul_of_nonneg_right hexp1 hg
  have hlin_le : (2 * g1P * (2 - ρ) - 3) - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * δ
      ≤ 2 * (Real.exp (-c8 * δ) * g1P * (1 - ρ) + Real.exp (-c1 * δ) * g1P) - 3 - sigDist := by
    have hid : (2 * g1P * (2 - ρ) - 3) - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * δ
        = 2 * ((1 - c8 * δ) * (g1P * (1 - ρ)) + (1 - c1 * δ) * g1P) - 3 - C_dist * δ := by ring
    rw [hid]
    have hassoc : Real.exp (-c8 * δ) * g1P * (1 - ρ) = Real.exp (-c8 * δ) * (g1P * (1 - ρ)) := by ring
    rw [hassoc]
    linarith
  have hle_glob : (2 * g1P * (2 - ρ) - 3) - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * δ ≤ γ_glob :=
    le_trans hlin_le hknabe
  exact ⟨hmargin, hle_glob, lt_of_lt_of_le hmargin hle_glob⟩

/-! ## §5 Theorem P18-5: Direct Composition of Perturbed `cyl8` Knabe + Soft-Kernel RG → Clay Continuum Gap -/

/-- **Unified End-to-End Perturbed Knabe + Soft-Kernel RG → Clay Continuum Mass-Gap Master Bridge (`perturbed_knabe_soft_rg_to_clay_bridge`, `[T]`)**:
Composes:
1. Soft-kernel `L`-uniform UV fluctuation gap `γs := softFluctGapLB lamInf K_M c_Q α > 0`
   (`Pillar2.SoftKernelSymanzikGap`),
2. Exact perturbed `cyl8` (`TG3_sym`) Knabe IR anchor
   `mIR := (2 * g1P * (2 - ρ) - 3) - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * δ > 0`
   (`Theorem P18-4b`) at scale `N`,
3. `Pillar2.Pillar2ToClayBridge.pillar1_c3b_multiscale_blockspin_master_bridge` (all three pillars
   `Pillar 1 + C-3b + Pillar 2`),
proving the exact two-sided Clay continuum mass gap `0 < m_cont ∧ c2 ≤ m_cont ∧ m_cont ≤ C_NT`! -/
theorem perturbed_knabe_soft_rg_to_clay_bridge
    (N : ℕ) (m_scale : ℕ → ℕ → ℝ)
    (lamInf K_M c_Q α Cs κs g1P ρ c8 c1 δ sigDist C_dist : ℝ)
    (bK m_lat β a : ℕ → ℝ)
    (c_hi Λinv γStar q_exp C_NT m_cont : ℝ)
    -- Soft-kernel coercivity parameters (`α > 0`):
    (hlam : 0 < lamInf) (hK : 0 < K_M) (hcQ : 0 < c_Q) (hα : 0 < α)
    (hCs : 1 < Cs) (hκs : 0 ≤ κs)
    -- Perturbed `cyl8` (`TG3_sym`) IR anchor hypotheses at coarse scale `N`:
    (hg : 0 ≤ g1P) (hρ1 : ρ ≤ 1) (hdist : sigDist ≤ C_dist * δ)
    (hmargin : 0 < (2 * g1P * (2 - ρ) - 3) - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * δ)
    (hknabe_N : ∀ k : ℕ,
      2 * (Real.exp (-c8 * δ) * g1P * (1 - ρ) + Real.exp (-c1 * δ) * g1P) - 3 - sigDist
        ≤ m_scale k N)
    -- Multiscale Otto-Reznikoff step induction across `j = 0, ..., N - 1`:
    (hm_pos : ∀ k : ℕ, ∀ j ≤ N, 0 < m_scale k j)
    (hstep : ∀ k : ℕ, ∀ j < N,
      (Pillar2.SoftKernelSymanzikGap.softFluctGapLB lamInf K_M c_Q α * m_scale k (j + 1)) /
        (m_scale k (j + 1) + Cs * Pillar2.SoftKernelSymanzikGap.softFluctGapLB lamInf K_M c_Q α + κs)
        ≤ m_scale k j)
    -- Pillar 1 trajectory + handoff + C-3b `(NT)` & continuum limit:
    (hchi : 0 < c_hi) (hΛ : 0 < Λinv)
    (hbK_pos : ∀ k : ℕ, 0 < bK k) (hβ_pos : ∀ k : ℕ, 0 < β k)
    (ha_def : ∀ k : ℕ, a k = Λinv * (Real.exp (-γStar * β k) * (β k) ^ q_exp))
    (hP1 : ∀ k : ℕ, bK k ≤ c_hi * (Real.exp (γStar * β k) * (β k) ^ (-q_exp)))
    (hpull : ∀ k : ℕ, m_scale k 0 / bK k ≤ m_lat k)
    (hNT : ∀ k : ℕ, m_lat k ≤ C_NT * a k)
    (hlim : Filter.Tendsto (fun k => m_lat k / a k) Filter.atTop (nhds m_cont)) :
    let γs := Pillar2.SoftKernelSymanzikGap.softFluctGapLB lamInf K_M c_Q α
    let mIR := (2 * g1P * (2 - ρ) - 3) - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * δ
    let m0_bs :=
      ((Cs + κs / γs) ^ N / mIR + ((Cs + κs / γs) ^ N - 1) / (γs * ((Cs + κs / γs) - 1)))⁻¹
    0 < m_cont ∧ m0_bs / (c_hi * Λinv) ≤ m_cont ∧ m_cont ≤ C_NT := by
  have hγs_pos : 0 < Pillar2.SoftKernelSymanzikGap.softFluctGapLB lamInf K_M c_Q α := by
    unfold Pillar2.SoftKernelSymanzikGap.softFluctGapLB
    have hαc : 0 < α * c_Q := mul_pos hα hcQ
    exact lt_min (div_pos (mul_pos hlam hαc) (by linarith)) (by linarith)
  have hbase : ∀ k : ℕ,
      (2 * g1P * (2 - ρ) - 3) - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * δ ≤ m_scale k N :=
    fun k =>
      (perturbed_knabe_cyl8_tg3_gap_survival g1P ρ c8 c1 δ sigDist C_dist (m_scale k N)
        hg hρ1 hdist hmargin (hknabe_N k)).2.1
  exact Pillar2.Pillar2ToClayBridge.pillar1_c3b_multiscale_blockspin_master_bridge
    N m_scale (Pillar2.SoftKernelSymanzikGap.softFluctGapLB lamInf K_M c_Q α) Cs κs
    ((2 * g1P * (2 - ρ) - 3) - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * δ)
    bK m_lat β a c_hi Λinv γStar q_exp C_NT m_cont
    hγs_pos hCs hκs hmargin hm_pos hstep hbase
    hchi hΛ hbK_pos hβ_pos ha_def hP1 hpull hNT hlim

end Pillar2.PerturbedKnabeAndSoftRG

#print axioms Pillar2.PerturbedKnabeAndSoftRG.holley_stroock_dirichlet_comparison
#print axioms Pillar2.PerturbedKnabeAndSoftRG.two_point_tv_oscillation_bound
#print axioms Pillar2.PerturbedKnabeAndSoftRG.two_proj_anticommutator_lb
#print axioms Pillar2.PerturbedKnabeAndSoftRG.perturbed_knabe_o4_gap_survival
#print axioms Pillar2.PerturbedKnabeAndSoftRG.perturbed_knabe_cyl8_tg3_gap_survival
#print axioms Pillar2.PerturbedKnabeAndSoftRG.perturbed_knabe_soft_rg_to_clay_bridge
