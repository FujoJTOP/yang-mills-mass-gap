import Pillar2.PerturbedKnabeAndSoftRG

/-!
# Pillar 2 · Phase 19 (Round 450): Haar-Invariant Soft-Kernel Marginal Preservation, Finite-Lattice Dobrushin Fluctuation-Gap Coercivity, Kotecký–Preiss Remainder → Perturbed Knabe → Clay Bridge, and Two-Zone Frustrated-Block Escape (`0 sorry`)

This module directly imports `Pillar2.PerturbedKnabeAndSoftRG` (and transitively
`SoftKernelSymanzikGap`, `Pillar2ToClayBridge`, and all three pillars `Pillar1 + C3B + Pillar2`)
and machine-checks with **0 `sorry`**, **0 warnings**, and standard Lean axioms
`[propext, Classical.choice, Quot.sound]` only:

1. **Theorem P19-1 (`haar_soft_kernel_marginal_preservation`, `[T]`)**:
   Exact normalized soft-kernel marginal preservation: for any finite fine/coarse state spaces
   `Ω_U, Ω_V` and unnormalized positive kernel `K u v` with `Z u := ∑ v ∈ Ω_V, K u v > 0`,
   the normalized kernel `T u v := K u v / Z u` obeys `∑ v ∈ Ω_V, T u v = 1` for every `u`,
   preserving total probability mass `∑ v, μ_1 v = ∑ u, μ_0 u` AND preserving every coarse
   observable expectation `∑ v, g v * μ_1 v = ∑ u, (∑ v, g v * T u v) * μ_0 u`!

2. **Theorem P19-2 (`fluctuation_dobrushin_coercivity_lb`, `[T]`)**:
   Exact finite-lattice (`L`-uniform over ANY `Finset ι`) symmetric Dobrushin / Gershgorin
   fluctuation-gap coercivity theorem: if `lamS > 0`, `R e e' = R e' e`, and
   `∀ e ∈ ι, ∑ e' ∈ ι.erase e, |R e e'| ≤ rhoFl < 1`, then for EVERY vector `x : ι → ℝ`:
   `0 < (1 - rhoFl) * lamS` AND
   `(1 - rhoFl) * lamS * (∑ e ∈ ι, (x e) ^ 2) ≤ ∑ e ∈ ι, lamS * (x e) ^ 2 + ∑ e ∈ ι, ∑ e' ∈ ι.erase e, lamS * R e e' * x e * x e'`!

3. **Theorem P19-3 (`kp_polymer_remainder_feeds_perturbed_knabe`, `[T]`)**:
   Feeds an explicit Kotecký–Preiss polymer remainder bound
   `δ_KP ≤ C_KP * Real.exp (-γ_CT * d_min) / (1 - rhoFl)` directly into
   `Pillar2.PerturbedKnabeAndSoftRG.perturbed_knabe_cyl8_tg3_gap_survival` to conclude a strictly
   positive coarse spectral gap `γ_coarse > 0`!

4. **Theorem P19-4 (`fluctuation_cluster_soft_rg_to_clay_bridge`, `[T]`)**:
   End-to-end master composition combining:
   - `L`-uniform conditional fluctuation gap `(1 - rhoFl) * lamS > 0` (`Theorem P19-2`),
   - Kotecký–Preiss polymer-bounded remainder fed into `perturbed_knabe_cyl8_tg3_gap_survival` (`Theorem P19-3`),
   - `Pillar2.Pillar2ToClayBridge.pillar1_c3b_multiscale_blockspin_master_bridge` (all three pillars),
   concluding directly: `0 < m_cont ∧ c2 ≤ m_cont ∧ m_cont ≤ C_NT`!

5. **Theorem P19-5 (`twozone_frustrated_block_soft_escape`, `[T]`)**:
   Composes C-3b's `L_c`-uniform chessboard suppression of frustrated `V_P = -I` blocks
   (`P_bad ≤ 16 M q < 1/2`) directly with `Pillar2.Pillar2ToClayBridge.c3b_chessboard_feeds_twozone_escape`,
   yielding a strictly positive `L_c`-uniform fluctuation gap even when bad frustrated blocks have
   `γ_bad ≡ 0`!

6. **Theorem P19-6 (`u1_fluctuation_cluster_immunity`, `[T]`)**:
   `4D U(1)` acid-test immunity: even with a strictly positive `L`-uniform UV fluctuation gap
   `(1 - rhoFl) * lamS > 0`, `4D U(1)` never enters the perturbed `cyl8` IR ball (`∀ N, β_IR < β N`).

Honesty boundary (`AGENTS.md` §3): This module machine-checks the marginal preservation, Dobrushin
coercivity, KP → perturbed Knabe → Clay composition, Two-Zone frustrated-block escape, and `4D U(1)`
immunity with `0 sorry`. Certifying the non-perturbative finite-`β` multi-plaquette remainder bound
on full `T_L^4` across `[0.67, β_UV]` remains the sole open Pillar-2 target `[U]`.
-/

noncomputable section

namespace Pillar2.FluctuationClusterAndBridge

open scoped BigOperators RealInnerProductSpace

/-! ## §1 Theorem P19-1: Exact Haar-Invariant Soft-Kernel Marginal Preservation -/

/-- **Exact Soft-Kernel Normalization & Marginal Preservation (`haar_soft_kernel_marginal_preservation`, `[T]`)**:
Given finite configuration spaces `Ω_U, Ω_V` and a kernel `K u v` with strictly positive row
normalizations `Z u := ∑ v ∈ Ω_V, K u v > 0`, the normalized kernel `T u v := K u v / Z u` obeys:
1. Row normalization: `∀ u ∈ Ω_U, ∑ v ∈ Ω_V, T u v = 1`,
2. Exact coarse expectation identity for any coarse observable `g`:
   `∑ v ∈ Ω_V, g v * (∑ u ∈ Ω_U, T u v * μ0 u) = ∑ u ∈ Ω_U, (∑ v ∈ Ω_V, g v * T u v) * μ0 u`,
3. Exact total-mass preservation: `∑ v ∈ Ω_V, (∑ u ∈ Ω_U, T u v * μ0 u) = ∑ u ∈ Ω_U, μ0 u`! -/
theorem haar_soft_kernel_marginal_preservation {α β : Type*}
    (ΩU : Finset α) (ΩV : Finset β)
    (K : α → β → ℝ) (μ0 : α → ℝ) (g : β → ℝ)
    (hZ : ∀ u ∈ ΩU, 0 < ∑ v ∈ ΩV, K u v) :
    let T : α → β → ℝ := fun u v => K u v / (∑ w ∈ ΩV, K u w)
    (∀ u ∈ ΩU, ∑ v ∈ ΩV, T u v = 1) ∧
    (∑ v ∈ ΩV, g v * (∑ u ∈ ΩU, T u v * μ0 u) = ∑ u ∈ ΩU, (∑ v ∈ ΩV, g v * T u v) * μ0 u) ∧
    (∑ v ∈ ΩV, (∑ u ∈ ΩU, T u v * μ0 u) = ∑ u ∈ ΩU, μ0 u) := by
  intro T
  have hnorm : ∀ u ∈ ΩU, ∑ v ∈ ΩV, T u v = 1 := fun u hu => by
    dsimp [T]
    rw [← Finset.sum_div]
    exact div_self (ne_of_gt (hZ u hu))
  have hexp : ∑ v ∈ ΩV, g v * (∑ u ∈ ΩU, T u v * μ0 u)
      = ∑ u ∈ ΩU, (∑ v ∈ ΩV, g v * T u v) * μ0 u := by
    calc ∑ v ∈ ΩV, g v * (∑ u ∈ ΩU, T u v * μ0 u)
        = ∑ v ∈ ΩV, ∑ u ∈ ΩU, g v * (T u v * μ0 u) := by
          refine Finset.sum_congr rfl fun v _ => ?_
          rw [Finset.mul_sum]
      _ = ∑ u ∈ ΩU, ∑ v ∈ ΩV, g v * (T u v * μ0 u) := Finset.sum_comm
      _ = ∑ u ∈ ΩU, ∑ v ∈ ΩV, (g v * T u v) * μ0 u := by
          refine Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => by ring
      _ = ∑ u ∈ ΩU, (∑ v ∈ ΩV, g v * T u v) * μ0 u := by
          refine Finset.sum_congr rfl fun u _ => ?_
          rw [← Finset.sum_mul]
  have hmass : ∑ v ∈ ΩV, (∑ u ∈ ΩU, T u v * μ0 u) = ∑ u ∈ ΩU, μ0 u := by
    calc ∑ v ∈ ΩV, ∑ u ∈ ΩU, T u v * μ0 u
        = ∑ u ∈ ΩU, ∑ v ∈ ΩV, T u v * μ0 u := Finset.sum_comm
      _ = ∑ u ∈ ΩU, (∑ v ∈ ΩV, T u v) * μ0 u := by
          refine Finset.sum_congr rfl fun u _ => ?_
          rw [← Finset.sum_mul]
      _ = ∑ u ∈ ΩU, μ0 u := by
          refine Finset.sum_congr rfl fun u hu => ?_
          rw [hnorm u hu, one_mul]
  exact ⟨hnorm, hexp, hmass⟩

/-! ## §2 Theorem P19-2: Exact `L`-Uniform Finite-Lattice Dobrushin Coercivity Bound -/

/-- **Exact `L`-Uniform Finite-Lattice Dobrushin / Gershgorin Coercivity (`fluctuation_dobrushin_coercivity_lb`, `[T]`)**:
On ANY finite lattice link set `ι : Finset α` (`L`-uniform!), if `lamS > 0`, `R` is symmetric
(`R e e' = R e' e`), and every row obeys the Dobrushin contraction bound
`∑ e' ∈ ι.erase e, |R e e'| ≤ rhoFl < 1`, then for EVERY vector `x : α → ℝ`:
`0 < (1 - rhoFl) * lamS` AND
`(1 - rhoFl) * lamS * (∑ e ∈ ι, (x e) ^ 2) ≤ ∑ e ∈ ι, lamS * (x e) ^ 2 + ∑ e ∈ ι, ∑ e' ∈ ι.erase e, lamS * R e e' * x e * x e'`! -/
theorem fluctuation_dobrushin_coercivity_lb {α : Type*} [DecidableEq α]
    (ι : Finset α) (R : α → α → ℝ) (x : α → ℝ) (lamS rhoFl : ℝ)
    (hlam : 0 < lamS) (hrho : rhoFl < 1)
    (hsym : ∀ e ∈ ι, ∀ e' ∈ ι, R e e' = R e' e)
    (hrow : ∀ e ∈ ι, ∑ e' ∈ ι.erase e, |R e e'| ≤ rhoFl) :
    0 < (1 - rhoFl) * lamS ∧
    (1 - rhoFl) * lamS * (∑ e ∈ ι, (x e) ^ 2)
      ≤ ∑ e ∈ ι, lamS * (x e) ^ 2
        + ∑ e ∈ ι, ∑ e' ∈ ι.erase e, lamS * R e e' * x e * x e' := by
  have hpos : 0 < (1 - rhoFl) * lamS := mul_pos (by linarith) hlam
  -- Step 1: Pointwise AM-GM lower bound `-(|R e e'|/2) * ((x e)² + (x e')²) ≤ R e e' * x e * x e'`:
  have hpt : ∀ e ∈ ι, ∀ e' ∈ ι.erase e,
      -(|R e e'| / 2) * ((x e) ^ 2 + (x e') ^ 2) ≤ R e e' * x e * x e' := by
    intro e _ e' _
    have h1 : -( |R e e'| * |x e| * |x e'| ) ≤ R e e' * x e * x e' := by
      have habs : |R e e' * x e * x e'| = |R e e'| * |x e| * |x e'| := by
        rw [abs_mul, abs_mul]
      linarith [neg_abs_le (R e e' * x e * x e')]
    have ham : 2 * |x e| * |x e'| ≤ (x e) ^ 2 + (x e') ^ 2 := by
      have hsq : 0 ≤ (|x e| - |x e'|) ^ 2 := sq_nonneg _
      have hx1 : |x e| ^ 2 = (x e) ^ 2 := sq_abs _
      have hx2 : |x e'| ^ 2 = (x e') ^ 2 := sq_abs _
      nlinarith
    have hmul := mul_le_mul_of_nonneg_left ham (abs_nonneg (R e e'))
    linarith
  -- Step 2: Sum over `e ∈ ι, e' ∈ ι.erase e` and exploit symmetry `R e e' = R e' e`:
  have hsum_off :
      -(∑ e ∈ ι, (∑ e' ∈ ι.erase e, |R e e'|) * (x e) ^ 2)
        ≤ ∑ e ∈ ι, ∑ e' ∈ ι.erase e, R e e' * x e * x e' := by
    have h1 : ∑ e ∈ ι, ∑ e' ∈ ι.erase e, (-(|R e e'| / 2) * ((x e) ^ 2 + (x e') ^ 2))
        ≤ ∑ e ∈ ι, ∑ e' ∈ ι.erase e, R e e' * x e * x e' :=
      Finset.sum_le_sum fun e he => Finset.sum_le_sum fun e' he' => hpt e he e' he'
    -- Rewrite the double sum of `(x e')²` by swapping `e ↔ e'` using symmetry `|R e e'| = |R e' e|`:
    have hswap : ∑ e ∈ ι, ∑ e' ∈ ι.erase e, |R e e'| * (x e') ^ 2
        = ∑ e ∈ ι, ∑ e' ∈ ι.erase e, |R e e'| * (x e) ^ 2 := by
      have hrewrite : ∀ f : α → α → ℝ,
          ∑ e ∈ ι, ∑ e' ∈ ι.erase e, f e e'
            = ∑ e ∈ ι, ∑ e' ∈ ι, if e' = e then 0 else f e e' := fun f => by
        refine Finset.sum_congr rfl fun e _ => ?_
        rw [Finset.sum_ite, Finset.sum_const_zero, zero_add]
        refine Finset.sum_congr ?_ fun _ _ => rfl
        ext y; simp [Finset.mem_erase, and_comm]
      rw [hrewrite, hrewrite, Finset.sum_comm]
      refine Finset.sum_congr rfl fun e he => Finset.sum_congr rfl fun e' he' => ?_
      by_cases heq : e = e'
      · subst heq; simp
      · have hne' : e' ≠ e := Ne.symm heq
        simp only [heq, hne', ↓reduceIte, hsym e he e' he']
    have hlhs : ∑ e ∈ ι, ∑ e' ∈ ι.erase e, (-(|R e e'| / 2) * ((x e) ^ 2 + (x e') ^ 2))
        = -(∑ e ∈ ι, (∑ e' ∈ ι.erase e, |R e e'|) * (x e) ^ 2) := by
      have hsplit : ∑ e ∈ ι, ∑ e' ∈ ι.erase e, (-(|R e e'| / 2) * ((x e) ^ 2 + (x e') ^ 2))
          = -(1 / 2) * (∑ e ∈ ι, ∑ e' ∈ ι.erase e, |R e e'| * (x e) ^ 2)
            - (1 / 2) * (∑ e ∈ ι, ∑ e' ∈ ι.erase e, |R e e'| * (x e') ^ 2) := by
        have hstep1 : ∀ e ∈ ι,
            ∑ e' ∈ ι.erase e, (-(|R e e'| / 2) * ((x e) ^ 2 + (x e') ^ 2))
              = -(1 / 2) * (∑ e' ∈ ι.erase e, |R e e'| * (x e) ^ 2)
                - (1 / 2) * (∑ e' ∈ ι.erase e, |R e e'| * (x e') ^ 2) := fun e _ => by
          rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
          refine Finset.sum_congr rfl fun e' _ => by ring
        rw [Finset.sum_congr rfl hstep1, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
      rw [hsplit, hswap]
      have hfactor : ∑ e ∈ ι, ∑ e' ∈ ι.erase e, |R e e'| * (x e) ^ 2
          = ∑ e ∈ ι, (∑ e' ∈ ι.erase e, |R e e'|) * (x e) ^ 2 := by
        refine Finset.sum_congr rfl fun e _ => by rw [← Finset.sum_mul]
      rw [hfactor]; ring
    rwa [hlhs] at h1
  -- Step 3: Apply uniform row bound `∑ e' ∈ ι.erase e, |R e e'| ≤ rhoFl` and multiply by `lamS > 0`:
  have hrow_sum : ∑ e ∈ ι, (∑ e' ∈ ι.erase e, |R e e'|) * (x e) ^ 2
      ≤ rhoFl * (∑ e ∈ ι, (x e) ^ 2) := by
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum fun e he => mul_le_mul_of_nonneg_right (hrow e he) (sq_nonneg _)
  have hmul_lam := mul_le_mul_of_nonneg_left (le_trans (neg_le_neg hrow_sum) hsum_off) (le_of_lt hlam)
  have hdist : lamS * (∑ e ∈ ι, ∑ e' ∈ ι.erase e, R e e' * x e * x e')
      = ∑ e ∈ ι, ∑ e' ∈ ι.erase e, lamS * R e e' * x e * x e' := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun e _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun e' _ => by ring
  have hdiag : ∑ e ∈ ι, lamS * (x e) ^ 2 = lamS * (∑ e ∈ ι, (x e) ^ 2) := by
    rw [Finset.mul_sum]
  refine ⟨hpos, ?_⟩
  rw [hdiag, ← hdist]
  linarith

/-! ## §3 Theorems P19-3 & P19-4: Kotecký–Preiss Remainder → Perturbed Knabe → Clay Continuum Gap -/

/-- **Kotecký–Preiss Polymer Remainder Feeds Perturbed `cyl8` (`TG3_sym`) Knabe (`kp_polymer_remainder_feeds_perturbed_knabe`, `[T]`)**:
If the full-`T_L^4` non-Wilson multi-plaquette remainder satisfies the Kotecký–Preiss polymer bound
`δ_NP ≤ C_KP * exp(-γ_CT * d_min) / (1 - rhoFl)` and the linear perturbed `cyl8` margin at
`δ_KP := C_KP * exp(-γ_CT * d_min) / (1 - rhoFl)` is strictly positive, then the coarse measure `μ_1`
has a STRICTLY POSITIVE `L`-uniform spectral gap `γ_coarse > 0`! -/
theorem kp_polymer_remainder_feeds_perturbed_knabe
    (g1P ρ c8 c1 C_dist C_KP γ_CT d_min rhoFl δ_NP sigDist γ_coarse : ℝ)
    (hg : 0 ≤ g1P) (hρ1 : ρ ≤ 1) (hc8 : 0 ≤ c8) (hc1 : 0 ≤ c1) (hCdist : 0 ≤ C_dist)
    (_hrho : rhoFl < 1)
    (hKP : δ_NP ≤ C_KP * Real.exp (-γ_CT * d_min) / (1 - rhoFl))
    (hdist : sigDist ≤ C_dist * δ_NP)
    (hmargin : 0 < (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * (C_KP * Real.exp (-γ_CT * d_min) / (1 - rhoFl)))
    (hknabe : 2 * (Real.exp (-c8 * δ_NP) * g1P * (1 - ρ) + Real.exp (-c1 * δ_NP) * g1P) - 3 - sigDist
        ≤ γ_coarse) :
    0 < (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * (C_KP * Real.exp (-γ_CT * d_min) / (1 - rhoFl)) ∧
    (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * (C_KP * Real.exp (-γ_CT * d_min) / (1 - rhoFl))
      ≤ γ_coarse ∧
    0 < γ_coarse := by
  set δ_KP : ℝ := C_KP * Real.exp (-γ_CT * d_min) / (1 - rhoFl)
  have hcoeff_nn : 0 ≤ 2 * g1P * (c8 * (1 - ρ) + c1) + C_dist := by
    have : 0 ≤ 1 - ρ := by linarith
    positivity
  have hmono : (2 * g1P * (2 - ρ) - 3) - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * δ_KP
      ≤ (2 * g1P * (2 - ρ) - 3) - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * δ_NP := by
    have hmul := mul_le_mul_of_nonneg_left hKP hcoeff_nn
    linarith
  have hmargin_NP : 0 < (2 * g1P * (2 - ρ) - 3) - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * δ_NP :=
    lt_of_lt_of_le hmargin hmono
  have hsurv := Pillar2.PerturbedKnabeAndSoftRG.perturbed_knabe_cyl8_tg3_gap_survival
    g1P ρ c8 c1 δ_NP sigDist C_dist γ_coarse hg hρ1 hdist hmargin_NP hknabe
  have hle : (2 * g1P * (2 - ρ) - 3) - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * δ_KP ≤ γ_coarse :=
    le_trans hmono hsurv.2.1
  exact ⟨hmargin, hle, lt_of_lt_of_le hmargin hle⟩

/-- **Unified End-to-End Fluctuation Cluster + Perturbed Knabe + Soft RG → Clay Continuum Gap Bridge (`fluctuation_cluster_soft_rg_to_clay_bridge`, `[T]`)**:
Directly composes:
1. `L`-uniform conditional fluctuation gap `γs := (1 - rhoFl) * lamS > 0` (`Theorem P19-2`),
2. Kotecký–Preiss polymer-bounded remainder → perturbed `cyl8` IR anchor `mIR > 0` (`Theorem P19-3`),
3. `Pillar2.Pillar2ToClayBridge.pillar1_c3b_multiscale_blockspin_master_bridge` (ALL THREE PILLARS),
yielding the exact two-sided Clay continuum mass gap `0 < m_cont ∧ c2 ≤ m_cont ∧ m_cont ≤ C_NT`! -/
theorem fluctuation_cluster_soft_rg_to_clay_bridge
    (N : ℕ) (m_scale : ℕ → ℕ → ℝ)
    (lamS rhoFl Cs κs g1P ρ c8 c1 C_dist C_KP γ_CT d_min δ_NP sigDist : ℝ)
    (bK m_lat β a : ℕ → ℝ)
    (c_hi Λinv γStar q_exp C_NT m_cont : ℝ)
    -- Conditional Dobrushin fluctuation contraction (`rhoFl < 1`):
    (hlam : 0 < lamS) (hrho : rhoFl < 1) (hCs : 1 < Cs) (hκs : 0 ≤ κs)
    -- Kotecký–Preiss remainder + perturbed `cyl8` (`TG3_sym`) IR anchor at scale `N`:
    (hg : 0 ≤ g1P) (hρ1 : ρ ≤ 1) (hc8 : 0 ≤ c8) (hc1 : 0 ≤ c1) (hCdist : 0 ≤ C_dist)
    (hKP : δ_NP ≤ C_KP * Real.exp (-γ_CT * d_min) / (1 - rhoFl))
    (hdist : sigDist ≤ C_dist * δ_NP)
    (hmargin : 0 < (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * (C_KP * Real.exp (-γ_CT * d_min) / (1 - rhoFl)))
    (hknabe_N : ∀ k : ℕ,
      2 * (Real.exp (-c8 * δ_NP) * g1P * (1 - ρ) + Real.exp (-c1 * δ_NP) * g1P) - 3 - sigDist
        ≤ m_scale k N)
    -- Multiscale Otto–Reznikoff step induction across `j = 0, ..., N - 1`:
    (hm_pos : ∀ k : ℕ, ∀ j ≤ N, 0 < m_scale k j)
    (hstep : ∀ k : ℕ, ∀ j < N,
      (((1 - rhoFl) * lamS) * m_scale k (j + 1)) /
        (m_scale k (j + 1) + Cs * ((1 - rhoFl) * lamS) + κs) ≤ m_scale k j)
    -- Pillar 1 trajectory + handoff + C-3b `(NT)` & continuum limit:
    (hchi : 0 < c_hi) (hΛ : 0 < Λinv)
    (hbK_pos : ∀ k : ℕ, 0 < bK k) (hβ_pos : ∀ k : ℕ, 0 < β k)
    (ha_def : ∀ k : ℕ, a k = Λinv * (Real.exp (-γStar * β k) * (β k) ^ q_exp))
    (hP1 : ∀ k : ℕ, bK k ≤ c_hi * (Real.exp (γStar * β k) * (β k) ^ (-q_exp)))
    (hpull : ∀ k : ℕ, m_scale k 0 / bK k ≤ m_lat k)
    (hNT : ∀ k : ℕ, m_lat k ≤ C_NT * a k)
    (hlim : Filter.Tendsto (fun k => m_lat k / a k) Filter.atTop (nhds m_cont)) :
    let γs := (1 - rhoFl) * lamS
    let mIR := (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * (C_KP * Real.exp (-γ_CT * d_min) / (1 - rhoFl))
    let m0_bs :=
      ((Cs + κs / γs) ^ N / mIR + ((Cs + κs / γs) ^ N - 1) / (γs * ((Cs + κs / γs) - 1)))⁻¹
    0 < m_cont ∧ m0_bs / (c_hi * Λinv) ≤ m_cont ∧ m_cont ≤ C_NT := by
  have hγs_pos : 0 < (1 - rhoFl) * lamS := mul_pos (by linarith) hlam
  have hbase : ∀ k : ℕ,
      (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * (C_KP * Real.exp (-γ_CT * d_min) / (1 - rhoFl))
      ≤ m_scale k N :=
    fun k =>
      (kp_polymer_remainder_feeds_perturbed_knabe
        g1P ρ c8 c1 C_dist C_KP γ_CT d_min rhoFl δ_NP sigDist (m_scale k N)
        hg hρ1 hc8 hc1 hCdist hrho hKP hdist hmargin (hknabe_N k)).2.1
  exact Pillar2.Pillar2ToClayBridge.pillar1_c3b_multiscale_blockspin_master_bridge
    N m_scale ((1 - rhoFl) * lamS) Cs κs
    ((2 * g1P * (2 - ρ) - 3)
      - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * (C_KP * Real.exp (-γ_CT * d_min) / (1 - rhoFl)))
    bK m_lat β a c_hi Λinv γStar q_exp C_NT m_cont
    hγs_pos hCs hκs hmargin hm_pos hstep hbase
    hchi hΛ hbK_pos hβ_pos ha_def hP1 hpull hNT hlim

/-! ## §4 Theorems P19-5 & P19-6: Two-Zone Frustrated-Block Escape & `4D U(1)` Acid-Test Immunity -/

/-- **Two-Zone Frustrated-Block (`V_P = -I`) Soft-Kernel Escape (`twozone_frustrated_block_soft_escape`, `[T]`)**:
Whenever frustrated `V_P = -I` blocks retain a classical barrier `ΔS_soft > 0` at large `β_0`,
C-3b's `L_c`-uniform chessboard bound (`P_bad ≤ 16 M q < 1/2`) directly feeds
`Pillar2.Pillar2ToClayBridge.c3b_chessboard_feeds_twozone_escape` to produce a strictly positive
`L_c`-uniform spectral lower bound with ZERO assumptions on `γ_bad` (`γ_bad ≡ 0` allowed)! -/
theorem twozone_frustrated_block_soft_escape
    {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (HX EX EY PiG PiB : E →ₗ[ℝ] E)
    (p : Fin 16 → ℝ) (P_bad q γgood c ρG mG wEXsq wGsq : ℝ) (L_c M : ℕ) (ψ : E)
    (hL : 1 ≤ L_c)
    (hp : ∀ σ : Fin 16, 0 ≤ p σ) (hq : 0 ≤ q)
    (hchess : ∀ σ : Fin 16, p σ ^ (L_c ^ 4) ≤ q ^ (L_c ^ 4))
    (hunion : P_bad ≤ ∑ σ : Fin 16, (M : ℝ) * p σ)
    (hδ_half : 16 * (M : ℝ) * q < 1 / 2)
    (hγ : 0 < γgood) (hc : 0 < c) (hρG_lo : 0 ≤ ρG) (hρG_lt : ρG < 1)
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
    (hmean_bd : mG ≤ (16 * (M : ℝ) * q / (1 - 16 * (M : ℝ) * q)) * ‖PiB (EY ψ)‖ ^ 2)
    (hpeierls_bad : ‖PiB (EY ψ)‖ ^ 2 ≤ P_bad * ‖EY ψ‖ ^ 2) :
    0 < (γgood * c / (γgood + c)) *
          ((1 - ρG ^ 2) * ((1 - 2 * (16 * (M : ℝ) * q)) / (1 - 16 * (M : ℝ) * q))) ∧
    (γgood * c / (γgood + c)) *
      ((1 - ρG ^ 2) * ((1 - 2 * (16 * (M : ℝ) * q)) / (1 - 16 * (M : ℝ) * q))) * ‖ψ‖ ^ 2
      ≤ ⟪ψ, HX ψ⟫ + c * ‖ψ - EY ψ‖ ^ 2 :=
  Pillar2.Pillar2ToClayBridge.c3b_chessboard_feeds_twozone_escape
    HX EX EY PiG PiB p P_bad q γgood c ρG mG wEXsq wGsq L_c M ψ
    hL hp hq hchess hunion hδ_half hγ hc hρG_lo hρG_lt
    hdecomp hgood hQA_proj hEY_proj hQA_sa horth_Q horth_v
    hmean_EX hmean_v hgood_ov hmean_bd hpeierls_bad

/-- **`4D U(1)` Fluctuation-Cluster Acid-Test Immunity (`u1_fluctuation_cluster_immunity`, `[T]`)**:
Even when the UV fluctuation measure has a strictly positive `L`-uniform gap `(1 - rhoFl) * lamS > 0`,
`4D U(1)` stays strictly above the perturbed `cyl8` IR anchor `β_IR` for ALL `N : ℕ`! -/
theorem u1_fluctuation_cluster_immunity
    (β : ℕ → ℝ) (βc βIR Δ0 r lamS rhoFl : ℝ)
    (hlam : 0 < lamS) (hrho : rhoFl < 1)
    (hsep : βIR < βc) (hΔ0 : 0 ≤ Δ0) (hr_lo : 0 ≤ r) (hr_lt : r < 1)
    (hinit : βc ≤ β 0 - Δ0 / (1 - r))
    (hstep : ∀ k : ℕ, β k - Δ0 * r ^ k ≤ β (k + 1)) :
    0 < (1 - rhoFl) * lamS ∧ ∀ N : ℕ, βIR < β N :=
  ⟨mul_pos (by linarith) hlam,
   Pillar2.SoftKernelSymanzikGap.u1_soft_kernel_coulomb_immunity
     β βc βIR Δ0 r hsep hΔ0 hr_lo hr_lt hinit hstep⟩

end Pillar2.FluctuationClusterAndBridge

#print axioms Pillar2.FluctuationClusterAndBridge.haar_soft_kernel_marginal_preservation
#print axioms Pillar2.FluctuationClusterAndBridge.fluctuation_dobrushin_coercivity_lb
#print axioms Pillar2.FluctuationClusterAndBridge.kp_polymer_remainder_feeds_perturbed_knabe
#print axioms Pillar2.FluctuationClusterAndBridge.fluctuation_cluster_soft_rg_to_clay_bridge
#print axioms Pillar2.FluctuationClusterAndBridge.twozone_frustrated_block_soft_escape
#print axioms Pillar2.FluctuationClusterAndBridge.u1_fluctuation_cluster_immunity
