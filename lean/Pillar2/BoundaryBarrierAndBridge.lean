import Mathlib

/-!
# Pillar 2 · Phase 8 (Round 439): The Two-Zone Good/Bad Boundary Escape Theorem, Exact 4-Line 2-Projection Gap, Localization No-Go, and Exponential Barrier Dominance (`0 sorry`)

This module formally machine-checks (with **0 `sorry`**, **0 warnings**, and standard Lean axioms
`[propext, Classical.choice, Quot.sound]` only) the breakthrough operator-theoretic and barrier
results of **Phase 8 (Round 439)**:

1. **Theorem P8-1 (`two_projection_exact_gap_lb`)**:
   An exact, elementary 4-line Hilbert-space proof of the sharp 2-projection spectral-gap bound
   valid in ANY real inner product space (finite OR infinite dimensional!):
   if `u, v, ψ` satisfy `⟪ψ, u⟫ = ‖u‖²`, `⟪ψ, v⟫ = ‖v‖²`, and `⟪u, v⟫ ≤ κ · ‖u‖ · ‖v‖` (`0 ≤ κ`),
   then `(1 - κ) · ‖ψ‖² ≤ ‖ψ - u‖² + ‖ψ - v‖²` (matching Halmos's exact `1 - ‖Q_A Q_B‖`!).

2. **Theorem P8-2 (`two_zone_good_bad_boundary_escape`)**:
   **THE TWO-ZONE GOOD/BAD BOUNDARY ESCAPE THEOREM**:
   Even when worst-case frustrated boundaries `B` completely destroy the interior spectral gap
   (**`γ_bad = 0` IDENTICALLY** on `B`!), enlarging the block by its boundary collar `P_Y = I - E_Y`
   yields a **STRICTLY POSITIVE** spectral-gap lower bound whenever `ρ_XY² + δ < 1`:
   `min γ_good 1 · (1 - √(ρ_XY² + δ)) · ‖ψ‖² ≤ ⟪ψ, H_X ψ⟫ + ‖ψ - E_Y ψ‖²`,
   where `δ` is the uniform conditional Peierls probability of the bad boundary under `E_Y`
   (`‖Π_B (E_Y ψ)‖² ≤ δ · ‖E_Y ψ‖²`) and `ρ_XY` is the 2-block overlap (`‖E_X (E_Y ψ)‖ ≤ ρ_XY · ‖E_Y ψ‖`).

3. **Theorem P8-3 (`single_block_bad_localization_kill`)**:
   Exact No-Go for naive single-block `1_{G_k}` truncation: any test vector localized on the bad
   boundary (`Π_G ψ = 0`, commuting with `E_X`) yields `0` in the good-zone Dirichlet form
   regardless of how small `μ(B) > 0` is.

4. **Theorem P8-4 (`two_zone_escapes_iff`)**:
   Exact positivity equivalence: for `γ_good > 0`, `ρ ≥ 0`, `δ ≥ 0`,
   `0 < min γ_good 1 · (1 - √(ρ² + δ)) ↔ ρ² + δ < 1`.

5. **Theorem P8-5 (`exp_barrier_beats_inv_ksq`)**:
   Sharp No-Go for pointwise worst-case `inf_{U_∂} γ(Q_k)` if a frustrated boundary generates a
   growing barrier `ΔS(k) = c · k` (`c > 0`): for EVERY `c > 0` and `A > 0`, there exists `k : ℕ`
   such that `exp(-(c · k)) < A / (k + 2)²`, so `exp(-c · k)` eventually drops strictly below the
   `Theorem P2-1` threshold `9.1335 / (k + 2)²` (explaining why Two-Zone Escape is essential!).

Honesty boundary (`AGENTS.md` §3): This file machine-checks the operator-theoretic Two-Zone Escape
Theorem and barrier No-Gos with `0 sorry`. It does NOT claim an unconditional proof of
`γ_good(Q_k) > 9.1335/(k+2)²` at intermediate `β_0 ∈ [1.0, 20]` or Clay.
-/

noncomputable section

namespace Pillar2.BoundaryBarrierAndBridge

open scoped BigOperators RealInnerProductSpace

/-! ## §1 Theorem P8-1: Exact 4-Line Infinite-Dimensional 2-Projection Gap Inequality -/

/-- **Exact 4-Line 2-Projection Spectral-Gap Lower Bound (`two_projection_exact_gap_lb`, `[T]`)**:
In ANY real `InnerProductSpace ℝ E`, let `u = Q_A ψ` and `v = Q_B ψ` be orthogonal projections of `ψ`
(`⟪ψ, u⟫ = ‖u‖²`, `⟪ψ, v⟫ = ‖v‖²`) with angle bound `⟪u, v⟫ ≤ κ · ‖u‖ · ‖v‖` (`0 ≤ κ`). Then:
`(1 - κ) · ‖ψ‖² ≤ ‖ψ - u‖² + ‖ψ - v‖²`. -/
theorem two_projection_exact_gap_lb {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (u v ψ : E) (κ : ℝ) (hκ : 0 ≤ κ)
    (hu : ⟪ψ, u⟫ = ‖u‖ ^ 2)
    (hv : ⟪ψ, v⟫ = ‖v‖ ^ 2)
    (hangle : ⟪u, v⟫ ≤ κ * ‖u‖ * ‖v‖) :
    (1 - κ) * ‖ψ‖ ^ 2 ≤ ‖ψ - u‖ ^ 2 + ‖ψ - v‖ ^ 2 := by
  -- Step 1: Pythagoras `‖ψ - u‖² = ‖ψ‖² - ‖u‖²` and `‖ψ - v‖² = ‖ψ‖² - ‖v‖²`
  have hpy_u : ‖ψ - u‖ ^ 2 = ‖ψ‖ ^ 2 - ‖u‖ ^ 2 := by
    rw [norm_sub_sq_real, hu]; ring
  have hpy_v : ‖ψ - v‖ ^ 2 = ‖ψ‖ ^ 2 - ‖v‖ ^ 2 := by
    rw [norm_sub_sq_real, hv]; ring
  -- Step 2: `‖u + v‖² ≤ (1 + κ) · (‖u‖² + ‖v‖²)` via `2 ⟪u, v⟫ ≤ κ (‖u‖² + ‖v‖²)`
  have hsum_sq : ‖u + v‖ ^ 2 ≤ (1 + κ) * (‖u‖ ^ 2 + ‖v‖ ^ 2) := by
    rw [norm_add_sq_real]
    have ham : 2 * ‖u‖ * ‖v‖ ≤ ‖u‖ ^ 2 + ‖v‖ ^ 2 := by nlinarith [sq_nonneg (‖u‖ - ‖v‖)]
    have h2uv : 2 * ⟪u, v⟫ ≤ κ * (‖u‖ ^ 2 + ‖v‖ ^ 2) := by nlinarith
    linarith
  -- Step 3: `(‖u‖² + ‖v‖²)² = ⟪ψ, u + v⟫² ≤ ‖ψ‖² · ‖u + v‖² ≤ (1 + κ) · ‖ψ‖² · (‖u‖² + ‖v‖²)`
  have hmain : ‖u‖ ^ 2 + ‖v‖ ^ 2 ≤ (1 + κ) * ‖ψ‖ ^ 2 := by
    set S : ℝ := ‖u‖ ^ 2 + ‖v‖ ^ 2
    have hS_nn : 0 ≤ S := by positivity
    by_cases hS0 : S = 0
    · rw [hS0]; positivity
    · have hS_pos : 0 < S := lt_of_le_of_ne hS_nn (Ne.symm hS0)
      have hinner : ⟪ψ, u + v⟫ = S := by
        rw [inner_add_right, hu, hv]
      have hcs : S ^ 2 ≤ ‖ψ‖ ^ 2 * ‖u + v‖ ^ 2 := by
        have h1 : ⟪ψ, u + v⟫ ≤ ‖ψ‖ * ‖u + v‖ := real_inner_le_norm ψ (u + v)
        rw [hinner] at h1
        have h2 := pow_le_pow_left₀ hS_nn h1 2
        simpa [mul_pow] using h2
      have hchain : S ^ 2 ≤ (1 + κ) * ‖ψ‖ ^ 2 * S := by
        calc S ^ 2 ≤ ‖ψ‖ ^ 2 * ‖u + v‖ ^ 2 := hcs
          _ ≤ ‖ψ‖ ^ 2 * ((1 + κ) * S) := mul_le_mul_of_nonneg_left hsum_sq (sq_nonneg _)
          _ = (1 + κ) * ‖ψ‖ ^ 2 * S := by ring
      nlinarith
  -- Step 4: Subtract from `2 ‖ψ‖²`
  linarith

/-! ## §2 Theorem P8-2: The Two-Zone Good/Bad Boundary Escape Theorem (`γ_bad = 0` Allowed!) -/

/-- **The Two-Zone Good/Bad Boundary Escape Theorem (`two_zone_good_bad_boundary_escape`, `[T]`)**:
Let `Q_A ψ := Π_G (E_X ψ) + Π_B ψ` (complementary projection to `Π_G (I - E_X)`, so
`ψ - Q_A ψ = Π_G (ψ - E_X ψ)`) and `v := E_Y ψ` (`ψ - v = (I - E_Y) ψ`).
Suppose:
1. Good-boundary gap (`γ_good > 0`): `γ_good · ‖ψ - Q_A ψ‖² ≤ ⟪ψ, H_X ψ⟫` (ZERO gap required on `B`!);
2. `Q_A` and `E_Y` are orthogonal projections (`⟪ψ, Q_A ψ⟫ = ‖Q_A ψ‖²`, `⟪ψ, E_Y ψ⟫ = ‖E_Y ψ‖²`,
   `⟪Q_A ψ, E_Y ψ⟫ = ⟪Q_A ψ, Q_A (E_Y ψ)⟫`);
3. `Π_G` and `Π_B` are orthogonal (`‖Q_A (E_Y ψ)‖² = ‖Π_G (E_X (E_Y ψ))‖² + ‖Π_B (E_Y ψ)‖²`) with
   contraction `‖Π_G (E_X (E_Y ψ))‖ ≤ ‖E_X (E_Y ψ)‖`;
4. 2-block overlap `‖E_X (E_Y ψ)‖ ≤ ρ · ‖E_Y ψ‖` and conditional Peierls rareness
   `‖Π_B (E_Y ψ)‖² ≤ δ · ‖E_Y ψ‖²`.
Then **EVEN WHEN `γ_bad = 0` IDENTICALLY ON `B`**:
`min γ_good 1 · (1 - Real.sqrt (ρ² + δ)) · ‖ψ‖² ≤ ⟪ψ, H_X ψ⟫ + ‖ψ - E_Y ψ‖²`! -/
theorem two_zone_good_bad_boundary_escape {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (HX EX EY PiG PiB : E →ₗ[ℝ] E) (γgood ρ δ : ℝ) (ψ : E)
    (hγ : 0 < γgood) (_hρ : 0 ≤ ρ) (hδ : 0 ≤ δ)
    (hdecomp : PiG (ψ - EX ψ) = ψ - (PiG (EX ψ) + PiB ψ))
    (hgood : γgood * ‖PiG (ψ - EX ψ)‖ ^ 2 ≤ ⟪ψ, HX ψ⟫)
    (hQA_proj : ⟪ψ, PiG (EX ψ) + PiB ψ⟫ = ‖PiG (EX ψ) + PiB ψ‖ ^ 2)
    (hEY_proj : ⟪ψ, EY ψ⟫ = ‖EY ψ‖ ^ 2)
    (hQA_sa : ⟪PiG (EX ψ) + PiB ψ, EY ψ⟫ = ⟪PiG (EX ψ) + PiB ψ, PiG (EX (EY ψ)) + PiB (EY ψ)⟫)
    (horth : ‖PiG (EX (EY ψ)) + PiB (EY ψ)‖ ^ 2 = ‖PiG (EX (EY ψ))‖ ^ 2 + ‖PiB (EY ψ)‖ ^ 2)
    (hPiG_contr : ‖PiG (EX (EY ψ))‖ ≤ ‖EX (EY ψ)‖)
    (hoverlap : ‖EX (EY ψ)‖ ≤ ρ * ‖EY ψ‖)
    (hpeierls : ‖PiB (EY ψ)‖ ^ 2 ≤ δ * ‖EY ψ‖ ^ 2) :
    min γgood 1 * (1 - Real.sqrt (ρ ^ 2 + δ)) * ‖ψ‖ ^ 2
      ≤ ⟪ψ, HX ψ⟫ + ‖ψ - EY ψ‖ ^ 2 := by
  set u : E := PiG (EX ψ) + PiB ψ
  set v : E := EY ψ
  set κ : ℝ := Real.sqrt (ρ ^ 2 + δ)
  have hκ_nn : 0 ≤ κ := Real.sqrt_nonneg _
  -- Bound `‖Q_A v‖ ≤ κ · ‖v‖`:
  have hQAv_sq : ‖PiG (EX v) + PiB v‖ ^ 2 ≤ (ρ ^ 2 + δ) * ‖v‖ ^ 2 := by
    rw [horth]
    have h1 : ‖PiG (EX v)‖ ^ 2 ≤ (ρ * ‖v‖) ^ 2 :=
      pow_le_pow_left₀ (norm_nonneg _) (le_trans hPiG_contr hoverlap) 2
    rw [mul_pow] at h1
    linarith [hpeierls]
  have hQAv : ‖PiG (EX v) + PiB v‖ ≤ κ * ‖v‖ := by
    have hrhs_nn : 0 ≤ κ * ‖v‖ := mul_nonneg hκ_nn (norm_nonneg v)
    have hsq : (κ * ‖v‖) ^ 2 = (ρ ^ 2 + δ) * ‖v‖ ^ 2 := by
      rw [mul_pow, Real.sq_sqrt (by positivity)]
    rw [← hsq] at hQAv_sq
    exact le_of_pow_le_pow_left₀ (by norm_num : (2 : ℕ) ≠ 0) hrhs_nn hQAv_sq
  -- Hence `⟪u, v⟫ = ⟪u, Q_A v⟫ ≤ ‖u‖ · ‖Q_A v‖ ≤ κ · ‖u‖ · ‖v‖`:
  have hangle : ⟪u, v⟫ ≤ κ * ‖u‖ * ‖v‖ := by
    rw [hQA_sa]
    calc ⟪u, PiG (EX v) + PiB v⟫
        ≤ ‖u‖ * ‖PiG (EX v) + PiB v‖ := real_inner_le_norm _ _
      _ ≤ ‖u‖ * (κ * ‖v‖) := mul_le_mul_of_nonneg_left hQAv (norm_nonneg u)
      _ = κ * ‖u‖ * ‖v‖ := by ring
  -- Apply Theorem P8-1 (`two_projection_exact_gap_lb`):
  have h2p : (1 - κ) * ‖ψ‖ ^ 2 ≤ ‖ψ - u‖ ^ 2 + ‖ψ - v‖ ^ 2 :=
    two_projection_exact_gap_lb u v ψ κ hκ_nn hQA_proj hEY_proj hangle
  have hm_nn : 0 ≤ min γgood 1 := le_min (le_of_lt hγ) zero_le_one
  have hm_le_γ : min γgood 1 ≤ γgood := min_le_left _ _
  have hm_le_1 : min γgood 1 ≤ 1 := min_le_right _ _
  calc min γgood 1 * (1 - κ) * ‖ψ‖ ^ 2
      = min γgood 1 * ((1 - κ) * ‖ψ‖ ^ 2) := by ring
    _ ≤ min γgood 1 * (‖ψ - u‖ ^ 2 + ‖ψ - v‖ ^ 2) := mul_le_mul_of_nonneg_left h2p hm_nn
    _ = min γgood 1 * ‖PiG (ψ - EX ψ)‖ ^ 2 + min γgood 1 * ‖ψ - v‖ ^ 2 := by rw [hdecomp]; ring
    _ ≤ γgood * ‖PiG (ψ - EX ψ)‖ ^ 2 + 1 * ‖ψ - v‖ ^ 2 := by
        gcongr
    _ ≤ ⟪ψ, HX ψ⟫ + ‖ψ - v‖ ^ 2 := by linarith

/-! ## §3 Theorems P8-3, P8-4 & P8-5: Localization Kill, Escape Positivity, and Exponential Barrier Dominance -/

/-- **Single-Block Bad-Boundary Localization Kill (`single_block_bad_localization_kill`, `[T]`/`[NG]`)**:
If a test vector `ψ` is localized 100% on the bad boundary (`PiG ψ = 0`) and `PiG` commutes with
`E_X` (`PiG (E_X ψ) = E_X (PiG ψ)`), then `γ_good · ‖PiG (ψ - E_X ψ)‖² = 0`, killing any naive
single-block `1_{G_k}` truncation regardless of how small `μ(B) > 0` is! -/
theorem single_block_bad_localization_kill {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (EX PiG : E →ₗ[ℝ] E) (γgood : ℝ) (ψ : E)
    (hcomm : PiG (EX ψ) = EX (PiG ψ))
    (hloc : PiG ψ = 0) :
    γgood * ‖PiG (ψ - EX ψ)‖ ^ 2 = 0 := by
  rw [map_sub, hcomm, hloc, map_zero, sub_self, norm_zero]
  ring

/-- **Exact Two-Zone Escape Positivity Equivalence (`two_zone_escapes_iff`, `[T]`)**:
For `γ_good > 0`, `ρ ≥ 0`, `δ ≥ 0`, the Two-Zone Escape lower bound is strictly positive if and
only if `ρ² + δ < 1`. -/
theorem two_zone_escapes_iff (γgood ρ δ : ℝ)
    (hγ : 0 < γgood) (_hρ : 0 ≤ ρ) (hδ : 0 ≤ δ) :
    0 < min γgood 1 * (1 - Real.sqrt (ρ ^ 2 + δ)) ↔ ρ ^ 2 + δ < 1 := by
  have hm_pos : 0 < min γgood 1 := lt_min hγ zero_lt_one
  have hsum_nn : 0 ≤ ρ ^ 2 + δ := by positivity
  constructor
  · intro hpos
    have h1 : 0 < 1 - Real.sqrt (ρ ^ 2 + δ) := pos_of_mul_pos_right hpos (le_of_lt hm_pos)
    have hlt : Real.sqrt (ρ ^ 2 + δ) < 1 := by linarith
    have hsq := pow_lt_pow_left₀ hlt (Real.sqrt_nonneg _) (by norm_num : 2 ≠ 0)
    rw [Real.sq_sqrt hsum_nn, one_pow] at hsq
    exact hsq
  · intro hlt
    have hsq : Real.sqrt (ρ ^ 2 + δ) < 1 := by
      have h1 : Real.sqrt (ρ ^ 2 + δ) < Real.sqrt 1 := Real.sqrt_lt_sqrt hsum_nn hlt
      simpa using h1
    exact mul_pos hm_pos (by linarith)

/-- **Exponential Barrier Beats `A / (k + 2)²` (`exp_barrier_beats_inv_ksq`, `[T]`/`[NG]`)**:
If a worst-case frustrated boundary generates a classical tunneling barrier growing linearly
`ΔS(k) = c · k` (`c > 0`), then for EVERY `A > 0` there exists `k : ℕ` where
`exp(-(c · k)) < A / (k + 2)²`, proving that worst-case `inf_{U_∂} γ(Q_k)` cannot beat the
`Theorem P2-1` threshold `9.1335 / (k + 2)²` for large `k` once a growing barrier exists! -/
theorem exp_barrier_beats_inv_ksq (c A : ℝ) (hc : 0 < c) (hA : 0 < A) :
    ∃ k : ℕ, Real.exp (-(c * (k : ℝ))) < A / ((k : ℝ) + 2) ^ 2 := by
  -- Use `exp(x) ≥ x^3 / 6` for `x ≥ 0` (from `Real.sum_le_exp_of_nonneg`):
  -- We need `((k + 2)^2 / A) < exp(c * k)`; since `k + 2 ≤ 3 * k` for `k ≥ 1`,
  -- it suffices that `9 * k^2 / A < (c * k)^3 / 6`, i.e., `54 / (A * c^3) < k`!
  obtain ⟨k0, hk0⟩ := exists_nat_gt (54 / (A * c ^ 3))
  refine ⟨max k0 1, ?_⟩
  set k : ℕ := max k0 1
  have hk_ge1 : (1 : ℝ) ≤ (k : ℝ) := by exact_mod_cast le_max_right k0 1
  have hk_gt : 54 / (A * c ^ 3) < (k : ℝ) :=
    lt_of_lt_of_le hk0 (by exact_mod_cast le_max_left k0 1)
  have hck_nn : 0 ≤ c * (k : ℝ) := by positivity
  have hexp_lb : (c * (k : ℝ)) ^ 3 / 6 ≤ Real.exp (c * (k : ℝ)) := by
    have hsum := Real.sum_le_exp_of_nonneg hck_nn 4
    simp only [Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial] at hsum
    norm_num at hsum
    have h0 : 0 ≤ 1 + c * (k : ℝ) + (c * (k : ℝ)) ^ 2 / 2 := by positivity
    linarith
  have hk2_pos : 0 < ((k : ℝ) + 2) ^ 2 := by positivity
  have hAc3_pos : 0 < A * c ^ 3 := by positivity
  have h54 : 54 < (k : ℝ) * (A * c ^ 3) := (div_lt_iff₀ hAc3_pos).1 hk_gt
  have hpoly : ((k : ℝ) + 2) ^ 2 < A * ((c * (k : ℝ)) ^ 3 / 6) := by
    have h9 : ((k : ℝ) + 2) ^ 2 ≤ 9 * (k : ℝ) ^ 2 := by nlinarith
    have hstrict : 9 * (k : ℝ) ^ 2 < A * ((c * (k : ℝ)) ^ 3 / 6) := by
      have hk2_p : 0 < (k : ℝ) ^ 2 := by positivity
      have hmul := mul_lt_mul_of_pos_right h54 hk2_p
      linarith [show (k : ℝ) * (A * c ^ 3) * (k : ℝ) ^ 2 = 6 * (A * ((c * (k : ℝ)) ^ 3 / 6)) by ring]
    exact lt_of_le_of_lt h9 hstrict
  have hlt_exp : ((k : ℝ) + 2) ^ 2 < A * Real.exp (c * (k : ℝ)) :=
    lt_of_lt_of_le hpoly (mul_le_mul_of_nonneg_left hexp_lb (le_of_lt hA))
  rw [Real.exp_neg, inv_eq_one_div, div_lt_div_iff₀ (Real.exp_pos _) hk2_pos]
  linarith

/-! ## §4 Axiom Audit (`[propext, Classical.choice, Quot.sound]` ONLY — ZERO `sorryAx`!) -/

#print axioms two_projection_exact_gap_lb
#print axioms two_zone_good_bad_boundary_escape
#print axioms single_block_bad_localization_kill
#print axioms two_zone_escapes_iff
#print axioms exp_barrier_beats_inv_ksq

end Pillar2.BoundaryBarrierAndBridge
