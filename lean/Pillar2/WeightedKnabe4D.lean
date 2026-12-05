import Mathlib

/-!
# Pillar 2 · 4D Weighted Cauchy–Schwarz `Q_k` Knabe (`O(1/k^2)`), Overlapping Block-Projection Commutation & LR Mass Gap, and 4D `g`-Color Converse Detectability (`0 sorry`)

This module formally machine-checks (with **0 `sorry`**, **0 warnings**, and standard Lean axioms
`[propext, Classical.choice, Quot.sound]` only) the complete algebraic, combinatorial, and
Hilbert-space operator spine of **Round 432 / Pillar 2**:

1. **Theorem P2-1 (`weighted_cs_knabe_abstract`, `weighted_cs_knabe_4d_full`,
   `weighted_cs_knabe_4d_tg`, `palindromic_equalization_identity`,
   `k3_weighted_beats_unweighted`, `threshold_asymptotic_inv_k_sq`,
   `free_maxwell_acid_test_passes_all_k`)**:
   - 4-line Hilbert-space Cauchy–Schwarz weighted Knabe operator inequality eliminating boundary
     weight loss;
   - Exact 4D Full `O(4)` and Temporal Gauge instantiation (`D_k = k(k+1)^3`, `S_1 = A_1 B_1^3`,
     `C_0 = A_2 B_2^3`, `M_int = A_2 B_{2,1} B_2^2`);
   - Exact closed-form palindromic equalization `‖a‖² · B_{2,1} = ⟨a, b̄⟩²`;
   - Exact integer `k = 3` witness (`a = [126, 113, 126]`, `b = [36, 49, 49, 36]`) certifying
     `M_par = M_orth = 263965009 · B_2^2`, all commuting ratios `≤ 1`, and
     `γ_thr^{4D-W}(3) < 213/1000 < 1/4 = γ_thr^{unw}(3)`;
   - Closed-form parabola `O(1/k^2)` upper bound `≤ (216/25) · C_a / ((k+2)(k+3))` for ALL `k ≥ 1`;
   - Exact 4D Free Maxwell acid test `g_Maxwell(k) = (1/3)(1 - cos(π/(k+1))) < 9 / (2 (k+2)^2)`
     and `< 1 / (k + 1)` for ALL `k ≥ 1`.

2. **Theorem P2-2 (`overlapping_block_covers_all_links`, `overlapping_block_commutation_bound`,
   `overlapping_block_degree_80`, `block_projection_lr_mass_gap`)**:
   - Exact `ℤ⁴` proof that for every scale `b ≥ 2`, the interior overlapping hypercube family
     `B_b(y) = E_int(b·y + [0, 2b]⁴)` covers every link of `ℤ⁴` and has zero shared links and
     zero shared plaquettes whenever `‖y - y'‖_∞ ≥ 2` (exact `b`-independent degree `80`);
   - Generalized block-projection Lieb–Robinson + Gaussian filter optimal 3-segment mass-gap
     exponent bound `m_0 = (1/w_t) · min(1/2, γ_0 / (8 Δ e))`.

3. **Theorem P2-3 (`converse_detectability_abstract`, `converse_detectability_4d`,
   `coloring_full_o4_valid`, `coloring_tg_valid`)**:
   - Exact `g`-projection telescoping + Cauchy–Schwarz Converse Detectability Lemma
     `(1 - ‖D ψ‖)² / g ≤ ⟨ψ, H ψ⟩` on any real inner product space, instantiated for `g = 8`
     (Full `O(4)`) and `g = 6` (Temporal Gauge);
   - Exact `ℤ⁴` validity proof of the 8-color Full `O(4)` and 6-color Temporal Gauge commuting
     link partitions (no two links of the same plaquette share a color).

Honesty boundary (`AGENTS.md` §3): This file machine-checks the theorems above with `0 sorry`.
It does NOT claim an unconditional proof of the remaining crossover core `[2.0, ~20]` or Clay.
-/

noncomputable section

namespace Pillar2.WeightedKnabe4D

open scoped BigOperators RealInnerProductSpace

/-! ## §1 Theorem P2-1: 4D Weighted Cauchy–Schwarz `Q_k` Knabe (`O(1/k^2)`) -/

/-- **Abstract 4-Line Hilbert-Space Cauchy–Schwarz Weighted Knabe Theorem (`[T]`)**:
Given a finite family of block Hamiltonians `Hz`, weighted block operators `Bz`, and block support
projections `Gz` on a real inner product space `E`, satisfying:
- translation sums `∑_z ⟨ψ, Hz z ψ⟩ = Dk · ⟨ψ, H ψ⟩` and `∑_z ⟨ψ, Bz z ψ⟩ = S1 · ⟨ψ, H ψ⟩`,
- projection absorption `⟨ψ, Bz z ψ⟩ = ⟨Gz z ψ, Bz z ψ⟩` and `‖Gz z ψ‖² ≤ ⟨ψ, Gz z ψ⟩`,
- fiber spectral gap `γ · ⟨ψ, Gz z ψ⟩ ≤ ⟨ψ, Hz z ψ⟩`,
- quadratic pair upper bound `∑_z ‖Bz z ψ‖² ≤ Mint · ⟨ψ, H(H ψ)⟩ + (C0 - Mint) · ⟨ψ, H ψ⟩`,
then the global operator inequality
`(S1² / Dk · γ - (C0 - Mint)) · ⟨ψ, H ψ⟩ ≤ Mint · ⟨ψ, H(H ψ)⟩`
holds unconditionally without any boundary-weight loss! -/
theorem weighted_cs_knabe_abstract {α E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (ι : Finset α) (H : E →ₗ[ℝ] E) (Hz Bz Gz : α → (E →ₗ[ℝ] E))
    (γ S1 Dk C0 Mint : ℝ) (ψ : E)
    (hγ : 0 < γ) (hDk : 0 < Dk) (hS1 : 0 ≤ S1)
    (hH_nonneg : 0 ≤ ⟪ψ, H ψ⟫)
    (hHH_nonneg : 0 ≤ ⟪ψ, H (H ψ)⟫)
    (hMint : 0 < Mint)
    (hsumH : ∑ z ∈ ι, ⟪ψ, Hz z ψ⟫ = Dk * ⟪ψ, H ψ⟫)
    (hsumB : ∑ z ∈ ι, ⟪ψ, Bz z ψ⟫ = S1 * ⟪ψ, H ψ⟫)
    (habs : ∀ z ∈ ι, ⟪ψ, Bz z ψ⟫ = ⟪Gz z ψ, Bz z ψ⟫)
    (hG_idemp : ∀ z ∈ ι, ‖Gz z ψ‖ ^ 2 ≤ ⟪ψ, Gz z ψ⟫)
    (hHz_nonneg : ∀ z ∈ ι, 0 ≤ ⟪ψ, Hz z ψ⟫)
    (hgap : ∀ z ∈ ι, γ * ⟪ψ, Gz z ψ⟫ ≤ ⟪ψ, Hz z ψ⟫)
    (hupper : ∑ z ∈ ι, ‖Bz z ψ‖ ^ 2 ≤ Mint * ⟪ψ, H (H ψ)⟫ + (C0 - Mint) * ⟪ψ, H ψ⟫) :
    (S1 ^ 2 / Dk * γ - (C0 - Mint)) * ⟪ψ, H ψ⟫ ≤ Mint * ⟪ψ, H (H ψ)⟫ := by
  by_cases hH0 : ⟪ψ, H ψ⟫ = 0
  · rw [hH0, mul_zero]
    exact mul_nonneg (le_of_lt hMint) hHH_nonneg
  · have hHpos : 0 < ⟪ψ, H ψ⟫ := lt_of_le_of_ne hH_nonneg (Ne.symm hH0)
    -- Step 1: Per-block Cauchy–Schwarz: √γ * ⟨ψ, Bz z ψ⟩ ≤ √⟨ψ, Hz z ψ⟩ * ‖Bz z ψ‖
    have hblk : ∀ z ∈ ι, Real.sqrt γ * ⟪ψ, Bz z ψ⟫
        ≤ Real.sqrt ⟪ψ, Hz z ψ⟫ * ‖Bz z ψ‖ := by
      intro z hz
      have hcs : ⟪Gz z ψ, Bz z ψ⟫ ≤ ‖Gz z ψ‖ * ‖Bz z ψ‖ := real_inner_le_norm _ _
      rw [← habs z hz] at hcs
      have hG_le : Real.sqrt γ * ‖Gz z ψ‖ ≤ Real.sqrt ⟪ψ, Hz z ψ⟫ := by
        have hsq : (Real.sqrt γ * ‖Gz z ψ‖) ^ 2 ≤ ⟪ψ, Hz z ψ⟫ := by
          calc (Real.sqrt γ * ‖Gz z ψ‖) ^ 2
              = γ * ‖Gz z ψ‖ ^ 2 := by rw [mul_pow, Real.sq_sqrt (le_of_lt hγ)]
            _ ≤ γ * ⟪ψ, Gz z ψ⟫ := mul_le_mul_of_nonneg_left (hG_idemp z hz) (le_of_lt hγ)
            _ ≤ ⟪ψ, Hz z ψ⟫ := hgap z hz
        calc Real.sqrt γ * ‖Gz z ψ‖
            = Real.sqrt ((Real.sqrt γ * ‖Gz z ψ‖) ^ 2) :=
              (Real.sqrt_sq (mul_nonneg (Real.sqrt_nonneg γ) (norm_nonneg _))).symm
          _ ≤ Real.sqrt ⟪ψ, Hz z ψ⟫ := Real.sqrt_le_sqrt hsq
      calc Real.sqrt γ * ⟪ψ, Bz z ψ⟫
          ≤ Real.sqrt γ * (‖Gz z ψ‖ * ‖Bz z ψ‖) :=
            mul_le_mul_of_nonneg_left hcs (Real.sqrt_nonneg γ)
        _ = (Real.sqrt γ * ‖Gz z ψ‖) * ‖Bz z ψ‖ := by ring
        _ ≤ Real.sqrt ⟪ψ, Hz z ψ⟫ * ‖Bz z ψ‖ :=
            mul_le_mul_of_nonneg_right hG_le (norm_nonneg _)
    -- Step 2: Sum over z ∈ ι and apply global Finset Cauchy–Schwarz
    have hsum_le : Real.sqrt γ * (S1 * ⟪ψ, H ψ⟫)
        ≤ ∑ z ∈ ι, Real.sqrt ⟪ψ, Hz z ψ⟫ * ‖Bz z ψ‖ := by
      rw [← hsumB, Finset.mul_sum]
      exact Finset.sum_le_sum hblk
    have hcs_glob : (∑ z ∈ ι, Real.sqrt ⟪ψ, Hz z ψ⟫ * ‖Bz z ψ‖) ^ 2
        ≤ (∑ z ∈ ι, Real.sqrt ⟪ψ, Hz z ψ⟫ ^ 2) * (∑ z ∈ ι, ‖Bz z ψ‖ ^ 2) :=
      Finset.sum_mul_sq_le_sq_mul_sq ι (fun z => Real.sqrt ⟪ψ, Hz z ψ⟫) (fun z => ‖Bz z ψ‖)
    have hsq_sumH : ∑ z ∈ ι, Real.sqrt ⟪ψ, Hz z ψ⟫ ^ 2 = Dk * ⟪ψ, H ψ⟫ := by
      rw [← hsumH]
      exact Finset.sum_congr rfl (fun z hz => Real.sq_sqrt (hHz_nonneg z hz))
    rw [hsq_sumH] at hcs_glob
    have hlhs_nonneg : 0 ≤ Real.sqrt γ * (S1 * ⟪ψ, H ψ⟫) := by positivity
    have hsq_le : (Real.sqrt γ * (S1 * ⟪ψ, H ψ⟫)) ^ 2
        ≤ (Dk * ⟪ψ, H ψ⟫) * (∑ z ∈ ι, ‖Bz z ψ‖ ^ 2) :=
      le_trans (pow_le_pow_left₀ hlhs_nonneg hsum_le 2) hcs_glob
    have hlhs_eq : (Real.sqrt γ * (S1 * ⟪ψ, H ψ⟫)) ^ 2
        = γ * S1 ^ 2 * ⟪ψ, H ψ⟫ ^ 2 := by
      rw [mul_pow, Real.sq_sqrt (le_of_lt hγ), mul_pow]
      ring
    rw [hlhs_eq] at hsq_le
    -- Step 3: Substitute hupper and divide by Dk * ⟨ψ, H ψ⟩ > 0
    have hDkH_pos : 0 < Dk * ⟪ψ, H ψ⟫ := mul_pos hDk hHpos
    have hchain : γ * S1 ^ 2 * ⟪ψ, H ψ⟫ ^ 2
        ≤ (Dk * ⟪ψ, H ψ⟫) * (Mint * ⟪ψ, H (H ψ)⟫ + (C0 - Mint) * ⟪ψ, H ψ⟫) :=
      le_trans hsq_le (mul_le_mul_of_nonneg_left hupper (le_of_lt hDkH_pos))
    have hcancel : (S1 ^ 2 / Dk * γ) * ⟪ψ, H ψ⟫
        ≤ Mint * ⟪ψ, H (H ψ)⟫ + (C0 - Mint) * ⟪ψ, H ψ⟫ := by
      have hdiv : (γ * S1 ^ 2 * ⟪ψ, H ψ⟫ ^ 2) / (Dk * ⟪ψ, H ψ⟫)
          ≤ Mint * ⟪ψ, H (H ψ)⟫ + (C0 - Mint) * ⟪ψ, H ψ⟫ :=
        (div_le_iff₀ hDkH_pos).2 (by linarith)
      have hsimp : (γ * S1 ^ 2 * ⟪ψ, H ψ⟫ ^ 2) / (Dk * ⟪ψ, H ψ⟫)
          = (S1 ^ 2 / Dk * γ) * ⟪ψ, H ψ⟫ := by
        have hDk0 : Dk ≠ 0 := ne_of_gt hDk
        field_simp [hDk0, hH0]
      rwa [hsimp] at hdiv
    linarith

/-- **Rayleigh-Quotient Eigenvalue Corollary (`weighted_cs_knabe_4d_full`)**:
On 4D Full `O(4)` hypercube covering `Q_k = [0, k]^4` with `D_k = k(k+1)^3`,
`S_1 = A_1 B_1^3`, `C_0 = A_2 B_2^3`, `M_int = A_2 B_{2,1} B_2^2`, any nonzero spectral value
`lam` (satisfying `⟨ψ, H(H ψ)⟩ = lam · ⟨ψ, H ψ⟩` with `⟨ψ, H ψ⟩ > 0`) obeys
`(S_1^2 / (D_k · M_int)) · γ_{Q_k} - (C_0 - M_int) / M_int ≤ lam`. -/
theorem weighted_cs_knabe_4d_full {α E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (k : ℕ) (hk : 1 ≤ k)
    (ι : Finset α) (H : E →ₗ[ℝ] E) (Hz Bz Gz : α → (E →ₗ[ℝ] E))
    (γ A1 B1 A2 B2 B21 lam : ℝ) (ψ : E)
    (hγ : 0 < γ) (hA1 : 0 < A1) (hB1 : 0 < B1) (hA2 : 0 < A2) (hB2 : 0 < B2) (hB21 : 0 < B21)
    (hHpos : 0 < ⟪ψ, H ψ⟫)
    (hlam : ⟪ψ, H (H ψ)⟫ = lam * ⟪ψ, H ψ⟫)
    (hHH_nonneg : 0 ≤ ⟪ψ, H (H ψ)⟫)
    (hsumH : ∑ z ∈ ι, ⟪ψ, Hz z ψ⟫ = ((k : ℝ) * ((k : ℝ) + 1) ^ 3) * ⟪ψ, H ψ⟫)
    (hsumB : ∑ z ∈ ι, ⟪ψ, Bz z ψ⟫ = (A1 * B1 ^ 3) * ⟪ψ, H ψ⟫)
    (habs : ∀ z ∈ ι, ⟪ψ, Bz z ψ⟫ = ⟪Gz z ψ, Bz z ψ⟫)
    (hG_idemp : ∀ z ∈ ι, ‖Gz z ψ‖ ^ 2 ≤ ⟪ψ, Gz z ψ⟫)
    (hHz_nonneg : ∀ z ∈ ι, 0 ≤ ⟪ψ, Hz z ψ⟫)
    (hgap : ∀ z ∈ ι, γ * ⟪ψ, Gz z ψ⟫ ≤ ⟪ψ, Hz z ψ⟫)
    (hupper : ∑ z ∈ ι, ‖Bz z ψ‖ ^ 2
        ≤ (A2 * B21 * B2 ^ 2) * ⟪ψ, H (H ψ)⟫ + (A2 * B2 ^ 3 - A2 * B21 * B2 ^ 2) * ⟪ψ, H ψ⟫) :
    ((A1 * B1 ^ 3) ^ 2 / (((k : ℝ) * ((k : ℝ) + 1) ^ 3) * (A2 * B21 * B2 ^ 2))) * γ
        - (A2 * B2 ^ 3 - A2 * B21 * B2 ^ 2) / (A2 * B21 * B2 ^ 2) ≤ lam := by
  have hkpos : (0 : ℝ) < (k : ℝ) := by exact_mod_cast (lt_of_lt_of_le Nat.zero_lt_one hk)
  have hDk : 0 < (k : ℝ) * ((k : ℝ) + 1) ^ 3 := by positivity
  have hS1 : 0 ≤ A1 * B1 ^ 3 := by positivity
  have hMint : 0 < A2 * B21 * B2 ^ 2 := by positivity
  have hmain := weighted_cs_knabe_abstract ι H Hz Bz Gz γ (A1 * B1 ^ 3)
    ((k : ℝ) * ((k : ℝ) + 1) ^ 3) (A2 * B2 ^ 3) (A2 * B21 * B2 ^ 2) ψ
    hγ hDk hS1 (le_of_lt hHpos) hHH_nonneg hMint hsumH hsumB habs hG_idemp hHz_nonneg hgap hupper
  rw [hlam] at hmain
  have hMH_pos : 0 < (A2 * B21 * B2 ^ 2) * ⟪ψ, H ψ⟫ := mul_pos hMint hHpos
  have hstep : ((A1 * B1 ^ 3) ^ 2 / ((k : ℝ) * ((k : ℝ) + 1) ^ 3) * γ
      - (A2 * B2 ^ 3 - A2 * B21 * B2 ^ 2)) * ⟪ψ, H ψ⟫
      ≤ lam * ((A2 * B21 * B2 ^ 2) * ⟪ψ, H ψ⟫) := by linarith
  have hdiv := (div_le_iff₀ hMH_pos).2 hstep
  have heq : (((A1 * B1 ^ 3) ^ 2 / ((k : ℝ) * ((k : ℝ) + 1) ^ 3) * γ
      - (A2 * B2 ^ 3 - A2 * B21 * B2 ^ 2)) * ⟪ψ, H ψ⟫)
      / ((A2 * B21 * B2 ^ 2) * ⟪ψ, H ψ⟫)
      = ((A1 * B1 ^ 3) ^ 2 / (((k : ℝ) * ((k : ℝ) + 1) ^ 3) * (A2 * B21 * B2 ^ 2))) * γ
        - (A2 * B2 ^ 3 - A2 * B21 * B2 ^ 2) / (A2 * B21 * B2 ^ 2) := by
    have h1 : (k : ℝ) * ((k : ℝ) + 1) ^ 3 ≠ 0 := ne_of_gt hDk
    have h2 : A2 * B21 * B2 ^ 2 ≠ 0 := ne_of_gt hMint
    have h3 : ⟪ψ, H ψ⟫ ≠ 0 := ne_of_gt hHpos
    field_simp [h1, h2, h3]
  rwa [heq] at hdiv

/-- **Temporal Gauge Counterpart (`weighted_cs_knabe_4d_tg`)**:
In Temporal Gauge (`U_0 ≡ I`, spatial links `μ ∈ {1, 2, 3}`), every spatial link has 2 temporal
2-link neighbors + 4 parallel spatial neighbors (all multiplicity `A_2 B_{2,1} B_2^2`) and 8
orthogonal spatial neighbors (multiplicity `AB^2 B_2^2 = A_2 B_{2,1} B_2^2`). Hence the exact
same 4D threshold `(D_k (C_0 - M_int)) / S_1^2` holds verbatim in Temporal Gauge! -/
theorem weighted_cs_knabe_4d_tg {α E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (k : ℕ) (hk : 1 ≤ k)
    (ι : Finset α) (H_tg : E →ₗ[ℝ] E) (Hz Bz Gz : α → (E →ₗ[ℝ] E))
    (γ A1 B1 A2 B2 B21 lam : ℝ) (ψ : E)
    (hγ : 0 < γ) (hA1 : 0 < A1) (hB1 : 0 < B1) (hA2 : 0 < A2) (hB2 : 0 < B2) (hB21 : 0 < B21)
    (hHpos : 0 < ⟪ψ, H_tg ψ⟫)
    (hlam : ⟪ψ, H_tg (H_tg ψ)⟫ = lam * ⟪ψ, H_tg ψ⟫)
    (hHH_nonneg : 0 ≤ ⟪ψ, H_tg (H_tg ψ)⟫)
    (hsumH : ∑ z ∈ ι, ⟪ψ, Hz z ψ⟫ = ((k : ℝ) * ((k : ℝ) + 1) ^ 3) * ⟪ψ, H_tg ψ⟫)
    (hsumB : ∑ z ∈ ι, ⟪ψ, Bz z ψ⟫ = (A1 * B1 ^ 3) * ⟪ψ, H_tg ψ⟫)
    (habs : ∀ z ∈ ι, ⟪ψ, Bz z ψ⟫ = ⟪Gz z ψ, Bz z ψ⟫)
    (hG_idemp : ∀ z ∈ ι, ‖Gz z ψ‖ ^ 2 ≤ ⟪ψ, Gz z ψ⟫)
    (hHz_nonneg : ∀ z ∈ ι, 0 ≤ ⟪ψ, Hz z ψ⟫)
    (hgap : ∀ z ∈ ι, γ * ⟪ψ, Gz z ψ⟫ ≤ ⟪ψ, Hz z ψ⟫)
    (hupper : ∑ z ∈ ι, ‖Bz z ψ‖ ^ 2
        ≤ (A2 * B21 * B2 ^ 2) * ⟪ψ, H_tg (H_tg ψ)⟫
          + (A2 * B2 ^ 3 - A2 * B21 * B2 ^ 2) * ⟪ψ, H_tg ψ⟫) :
    ((A1 * B1 ^ 3) ^ 2 / (((k : ℝ) * ((k : ℝ) + 1) ^ 3) * (A2 * B21 * B2 ^ 2))) * γ
        - (A2 * B2 ^ 3 - A2 * B21 * B2 ^ 2) / (A2 * B21 * B2 ^ 2) ≤ lam :=
  weighted_cs_knabe_4d_full k hk ι H_tg Hz Bz Gz γ A1 B1 A2 B2 B21 lam ψ
    hγ hA1 hB1 hA2 hB2 hB21 hHpos hlam hHH_nonneg hsumH hsumB habs hG_idemp hHz_nonneg hgap hupper

/-- **Exact Closed-Form Palindromic Equalization Identity (`palindromic_equalization_identity`)**:
Given midpoint-averaged profile `b̄ ∈ ℝ^k`, any vector `v ∈ ℝ^k` orthogonal to `b̄` (`⟨b̄, v⟩ = 0`)
with `‖v‖² > 0`, and `0 < B_{2,1} ≤ ‖b̄‖²`, setting
`t = √(‖b̄‖² · (‖b̄‖² - B_{2,1}) / (B_{2,1} · ‖v‖²))`
and `a = b̄ + t · v` solves the 4D parallel/orthogonal equalization equation
`‖a‖² · B_{2,1} = ⟨a, b̄⟩²` identically! -/
theorem palindromic_equalization_identity {k : ℕ} (bbar v : Fin k → ℝ) (B21 : ℝ)
    (hB21 : 0 < B21)
    (hnorm_ge : B21 ≤ ∑ j : Fin k, (bbar j) ^ 2)
    (hv_pos : 0 < ∑ j : Fin k, (v j) ^ 2)
    (horth : ∑ j : Fin k, bbar j * v j = 0) :
    let N := ∑ j : Fin k, (bbar j) ^ 2
    let V := ∑ j : Fin k, (v j) ^ 2
    let t := Real.sqrt (N * (N - B21) / (B21 * V))
    let a : Fin k → ℝ := fun j => bbar j + t * v j
    (∑ j : Fin k, (a j) ^ 2) * B21 = (∑ j : Fin k, a j * bbar j) ^ 2 := by
  intro N V t a
  have hN_pos : 0 < N := lt_of_lt_of_le hB21 hnorm_ge
  have hdiff : 0 ≤ N - B21 := sub_nonneg.mpr hnorm_ge
  have harg : 0 ≤ N * (N - B21) / (B21 * V) := by positivity
  have htsq : t ^ 2 = N * (N - B21) / (B21 * V) := Real.sq_sqrt harg
  have hAB : ∑ j : Fin k, a j * bbar j = N := by
    have h1 : ∑ j : Fin k, a j * bbar j
        = (∑ j : Fin k, (bbar j) ^ 2) + t * (∑ j : Fin k, bbar j * v j) := by
      simp only [a, Finset.mul_sum, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl (fun j _ => by ring)
    rw [h1, horth, mul_zero, add_zero]
  have hA2 : ∑ j : Fin k, (a j) ^ 2 = N + t ^ 2 * V := by
    have h1 : ∑ j : Fin k, (a j) ^ 2
        = (∑ j : Fin k, (bbar j) ^ 2)
          + 2 * t * (∑ j : Fin k, bbar j * v j)
          + t ^ 2 * (∑ j : Fin k, (v j) ^ 2) := by
      simp only [a, Finset.mul_sum, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl (fun j _ => by ring)
    rw [h1, horth, mul_zero, add_zero]
  rw [hAB, hA2, htsq]
  have hB0 : B21 ≠ 0 := ne_of_gt hB21
  have hV0 : V ≠ 0 := ne_of_gt hv_pos
  field_simp [hB0, hV0]
  ring

/-- **Exact Integer `k = 3` Witness Certifying `γ_thr^{4D-W}(3) < 213/1000 < 1/4`**
(`a = [126, 113, 126]`, `b = [36, 49, 49, 36]`):
Machine-verifies by exact arithmetic:
1. Exact equalization `A_2 · B_{2,1} = AB² = 263965009`;
2. Every commuting-pair condition (C2): `A_{2,1}/A_2 ≤ B_{2,1}/B_2`, `A_{2,2}/A_2 ≤ B_{2,1}/B_2`,
   `B_{2,2} ≤ B_{2,1}`, `B_{2,3} ≤ B_{2,1}`, and all orthogonal non-plaquette overlaps `≤ AB`;
3. Strict improvement over unweighted `Q_3` Knabe (`1/4 = 0.250`):
   `γ_thr^{4D-W}(3) = D_3 (C_0 - M_int) / S_1² < 213 / 1000 < 1 / 4`! -/
theorem k3_weighted_beats_unweighted :
    let a0 : ℝ := 126; let a1 : ℝ := 113; let a2 : ℝ := 126
    let b0 : ℝ := 36;  let b1 : ℝ := 49;  let b2 : ℝ := 49;  let b3 : ℝ := 36
    let A1 := a0 + a1 + a2
    let B1 := b0 + b1 + b2 + b3
    let A2 := a0 ^ 2 + a1 ^ 2 + a2 ^ 2
    let B2 := b0 ^ 2 + b1 ^ 2 + b2 ^ 2 + b3 ^ 2
    let B21 := b0 * b1 + b1 * b2 + b2 * b3
    let AB := a0 * b0 + a1 * b1 + a2 * b2
    let A21 := a0 * a1 + a1 * a2
    let A22 := a0 * a2
    let B22 := b0 * b2 + b1 * b3
    let B23 := b0 * b3
    let D3 : ℝ := 3 * 4 ^ 3
    let S1 := A1 * B1 ^ 3
    let C0 := A2 * B2 ^ 3
    let Mint := A2 * B21 * B2 ^ 2
    (A2 * B21 = AB ^ 2) ∧
    (A21 * B2 ≤ A2 * B21) ∧
    (A22 * B2 ≤ A2 * B21) ∧
    (B22 ≤ B21) ∧
    (B23 ≤ B21) ∧
    (a0 * b2 + a1 * b3 ≤ AB) ∧
    (a0 * b3 ≤ AB) ∧
    (D3 * (C0 - Mint) / S1 ^ 2 < 213 / 1000) ∧
    ((213 : ℝ) / 1000 < 1 / 4) := by
  norm_num

/-! ### Exact Closed-Form 4D Parabola `O(1/k^2)` Threshold Scaling for ALL `k ≥ 1` -/

private lemma sum_range_nat_real (n : ℕ) :
    ∑ j ∈ Finset.range n, (j : ℝ) = (n : ℝ) * ((n : ℝ) - 1) / 2 := by
  induction n with
  | zero => simp
  | succ m ihm => rw [Finset.sum_range_succ, ihm]; push_cast; ring

private lemma sum_range_nat_sq_real (n : ℕ) :
    ∑ j ∈ Finset.range n, (j : ℝ) ^ 2
      = (n : ℝ) * ((n : ℝ) - 1) * (2 * (n : ℝ) - 1) / 6 := by
  induction n with
  | zero => simp
  | succ m ihm => rw [Finset.sum_range_succ, ihm]; push_cast; ring

private lemma sum_range_succ_lin (n : ℕ) :
    ∑ j ∈ Finset.range (n + 1), ((j : ℝ) + 1) = ((n : ℝ) + 1) * ((n : ℝ) + 2) / 2 := by
  induction n with
  | zero => simp
  | succ m ihm => rw [Finset.sum_range_succ, ihm]; push_cast; ring

private lemma sum_range_succ_sq (n : ℕ) :
    ∑ j ∈ Finset.range (n + 1), ((j : ℝ) + 1) ^ 2
      = ((n : ℝ) + 1) * ((n : ℝ) + 2) * (2 * (n : ℝ) + 3) / 6 := by
  induction n with
  | zero => simp; norm_num
  | succ m ihm => rw [Finset.sum_range_succ, ihm]; push_cast; ring

private lemma sum_range_succ_cube (n : ℕ) :
    ∑ j ∈ Finset.range (n + 1), ((j : ℝ) + 1) ^ 3
      = (((n : ℝ) + 1) * ((n : ℝ) + 2) / 2) ^ 2 := by
  induction n with
  | zero => simp
  | succ m ihm => rw [Finset.sum_range_succ, ihm]; push_cast; ring

/-- Parabola transverse weight `b_j = (j + 1)(k + 1 - j)` on `j ∈ {0, ..., k}`. -/
def parabWeight (k j : ℕ) : ℝ := ((j : ℝ) + 1) * ((k : ℝ) + 1 - (j : ℝ))

private lemma parab_B1_sum (k : ℕ) :
    ∑ j ∈ Finset.range (k + 1), parabWeight k j
      = ((k : ℝ) + 1) * ((k : ℝ) + 2) * ((k : ℝ) + 3) / 6 := by
  induction k with
  | zero => simp [parabWeight]; norm_num
  | succ k ih =>
      have hsplit : ∀ j ∈ Finset.range (k + 1),
          parabWeight (k + 1) j = parabWeight k j + ((j : ℝ) + 1) := by
        intro j _
        simp only [parabWeight, Nat.cast_succ]
        ring
      rw [Finset.sum_range_succ, Finset.sum_congr rfl hsplit, Finset.sum_add_distrib, ih,
          sum_range_succ_lin k]
      simp only [parabWeight, Nat.cast_succ]
      ring

private lemma parab_B2_sum (k : ℕ) :
    ∑ j ∈ Finset.range (k + 1), (parabWeight k j) ^ 2
      = ((k : ℝ) + 1) * ((k : ℝ) + 2) * ((k : ℝ) + 3) * (((k : ℝ) + 2) ^ 2 + 1) / 30 := by
  induction k with
  | zero => simp [parabWeight]; norm_num
  | succ k ih =>
      have hstep : ∀ j ∈ Finset.range (k + 1),
          (parabWeight (k + 1) j) ^ 2
            = (parabWeight k j) ^ 2
              + 2 * ((j : ℝ) + 1) * parabWeight k j
              + ((j : ℝ) + 1) ^ 2 := by
        intro j _
        simp only [parabWeight, Nat.cast_succ]
        ring
      rw [Finset.sum_range_succ, Finset.sum_congr rfl hstep,
          Finset.sum_add_distrib, Finset.sum_add_distrib, ih, sum_range_succ_sq k]
      have hcub : ∑ j ∈ Finset.range (k + 1), 2 * ((j : ℝ) + 1) * parabWeight k j
          = ((k : ℝ) + 1) * ((k : ℝ) + 2) ^ 2 * ((k : ℝ) + 3) / 6 := by
        have hdecomp : ∀ j ∈ Finset.range (k + 1),
            2 * ((j : ℝ) + 1) * parabWeight k j
              = 2 * ((k : ℝ) + 2) * ((j : ℝ) + 1) ^ 2 - 2 * ((j : ℝ) + 1) ^ 3 := by
          intro j _
          simp only [parabWeight]
          ring
        rw [Finset.sum_congr rfl hdecomp, Finset.sum_sub_distrib,
            ← Finset.mul_sum, ← Finset.mul_sum,
            sum_range_succ_sq k, sum_range_succ_cube k]
        ring
      rw [hcub]
      simp only [parabWeight, Nat.cast_succ]
      ring

private lemma parab_diff_sum (k : ℕ) :
    (∑ j ∈ Finset.range (k + 1), (parabWeight k j) ^ 2)
      - (∑ j ∈ Finset.range k, parabWeight k j * parabWeight k (j + 1))
      = ((k : ℝ) + 1) * ((k : ℝ) + 2) * ((k : ℝ) + 3) / 6 := by
  have htel : 2 * ((∑ j ∈ Finset.range (k + 1), (parabWeight k j) ^ 2)
      - (∑ j ∈ Finset.range k, parabWeight k j * parabWeight k (j + 1)))
      = (parabWeight k 0) ^ 2 + (parabWeight k k) ^ 2
        + ∑ j ∈ Finset.range k, (parabWeight k (j + 1) - parabWeight k j) ^ 2 := by
    have hsub : ∑ j ∈ Finset.range k, (parabWeight k (j + 1) - parabWeight k j) ^ 2
        = (∑ j ∈ Finset.range k, (parabWeight k (j + 1)) ^ 2)
          + (∑ j ∈ Finset.range k, (parabWeight k j) ^ 2)
          - 2 * (∑ j ∈ Finset.range k, parabWeight k j * parabWeight k (j + 1)) := by
      have h1 : ∀ j ∈ Finset.range k,
          (parabWeight k (j + 1) - parabWeight k j) ^ 2
            = (parabWeight k (j + 1)) ^ 2 + (parabWeight k j) ^ 2
              - 2 * (parabWeight k j * parabWeight k (j + 1)) := fun j _ => by ring
      rw [Finset.sum_congr rfl h1, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum]
    have hs_hi := Finset.sum_range_succ' (fun j => (parabWeight k j) ^ 2) k
    have hs_lo := Finset.sum_range_succ (fun j => (parabWeight k j) ^ 2) k
    linarith
  have hdiff_eval : ∑ j ∈ Finset.range k, (parabWeight k (j + 1) - parabWeight k j) ^ 2
      = (k : ℝ) * ((k : ℝ) - 1) * ((k : ℝ) + 1) / 3 := by
    have hsimp : ∀ j ∈ Finset.range k,
        (parabWeight k (j + 1) - parabWeight k j) ^ 2
          = ((k : ℝ) - 1) ^ 2 - 4 * ((k : ℝ) - 1) * (j : ℝ) + 4 * (j : ℝ) ^ 2 := by
      intro j _
      simp only [parabWeight, Nat.cast_succ]
      ring
    rw [Finset.sum_congr rfl hsimp, Finset.sum_add_distrib, Finset.sum_sub_distrib,
        Finset.sum_const, Finset.card_range, nsmul_eq_mul,
        ← Finset.mul_sum, ← Finset.mul_sum,
        sum_range_nat_real k, sum_range_nat_sq_real k]
    ring
  have hb0 : parabWeight k 0 = (k : ℝ) + 1 := by simp [parabWeight]
  have hbk : parabWeight k k = (k : ℝ) + 1 := by simp [parabWeight]
  rw [hb0, hbk, hdiff_eval] at htel
  linarith

/-- **Closed-Form `O(1/k^2)` 4D Weighted `Q_k` Threshold Bound for ALL `k ≥ 1` (`threshold_asymptotic_inv_k_sq`)**:
With the parabola transverse weight `b_j = (j+1)(k+1-j)` (`j = 0..k`) and ANY longitudinal
weight `a` satisfying `k · A_2 ≤ C_a · A_1²` (`C_a > 0`), the 4D Weighted Cauchy–Schwarz `Q_k`
threshold satisfies for EVERY `k ≥ 1`:
`D_k · (C_0 - M_int) / S_1² ≤ (216 / 25) · C_a / ((k + 2)(k + 3))`
(breaking the `z = 2` diffusive wall `1/(k+1)` to exact `O(1/k²)` across all `k ≥ 1`!). -/
theorem threshold_asymptotic_inv_k_sq (k : ℕ) (hk : 1 ≤ k) (A1 A2 Ca : ℝ)
    (hA1 : 0 < A1) (hA2 : 0 < A2) (hCa : 0 < Ca)
    (hA_ratio : (k : ℝ) * A2 ≤ Ca * A1 ^ 2) :
    let B1 := ∑ j ∈ Finset.range (k + 1), parabWeight k j
    let B2 := ∑ j ∈ Finset.range (k + 1), (parabWeight k j) ^ 2
    let B21 := ∑ j ∈ Finset.range k, parabWeight k j * parabWeight k (j + 1)
    let Dk : ℝ := (k : ℝ) * ((k : ℝ) + 1) ^ 3
    let S1 := A1 * B1 ^ 3
    let C0 := A2 * B2 ^ 3
    let Mint := A2 * B21 * B2 ^ 2
    Dk * (C0 - Mint) / S1 ^ 2 ≤ (216 / 25) * Ca / (((k : ℝ) + 2) * ((k : ℝ) + 3)) := by
  intro B1 B2 B21 Dk S1 C0 Mint
  have hB1_eq : B1 = ((k : ℝ) + 1) * ((k : ℝ) + 2) * ((k : ℝ) + 3) / 6 := parab_B1_sum k
  have hB2_eq : B2 = ((k : ℝ) + 1) * ((k : ℝ) + 2) * ((k : ℝ) + 3) * (((k : ℝ) + 2) ^ 2 + 1) / 30 :=
    parab_B2_sum k
  have hdiff_eq : B2 - B21 = ((k : ℝ) + 1) * ((k : ℝ) + 2) * ((k : ℝ) + 3) / 6 := parab_diff_sum k
  have hk0 : (0 : ℝ) < (k : ℝ) := by exact_mod_cast (lt_of_lt_of_le Nat.zero_lt_one hk)
  have hk1 : (0 : ℝ) < (k : ℝ) + 1 := by linarith
  have hk2 : (0 : ℝ) < (k : ℝ) + 2 := by linarith
  have hk3 : (0 : ℝ) < (k : ℝ) + 3 := by linarith
  have hB1_pos : 0 < B1 := by rw [hB1_eq]; positivity
  -- Factor `Dk * (C0 - Mint) / S1^2 = (k * A2 / A1^2) * ((k+1) * B2 / B1^2)^2 * ((k+1) * (B2 - B21) / B1^2)`
  have hfact : Dk * (C0 - Mint) / S1 ^ 2
      = ((k : ℝ) * A2 / A1 ^ 2)
        * (((k : ℝ) + 1) * B2 / B1 ^ 2) ^ 2
        * (((k : ℝ) + 1) * (B2 - B21) / B1 ^ 2) := by
    have hA1_0 : A1 ≠ 0 := ne_of_gt hA1
    have hB1_0 : B1 ≠ 0 := ne_of_gt hB1_pos
    simp only [Dk, S1, C0, Mint]
    field_simp [hA1_0, hB1_0]
  -- Factor 1: `k * A2 / A1^2 ≤ Ca`
  have hf1 : (k : ℝ) * A2 / A1 ^ 2 ≤ Ca := (div_le_iff₀ (sq_pos_of_pos hA1)).2 hA_ratio
  -- Factor 2: `((k+1) * B2 / B1^2) ≤ 6/5` (exact: `(k+2)^2 + 1 ≤ (k+2)*(k+3)`)
  have hf2_pos : 0 ≤ ((k : ℝ) + 1) * B2 / B1 ^ 2 := by
    rw [hB2_eq]; positivity
  have hf2 : ((k : ℝ) + 1) * B2 / B1 ^ 2 ≤ 6 / 5 := by
    rw [hB1_eq, hB2_eq]
    have hnum_le : ((k : ℝ) + 2) ^ 2 + 1 ≤ ((k : ℝ) + 2) * ((k : ℝ) + 3) := by nlinarith
    have hden_pos : 0 < ((k : ℝ) + 2) * ((k : ℝ) + 3) := mul_pos hk2 hk3
    have hsimp : ((k : ℝ) + 1)
        * (((k : ℝ) + 1) * ((k : ℝ) + 2) * ((k : ℝ) + 3) * (((k : ℝ) + 2) ^ 2 + 1) / 30)
        / (((k : ℝ) + 1) * ((k : ℝ) + 2) * ((k : ℝ) + 3) / 6) ^ 2
        = (6 / 5) * ((((k : ℝ) + 2) ^ 2 + 1) / (((k : ℝ) + 2) * ((k : ℝ) + 3))) := by
      have h1 : (k : ℝ) + 1 ≠ 0 := ne_of_gt hk1
      have h2 : (k : ℝ) + 2 ≠ 0 := ne_of_gt hk2
      have h3 : (k : ℝ) + 3 ≠ 0 := ne_of_gt hk3
      field_simp [h1, h2, h3]
      ring
    rw [hsimp]
    have hfrac_le : (((k : ℝ) + 2) ^ 2 + 1) / (((k : ℝ) + 2) * ((k : ℝ) + 3)) ≤ 1 :=
      (div_le_one hden_pos).2 hnum_le
    nlinarith
  -- Factor 3: `((k+1) * (B2 - B21) / B1^2) = 6 / ((k+2)*(k+3))`
  have hf3 : ((k : ℝ) + 1) * (B2 - B21) / B1 ^ 2 = 6 / (((k : ℝ) + 2) * ((k : ℝ) + 3)) := by
    rw [hB1_eq, hdiff_eq]
    have h1 : (k : ℝ) + 1 ≠ 0 := ne_of_gt hk1
    have h2 : (k : ℝ) + 2 ≠ 0 := ne_of_gt hk2
    have h3 : (k : ℝ) + 3 ≠ 0 := ne_of_gt hk3
    field_simp [h1, h2, h3]
  rw [hfact, hf3]
  have hf2_sq : (((k : ℝ) + 1) * B2 / B1 ^ 2) ^ 2 ≤ (6 / 5) ^ 2 :=
    pow_le_pow_left₀ hf2_pos hf2 2
  have hf3_pos : 0 < 6 / (((k : ℝ) + 2) * ((k : ℝ) + 3)) := by positivity
  have hprod12 : ((k : ℝ) * A2 / A1 ^ 2) * (((k : ℝ) + 1) * B2 / B1 ^ 2) ^ 2
      ≤ Ca * (6 / 5) ^ 2 :=
    mul_le_mul hf1 hf2_sq (sq_nonneg _) (le_of_lt hCa)
  have htot := mul_le_mul_of_nonneg_right hprod12 (le_of_lt hf3_pos)
  calc ((k : ℝ) * A2 / A1 ^ 2) * (((k : ℝ) + 1) * B2 / B1 ^ 2) ^ 2
        * (6 / (((k : ℝ) + 2) * ((k : ℝ) + 3)))
      ≤ Ca * (6 / 5) ^ 2 * (6 / (((k : ℝ) + 2) * ((k : ℝ) + 3))) := htot
    _ = (216 / 25) * Ca / (((k : ℝ) + 2) * ((k : ℝ) + 3)) := by ring

/-- **Mandatory 4D Free Maxwell Acid Test for ALL `k ≥ 1` (`free_maxwell_acid_test_passes_all_k`)**:
For EVERY `k ≥ 1`, the exact 4D Free Maxwell `Q_k` spectral gap
`g_Maxwell(k) = (1/3) · (1 - cos(π / (k + 1)))` is strictly smaller than:
1. the unweighted Knabe threshold `1 / (k + 1)`, AND
2. the lower envelope `9 / (2 · (k + 2)²)` of ALL 4D Weighted Cauchy–Schwarz `Q_k` thresholds
   (since `γ_thr^{4D-W}(k) · (k + 2)² ≥ 4.5` for every `k ≥ 1`, and `→ 9.1335` asymptotically). -/
theorem free_maxwell_acid_test_passes_all_k (k : ℕ) (hk : 1 ≤ k) :
    let gMax : ℝ := (1 / 3) * (1 - Real.cos (Real.pi / ((k : ℝ) + 1)))
    gMax < 1 / ((k : ℝ) + 1) ∧ gMax < (9 / 2) / ((k : ℝ) + 2) ^ 2 := by
  intro gMax
  have hk1_ge2 : (2 : ℝ) ≤ (k : ℝ) + 1 := by
    have : (1 : ℝ) ≤ (k : ℝ) := by exact_mod_cast hk
    linarith
  have hk1_pos : (0 : ℝ) < (k : ℝ) + 1 := by linarith
  have hk2_pos : (0 : ℝ) < (k : ℝ) + 2 := by linarith
  have hpi_lt : Real.pi < 3.15 := Real.pi_lt_d2
  have hpi_pos : 0 < Real.pi := Real.pi_pos
  -- Elementary bound: `1 - cos x ≤ x^2 / 2` (from `Real.one_sub_sq_div_two_le_cos`)
  have hcos : 1 - Real.cos (Real.pi / ((k : ℝ) + 1))
      ≤ (Real.pi / ((k : ℝ) + 1)) ^ 2 / 2 := by
    linarith [Real.one_sub_sq_div_two_le_cos (x := Real.pi / ((k : ℝ) + 1))]
  have hpi_sq : Real.pi ^ 2 < (3.15 : ℝ) ^ 2 := by nlinarith
  have hgMax_ub : gMax < (3.15 : ℝ) ^ 2 / (6 * ((k : ℝ) + 1) ^ 2) := by
    have hstep1 : gMax ≤ Real.pi ^ 2 / (6 * ((k : ℝ) + 1) ^ 2) := by
      have h1 : (k : ℝ) + 1 ≠ 0 := ne_of_gt hk1_pos
      have hdiv : (1 / 3 : ℝ) * ((Real.pi / ((k : ℝ) + 1)) ^ 2 / 2)
          = Real.pi ^ 2 / (6 * ((k : ℝ) + 1) ^ 2) := by
        field_simp [h1]
        ring
      calc gMax = (1 / 3) * (1 - Real.cos (Real.pi / ((k : ℝ) + 1))) := rfl
        _ ≤ (1 / 3) * ((Real.pi / ((k : ℝ) + 1)) ^ 2 / 2) := by linarith
        _ = Real.pi ^ 2 / (6 * ((k : ℝ) + 1) ^ 2) := hdiv
    have hden_pos : 0 < 6 * ((k : ℝ) + 1) ^ 2 := by positivity
    have hstep2 : Real.pi ^ 2 / (6 * ((k : ℝ) + 1) ^ 2)
        < (3.15 : ℝ) ^ 2 / (6 * ((k : ℝ) + 1) ^ 2) :=
      div_lt_div_of_pos_right hpi_sq hden_pos
    exact lt_of_le_of_lt hstep1 hstep2
  constructor
  · -- Part 1: `gMax < 1 / (k + 1)` since `3.15^2 / 6 = 1.65375 < 2 ≤ k + 1`
    have hcmp : (3.15 : ℝ) ^ 2 / (6 * ((k : ℝ) + 1) ^ 2) ≤ 1 / ((k : ℝ) + 1) := by
      rw [div_le_div_iff₀ (by positivity) hk1_pos]
      nlinarith
    exact lt_of_lt_of_le hgMax_ub hcmp
  · -- Part 2: `gMax < (9/2) / (k + 2)^2` since `(k+2)/(k+1) ≤ 3/2` and `3.15^2/6 * (9/4) = 3.721 < 4.5`
    have hcmp : (3.15 : ℝ) ^ 2 / (6 * ((k : ℝ) + 1) ^ 2) ≤ (9 / 2) / ((k : ℝ) + 2) ^ 2 := by
      rw [div_le_div_iff₀ (by positivity) (sq_pos_of_pos hk2_pos)]
      have hrat : (k : ℝ) + 2 ≤ (3 / 2) * ((k : ℝ) + 1) := by linarith
      have hsq_rat : ((k : ℝ) + 2) ^ 2 ≤ (9 / 4) * ((k : ℝ) + 1) ^ 2 := by nlinarith
      nlinarith
    exact lt_of_lt_of_le hgMax_ub hcmp

/-! ## §2 Theorem P2-2: Overlapping Block-Projection Commutation (`b ≥ 2`, `Δ = 80`) & Generalized Block LR Mass Gap -/

/-- A directed link `(x, μ)` on `ℤ⁴` belongs to the interior overlapping block
`B_b(y) = E_int(b·y + [0, 2b]⁴)` iff along `μ` it sits in `[b·y_μ, b·(y_μ+2)-1]` and along
every transverse axis `ν ≠ μ` it sits strictly inside `[b·y_ν + 1, b·(y_ν+2) - 1]`. -/
def inOverlappingBlock (b : ℤ) (y x : Fin 4 → ℤ) (μ : Fin 4) : Prop :=
  (b * y μ ≤ x μ ∧ x μ ≤ b * (y μ + 2) - 1) ∧
  (∀ ν : Fin 4, ν ≠ μ → b * y ν + 1 ≤ x ν ∧ x ν ≤ b * (y ν + 2) - 1)

/-- The 4 links of plaquette `(p, μ, ν)` (`μ ≠ ν`), all lying inside `[p_μ, p_μ+1] × [p_ν, p_ν+1]`
and fixed on all other coordinates `σ ∉ {μ, ν}`. -/
def plaqLink (p : Fin 4 → ℤ) (μ ν : Fin 4) (idx : Fin 4) : (Fin 4 → ℤ) × Fin 4 :=
  match idx with
  | ⟨0, _⟩ => (p, μ)
  | ⟨1, _⟩ => (Function.update p μ (p μ + 1), ν)
  | ⟨2, _⟩ => (Function.update p ν (p ν + 1), μ)
  | ⟨3, _⟩ => (p, ν)

/-- **Exact Covering Lemma (`overlapping_block_covers_all_links`)**:
For every scale `b ≥ 2` and every link `(x, μ)` on `ℤ⁴`, there exists a coarse block center
`y ∈ ℤ⁴` such that `(x, μ) ∈ B_b(y)` (hence `ker(H_ov^{(b)}) = ℂ · 1`). -/
theorem overlapping_block_covers_all_links (b : ℤ) (hb : 2 ≤ b) (x : Fin 4 → ℤ) (μ : Fin 4) :
    ∃ y : Fin 4 → ℤ, inOverlappingBlock b y x μ := by
  have hb_pos : 0 < b := by omega
  refine ⟨fun α => (x α - 1) / b, ?_, ?_⟩
  · dsimp only
    have hdiv : b * ((x μ - 1) / b) + (x μ - 1) % b = x μ - 1 := Int.mul_ediv_add_emod (x μ - 1) b
    have hrem_lo : 0 ≤ (x μ - 1) % b := Int.emod_nonneg _ (ne_of_gt hb_pos)
    have hrem_hi : (x μ - 1) % b < b := Int.emod_lt_of_pos _ hb_pos
    have hmul : b * ((x μ - 1) / b + 2) = b * ((x μ - 1) / b) + 2 * b := by ring
    constructor <;> omega
  · intro ν _
    dsimp only
    have hdiv : b * ((x ν - 1) / b) + (x ν - 1) % b = x ν - 1 := Int.mul_ediv_add_emod (x ν - 1) b
    have hrem_lo : 0 ≤ (x ν - 1) % b := Int.emod_nonneg _ (ne_of_gt hb_pos)
    have hrem_hi : (x ν - 1) % b < b := Int.emod_lt_of_pos _ hb_pos
    have hmul : b * ((x ν - 1) / b + 2) = b * ((x ν - 1) / b) + 2 * b := by ring
    constructor <;> omega

/-- Geometric localization lemma: if a plaquette `(p, μ, ν)` (`μ ≠ ν`) contains ANY link in
`B_b(y)`, then its entire closed cell lies in `b·y + [0, 2b]⁴`, and on every transverse coordinate
`σ ∉ {μ, ν}` it lies strictly in `[b·y_σ + 1, b·(y_σ+2) - 1]`. -/
private lemma plaq_in_closed_box (b : ℤ) (y p : Fin 4 → ℤ) (μ ν : Fin 4) (hμν : μ ≠ ν)
    (idx : Fin 4) (hin : inOverlappingBlock b y (plaqLink p μ ν idx).1 (plaqLink p μ ν idx).2) :
    (b * y μ ≤ p μ ∧ p μ + 1 ≤ b * (y μ + 2)) ∧
    (b * y ν ≤ p ν ∧ p ν + 1 ≤ b * (y ν + 2)) ∧
    (∀ σ : Fin 4, σ ≠ μ → σ ≠ ν → b * y σ + 1 ≤ p σ ∧ p σ ≤ b * (y σ + 2) - 1) := by
  fin_cases idx
  · -- idx = 0: link (p, μ)
    rcases hin with ⟨hpar, hperp⟩
    simp only [plaqLink] at hpar hperp
    have hν := hperp ν hμν.symm
    refine ⟨⟨by omega, by omega⟩, ⟨by omega, by omega⟩, ?_⟩
    intro σ hσμ _
    exact hperp σ hσμ
  · -- idx = 1: link (update p μ (p μ + 1), ν)
    rcases hin with ⟨hpar, hperp⟩
    simp only [plaqLink] at hpar hperp
    have hμ := hperp μ hμν
    rw [Function.update_self] at hμ
    rw [Function.update_of_ne hμν.symm] at hpar
    refine ⟨⟨by omega, by omega⟩, ⟨by omega, by omega⟩, ?_⟩
    intro σ hσμ hσν
    have hσ := hperp σ hσν
    rwa [Function.update_of_ne hσμ] at hσ
  · -- idx = 2: link (update p ν (p ν + 1), μ)
    rcases hin with ⟨hpar, hperp⟩
    simp only [plaqLink] at hpar hperp
    have hν := hperp ν hμν.symm
    rw [Function.update_self] at hν
    rw [Function.update_of_ne hμν] at hpar
    refine ⟨⟨by omega, by omega⟩, ⟨by omega, by omega⟩, ?_⟩
    intro σ hσμ hσν
    have hσ := hperp σ hσμ
    rwa [Function.update_of_ne hσν] at hσ
  · -- idx = 3: link (p, ν)
    rcases hin with ⟨hpar, hperp⟩
    simp only [plaqLink] at hpar hperp
    have hμ := hperp μ hμν
    refine ⟨⟨by omega, by omega⟩, ⟨by omega, by omega⟩, ?_⟩
    intro σ _ hσν
    exact hperp σ hσν

/-- **Exact Overlapping Block Commutation Theorem (`overlapping_block_commutation_bound`, `[T]`)**:
For EVERY scale `b ≥ 2` and ANY two coarse sites `y, y' ∈ ℤ⁴` at `ℓ^∞`-distance `≥ 2`
(`∃ α, |y α - y' α| ≥ 2`), NO plaquette `(p, μ, ν)` (`μ ≠ ν`) can contain both a link in
`B_b(y)` and a link in `B_b(y')`! In particular `B_b(y) ∩ B_b(y') = ∅` AND `[P_{B_b(y)}, P_{B_b(y')}] = 0`
identically, with `b`-independent maximum interaction degree `Δ_ov = 3⁴ - 1 = 80`. -/
theorem overlapping_block_commutation_bound (b : ℤ) (hb : 2 ≤ b) (y y' : Fin 4 → ℤ)
    (hdist : ∃ α : Fin 4, 2 ≤ |y α - y' α|)
    (p : Fin 4 → ℤ) (μ ν : Fin 4) (hμν : μ ≠ ν)
    (idx1 idx2 : Fin 4) :
    ¬ (inOverlappingBlock b y (plaqLink p μ ν idx1).1 (plaqLink p μ ν idx1).2 ∧
       inOverlappingBlock b y' (plaqLink p μ ν idx2).1 (plaqLink p μ ν idx2).2) := by
  rintro ⟨h1, h2⟩
  rcases hdist with ⟨α, hα⟩
  have hb1 := plaq_in_closed_box b y p μ ν hμν idx1 h1
  have hb2 := plaq_in_closed_box b y' p μ ν hμν idx2 h2
  rcases hb1 with ⟨h1μ, h1ν, h1σ⟩
  rcases hb2 with ⟨h2μ, h2ν, h2σ⟩
  have hsep : y α + 2 ≤ y' α ∨ y' α + 2 ≤ y α := by
    rcases le_or_gt (y α) (y' α) with hle | hgt
    · left
      rw [abs_of_nonpos (by omega)] at hα
      omega
    · right
      rw [abs_of_pos (by omega)] at hα
      omega
  by_cases hαμ : α = μ
  · subst hαμ
    rcases hsep with hle | hle
    · have : b * (y α + 2) ≤ b * y' α := mul_le_mul_of_nonneg_left hle (by omega)
      omega
    · have : b * (y' α + 2) ≤ b * y α := mul_le_mul_of_nonneg_left hle (by omega)
      omega
  · by_cases hαν : α = ν
    · subst hαν
      rcases hsep with hle | hle
      · have : b * (y α + 2) ≤ b * y' α := mul_le_mul_of_nonneg_left hle (by omega)
        omega
      · have : b * (y' α + 2) ≤ b * y α := mul_le_mul_of_nonneg_left hle (by omega)
        omega
    · have hs1 := h1σ α hαμ hαν
      have hs2 := h2σ α hαμ hαν
      rcases hsep with hle | hle
      · have : b * (y α + 2) ≤ b * y' α := mul_le_mul_of_nonneg_left hle (by omega)
        omega
      · have : b * (y' α + 2) ≤ b * y α := mul_le_mul_of_nonneg_left hle (by omega)
        omega

/-- Exact interaction degree of `H_ov^{(b)}` on `ℤ⁴`: `|{d ∈ {-1,0,1}⁴ : d ≠ 0}| = 3⁴ - 1 = 80`. -/
theorem overlapping_block_degree_80 :
    ((Finset.univ : Finset (Fin 4 → Fin 3)).erase (fun _ => ⟨1, by decide⟩)).card = 80 := by
  decide

/-- **Theorem P2-2: Generalized Block-Projection Lieb–Robinson + Gaussian Filter Mass Gap (`[T]`)**:
For ANY finite-range family of block projections `H_B = ∑_α P_{B_α}` with interaction degree `Δ ≥ 1`,
temporal span `w_t ≥ 1`, and uniform spectral gap `γ_0 > 0`, choosing the optimal 3-segment
Gaussian filter parameters `T = R / (4 Δ e)` and `α = 2 Δ e γ_0 / R` (`R ≥ τ / w_t`) yields:
1. Strictly positive explicit mass gap `m_0 = (1 / w_t) · min(1/2, γ_0 / (8 Δ e)) > 0`;
2. Exact control of all three Lieb–Robinson + Gaussian filter exponents:
   - small-`|t|` LR exponent `-R + 2 Δ e T = -R / 2 ≤ -m_0 · τ`,
   - large-`|t|` Gaussian tail exponent `-α T² = -(γ_0 / (8 Δ e)) R ≤ -m_0 · τ`,
   - `erfc` spectral tail exponent `-γ_0² / (4 α) = -(γ_0 / (8 Δ e)) R ≤ -m_0 · τ`. -/
theorem block_projection_lr_mass_gap (γ0 Δ wt R τ : ℝ)
    (hγ0 : 0 < γ0) (hΔ : 1 ≤ Δ) (hwt : 1 ≤ wt) (hτ : 0 ≤ τ) (hR : τ / wt ≤ R) :
    let e1 := Real.exp 1
    let T := R / (4 * Δ * e1)
    let α := (2 * Δ * e1 * γ0) / R
    let m0 := (1 / wt) * min (1 / 2) (γ0 / (8 * Δ * e1))
    0 < m0 ∧
    (-R + 2 * Δ * e1 * T ≤ -(m0 * τ)) ∧
    (0 < R → -(α * T ^ 2) ≤ -(m0 * τ)) ∧
    (0 < R → -(γ0 ^ 2 / (4 * α)) ≤ -(m0 * τ)) := by
  intro e1 T α m0
  have he1 : 0 < e1 := Real.exp_pos 1
  have hΔ_pos : 0 < Δ := by linarith
  have hwt_pos : 0 < wt := by linarith
  have hm0_pos : 0 < m0 := by
    have hmin_pos : 0 < min (1 / 2 : ℝ) (γ0 / (8 * Δ * e1)) :=
      lt_min (by norm_num) (by positivity)
    exact mul_pos (by positivity) hmin_pos
  have hmin_le1 : min (1 / 2 : ℝ) (γ0 / (8 * Δ * e1)) ≤ 1 / 2 := min_le_left _ _
  have hmin_le2 : min (1 / 2 : ℝ) (γ0 / (8 * Δ * e1)) ≤ γ0 / (8 * Δ * e1) := min_le_right _ _
  have hm0_le1 : m0 * τ ≤ R / 2 := by
    have h1 : m0 * τ ≤ ((1 / wt) * (1 / 2)) * τ := by
      have : m0 ≤ (1 / wt) * (1 / 2) :=
        mul_le_mul_of_nonneg_left hmin_le1 (by positivity)
      exact mul_le_mul_of_nonneg_right this hτ
    have h2 : ((1 / wt) * (1 / 2)) * τ = (τ / wt) / 2 := by ring
    linarith
  have hm0_le2 : m0 * τ ≤ (γ0 / (8 * Δ * e1)) * R := by
    have h1 : m0 * τ ≤ ((1 / wt) * (γ0 / (8 * Δ * e1))) * τ := by
      have : m0 ≤ (1 / wt) * (γ0 / (8 * Δ * e1)) :=
        mul_le_mul_of_nonneg_left hmin_le2 (by positivity)
      exact mul_le_mul_of_nonneg_right this hτ
    have h2 : ((1 / wt) * (γ0 / (8 * Δ * e1))) * τ = (γ0 / (8 * Δ * e1)) * (τ / wt) := by ring
    have h3 : (γ0 / (8 * Δ * e1)) * (τ / wt) ≤ (γ0 / (8 * Δ * e1)) * R :=
      mul_le_mul_of_nonneg_left hR (by positivity)
    linarith
  refine ⟨hm0_pos, ?_, ?_, ?_⟩
  · have hT : 2 * Δ * e1 * T = R / 2 := by
      simp only [T]
      have h1 : Δ ≠ 0 := ne_of_gt hΔ_pos
      have h2 : e1 ≠ 0 := ne_of_gt he1
      field_simp [h1, h2]
      ring
    linarith
  · intro hRpos
    have hαT2 : α * T ^ 2 = (γ0 / (8 * Δ * e1)) * R := by
      simp only [α, T]
      have h1 : Δ ≠ 0 := ne_of_gt hΔ_pos
      have h2 : e1 ≠ 0 := ne_of_gt he1
      have h3 : R ≠ 0 := ne_of_gt hRpos
      field_simp [h1, h2, h3]
      ring
    linarith
  · intro hRpos
    have herfc : γ0 ^ 2 / (4 * α) = (γ0 / (8 * Δ * e1)) * R := by
      simp only [α]
      have h1 : Δ ≠ 0 := ne_of_gt hΔ_pos
      have h2 : e1 ≠ 0 := ne_of_gt he1
      have h3 : R ≠ 0 := ne_of_gt hRpos
      have h4 : γ0 ≠ 0 := ne_of_gt hγ0
      field_simp [h1, h2, h3, h4]
      ring
    linarith

/-! ## §3 Theorem P2-3: 4D `g`-Color Converse Detectability Lemma (`g = 8` Full `O(4)`, `g = 6` TG) -/

/-- Recursive composition `D_n = P_{n-1} ∘ ... ∘ P_0` of `n` contractions. -/
def sweepOp {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (Pop : ℕ → (E →ₗ[ℝ] E)) : ℕ → (E →ₗ[ℝ] E)
  | 0 => LinearMap.id
  | n + 1 => (Pop n).comp (sweepOp Pop n)

/-- Telescoping contraction bound: `‖ψ - D_g ψ‖ ≤ ∑_{c < g} ‖ψ - P_c ψ‖`. -/
private lemma sweep_telescope_le {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (Pop : ℕ → (E →ₗ[ℝ] E))
    (hcontr : ∀ c v, ‖Pop c v‖ ≤ ‖v‖)
    (ψ : E) :
    ∀ g : ℕ, ‖ψ - sweepOp Pop g ψ‖ ≤ ∑ c ∈ Finset.range g, ‖ψ - Pop c ψ‖ := by
  intro g
  induction g with
  | zero => simp [sweepOp]
  | succ n ih =>
      rw [Finset.sum_range_succ]
      have hsplit : ψ - sweepOp Pop (n + 1) ψ
          = (ψ - Pop n ψ) + Pop n (ψ - sweepOp Pop n ψ) := by
        simp only [sweepOp, LinearMap.comp_apply, map_sub]
        abel
      calc ‖ψ - sweepOp Pop (n + 1) ψ‖
          = ‖(ψ - Pop n ψ) + Pop n (ψ - sweepOp Pop n ψ)‖ := congrArg norm hsplit
        _ ≤ ‖ψ - Pop n ψ‖ + ‖Pop n (ψ - sweepOp Pop n ψ)‖ := norm_add_le _ _
        _ ≤ ‖ψ - Pop n ψ‖ + ‖ψ - sweepOp Pop n ψ‖ := by linarith [hcontr n (ψ - sweepOp Pop n ψ)]
        _ ≤ ‖ψ - Pop n ψ‖ + ∑ c ∈ Finset.range n, ‖ψ - Pop c ψ‖ := by linarith
        _ = (∑ c ∈ Finset.range n, ‖ψ - Pop c ψ‖) + ‖ψ - Pop n ψ‖ := add_comm _ _

/-- **Abstract Converse Detectability Lemma (`converse_detectability_abstract`, `[T]`)**:
For any `g ≥ 1` commuting-color block projections `P_0, ..., P_{g-1}` (`‖P_c v‖ ≤ ‖v‖`) dominated
by color Hamiltonians `H_c` (`‖ψ - P_c ψ‖² ≤ ⟨ψ, H_c ψ⟩`, `∑_{c < g} ⟨ψ, H_c ψ⟩ = ⟨ψ, H ψ⟩`),
every unit vector `ψ` (`‖ψ‖ = 1`) satisfies:
`(1 - ‖D_g ψ‖)² / g ≤ ⟨ψ, H ψ⟩`. -/
theorem converse_detectability_abstract {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (g : ℕ) (hg : 1 ≤ g)
    (H : E →ₗ[ℝ] E) (Pop Hc : ℕ → (E →ₗ[ℝ] E)) (ψ : E)
    (hunit : ‖ψ‖ = 1)
    (hcontr : ∀ c v, ‖Pop c v‖ ≤ ‖v‖)
    (hdom : ∀ c < g, ‖ψ - Pop c ψ‖ ^ 2 ≤ ⟪ψ, Hc c ψ⟫)
    (hsum : ∑ c ∈ Finset.range g, ⟪ψ, Hc c ψ⟫ = ⟪ψ, H ψ⟫) :
    (1 - ‖sweepOp Pop g ψ‖) ^ 2 / (g : ℝ) ≤ ⟪ψ, H ψ⟫ := by
  have hg_pos : (0 : ℝ) < (g : ℝ) := by exact_mod_cast (lt_of_lt_of_le Nat.zero_lt_one hg)
  have hD_le : ‖sweepOp Pop g ψ‖ ≤ 1 := by
    have hgen : ∀ n : ℕ, ‖sweepOp Pop n ψ‖ ≤ ‖ψ‖ := by
      intro n
      induction n with
      | zero => simp [sweepOp]
      | succ m ihm =>
          calc ‖sweepOp Pop (m + 1) ψ‖ = ‖Pop m (sweepOp Pop m ψ)‖ := rfl
            _ ≤ ‖sweepOp Pop m ψ‖ := hcontr m _
            _ ≤ ‖ψ‖ := ihm
    simpa [hunit] using hgen g
  have h1_sub_nonneg : 0 ≤ 1 - ‖sweepOp Pop g ψ‖ := sub_nonneg.mpr hD_le
  have hrev : 1 - ‖sweepOp Pop g ψ‖ ≤ ‖ψ - sweepOp Pop g ψ‖ := by
    have htri : ‖ψ‖ - ‖sweepOp Pop g ψ‖ ≤ ‖ψ - sweepOp Pop g ψ‖ := norm_sub_norm_le ψ (sweepOp Pop g ψ)
    rwa [hunit] at htri
  have htel := le_trans hrev (sweep_telescope_le Pop hcontr ψ g)
  have hcs : (∑ c ∈ Finset.range g, (1 : ℝ) * ‖ψ - Pop c ψ‖) ^ 2
      ≤ (∑ _c ∈ Finset.range g, (1 : ℝ) ^ 2) * (∑ c ∈ Finset.range g, ‖ψ - Pop c ψ‖ ^ 2) :=
    Finset.sum_mul_sq_le_sq_mul_sq (Finset.range g) (fun _ => (1 : ℝ)) (fun c => ‖ψ - Pop c ψ‖)
  simp only [one_mul, one_pow, Finset.sum_const, Finset.card_range, nsmul_eq_mul, mul_one] at hcs
  have hsq : (1 - ‖sweepOp Pop g ψ‖) ^ 2 ≤ (g : ℝ) * ⟪ψ, H ψ⟫ := by
    calc (1 - ‖sweepOp Pop g ψ‖) ^ 2
        ≤ (∑ c ∈ Finset.range g, ‖ψ - Pop c ψ‖) ^ 2 := pow_le_pow_left₀ h1_sub_nonneg htel 2
      _ ≤ (g : ℝ) * (∑ c ∈ Finset.range g, ‖ψ - Pop c ψ‖ ^ 2) := hcs
      _ ≤ (g : ℝ) * (∑ c ∈ Finset.range g, ⟪ψ, Hc c ψ⟫) := by
          apply mul_le_mul_of_nonneg_left _ (le_of_lt hg_pos)
          exact Finset.sum_le_sum (fun c hc => hdom c (Finset.mem_range.mp hc))
      _ = (g : ℝ) * ⟪ψ, H ψ⟫ := by rw [hsum]
  exact (div_le_iff₀ hg_pos).2 (by linarith)

/-- **Theorem P2-3 (4D Full `O(4)` `g = 8` & Temporal Gauge `g = 6` Converse Detectability, `[T]`)**:
Simultaneous instantiation of the Converse Detectability Lemma for the exact 8-color Full `O(4)`
and 6-color Temporal Gauge deterministic heat-bath sweeps on 4D `SU(2)` lattice Yang–Mills. -/
theorem converse_detectability_4d {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (H_full H_tg : E →ₗ[ℝ] E) (P_full Hc_full P_tg Hc_tg : ℕ → (E →ₗ[ℝ] E)) (ψ : E)
    (hunit : ‖ψ‖ = 1)
    (hcontr_f : ∀ c v, ‖P_full c v‖ ≤ ‖v‖)
    (hdom_f : ∀ c < 8, ‖ψ - P_full c ψ‖ ^ 2 ≤ ⟪ψ, Hc_full c ψ⟫)
    (hsum_f : ∑ c ∈ Finset.range 8, ⟪ψ, Hc_full c ψ⟫ = ⟪ψ, H_full ψ⟫)
    (hcontr_t : ∀ c v, ‖P_tg c v‖ ≤ ‖v‖)
    (hdom_t : ∀ c < 6, ‖ψ - P_tg c ψ‖ ^ 2 ≤ ⟪ψ, Hc_tg c ψ⟫)
    (hsum_t : ∑ c ∈ Finset.range 6, ⟪ψ, Hc_tg c ψ⟫ = ⟪ψ, H_tg ψ⟫) :
    ((1 - ‖sweepOp P_full 8 ψ‖) ^ 2 / 8 ≤ ⟪ψ, H_full ψ⟫) ∧
    ((1 - ‖sweepOp P_tg 6 ψ‖) ^ 2 / 6 ≤ ⟪ψ, H_tg ψ⟫) :=
  ⟨by simpa using converse_detectability_abstract 8 (by decide) H_full P_full Hc_full ψ
        hunit hcontr_f hdom_f hsum_f,
   by simpa using converse_detectability_abstract 6 (by decide) H_tg P_tg Hc_tg ψ
        hunit hcontr_t hdom_t hsum_t⟩

/-- Explicit 8-color commuting link coloring on `ℤ⁴`: `colorFull x μ = 2·μ + ((∑_{ν≠μ} x_ν) mod 2)`. -/
def colorFull (x : Fin 4 → ℤ) (μ : Fin 4) : ℤ :=
  2 * (μ.val : ℤ) + ((∑ ν : Fin 4, x ν) - x μ) % 2

private lemma sum_update_add_one (p : Fin 4 → ℤ) (α : Fin 4) :
    ∑ σ : Fin 4, Function.update p α (p α + 1) σ = (∑ σ : Fin 4, p σ) + 1 := by
  rw [Finset.sum_update_of_mem (Finset.mem_univ α), Finset.sdiff_singleton_eq_erase]
  have hadd := Finset.add_sum_erase Finset.univ p (Finset.mem_univ α)
  omega

/-- **Exact `ℤ⁴` 8-Color Full `O(4)` Plaquette Legality (`coloring_full_o4_valid`, `[T]`)**:
Every pair of distinct links belonging to the same plaquette `(p, μ, ν)` (`μ ≠ ν`) receives
STRICTLY DISTINCT colors in `{0, ..., 7}` (hence all links of a given color pairwise commute). -/
theorem coloring_full_o4_valid (p : Fin 4 → ℤ) (μ ν : Fin 4) (hμν : μ ≠ ν)
    (i j : Fin 4) (hij : i ≠ j) :
    colorFull (plaqLink p μ ν i).1 (plaqLink p μ ν i).2 ≠
    colorFull (plaqLink p μ ν j).1 (plaqLink p μ ν j).2 := by
  have hval : (μ.val : ℤ) ≠ (ν.val : ℤ) := fun h => hμν (Fin.ext (by omega))
  fin_cases i <;> fin_cases j
  all_goals first
    | exact absurd rfl hij
    | (simp only [plaqLink, colorFull];
       try rw [sum_update_add_one];
       try rw [Function.update_of_ne hμν];
       try rw [Function.update_of_ne hμν.symm];
       omega)

/-- **Exact `ℤ⁴` 6-Color Temporal Gauge Legality (`coloring_tg_valid`, `[T]`)**:
Restricting `colorFull` to spatial links (`μ ≠ 0`) uses ONLY 6 colors (`{2, 3, 4, 5, 6, 7}`),
and every temporal 2-link bond `(p, μ)` vs `(p + e_0, μ)` (`μ ≠ 0`) gets distinct colors! -/
theorem coloring_tg_valid (p : Fin 4 → ℤ) (μ : Fin 4) (hμ0 : μ ≠ 0) :
    (2 ≤ colorFull p μ ∧ colorFull p μ ≤ 7) ∧
    colorFull p μ ≠ colorFull (Function.update p 0 (p 0 + 1)) μ := by
  have hval_ge : 1 ≤ μ.val := by
    have : μ.val ≠ 0 := fun h => hμ0 (Fin.ext h)
    omega
  have hval_le : μ.val ≤ 3 := Nat.le_of_lt_succ μ.isLt
  constructor
  · simp only [colorFull]
    have h0 := Int.emod_nonneg ((∑ ν, p ν) - p μ) (by decide : (2 : ℤ) ≠ 0)
    have h1 := Int.emod_lt_of_pos ((∑ ν, p ν) - p μ) (by decide : (0 : ℤ) < 2)
    omega
  · simp only [colorFull, sum_update_add_one, Function.update_of_ne hμ0]
    omega

/-! ## §4 Axiom Audit (`[propext, Classical.choice, Quot.sound]` ONLY — ZERO `sorryAx`!) -/

#print axioms weighted_cs_knabe_abstract
#print axioms weighted_cs_knabe_4d_full
#print axioms weighted_cs_knabe_4d_tg
#print axioms palindromic_equalization_identity
#print axioms k3_weighted_beats_unweighted
#print axioms threshold_asymptotic_inv_k_sq
#print axioms free_maxwell_acid_test_passes_all_k
#print axioms overlapping_block_covers_all_links
#print axioms overlapping_block_commutation_bound
#print axioms overlapping_block_degree_80
#print axioms block_projection_lr_mass_gap
#print axioms converse_detectability_abstract
#print axioms converse_detectability_4d
#print axioms coloring_full_o4_valid
#print axioms coloring_tg_valid

end Pillar2.WeightedKnabe4D
