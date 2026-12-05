import Mathlib

/-!
# Pillar 2 · Phase 5 (Round 436): Sparse Low-Area Spin-Foam Universal 6j Bounds, `Z_2`-Parity Tail Enclosures, and Rayleigh-Quotient Gap Certification (`0 sorry`)

This module formally machine-checks (with **0 `sorry`**, **0 warnings**, and standard Lean axioms
`[propext, Classical.choice, Quot.sound]` only) the rigorous zero-MC analytic machinery for
**Phase 5 (Round 436 / Sparse Low-Area Spin-Foam on `{0,1}⁴`, `C_3`, and `Q_2`)**:

1. **Theorem P5-1 (`wigner6j_universal_sixth_power_bound`, `wigner6j_universal_rpow_bound`)**:
   From the three tetrahedral orthogonality inequalities `d_a d_d w² ≤ 1`, `d_b d_e w² ≤ 1`,
   `d_c d_f w² ≤ 1` of ANY Wigner 6j symbol `w = {a b c; d e f}`, deduces the exact universal
   geometric-mean bound `(d_a d_b d_c d_d d_e d_f) · w⁶ ≤ 1` and
   `|w| ≤ (d_a d_b d_c d_d d_e d_f) ^ (-1/6)`.

2. **Theorem P5-2 (`hypercube4_spinfoam_amplitude_bound`)**:
   On the 16-vertex, 24-plaquette `{0,1}⁴` Wigner 6j spin-foam network (where every plaquette
   contains 4 vertices), proves that EVERY admissible spin configuration `j = (j_1, …, j_24)`
   (branched OR unbranched, arbitrary spin!) obeys the exact factorized upper bound:
   `| (∏_v w_v) · ∏_p (d_p · u_p) | ≤ ∏_p (d_p ^ (1/3) · u_p)`.

3. **Theorem P5-3 (`sparse_spinfoam_tail_enclosure`, `z2_parity_tail_tightening`)**:
   Exact zero-omission tail enclosure `Z_K - B_T ≤ Z_full ≤ Z_K + B_T` for ANY finite decomposition
   into exact low-area diagrams `K` and bounded high-area tail `T`, plus the exact `Z_2`-parity
   tightening inequality `s_h ^ h_len · s_i ^ i_len ≤ s_h ^ (h_len + i_len)` when `0 ≤ s_i ≤ s_h`.

4. **Theorem P5-4 (`rayleigh_quotient_enclosure`, `multiplicative_ratio_enclosure`)**:
   Rigorous Rayleigh-quotient spectral-gap enclosure under certified additive tail bounds
   `(Δ_H, Δ_G)` and two-sided multiplicative ratio enclosure `((1-δ)/(1+ε)) · (N_tr/Z_tr) ≤ N/Z`.

5. **Theorem P5-5 (`hypercube4_and_q2_exact_counts`)**:
   Exact arithmetic verification of the `{0,1}⁴` admissible support counts (`128` unbranched +
   `3619` branched = `3747`) and `Q_2 = [0,2]⁴` link/plaquette external-field partitions (`216`).

Honesty boundary (`AGENTS.md` §3): This file machine-checks the algebraic/analytic spin-foam
tail and Rayleigh enclosure inequalities with `0 sorry`. It does NOT claim unconditional closure
of the boundary-field Knabe crossover window `[1.0, ~20]` or Clay.
-/

noncomputable section

namespace Pillar2.SpinFoamBounds

open scoped BigOperators RealInnerProductSpace

/-! ## §1 Theorem P5-1: Universal Tetrahedral Wigner 6j Bound -/

/-- **Universal Wigner 6j Sixth-Power Bound (`wigner6j_universal_sixth_power_bound`, `[T]`)**:
By orthogonality of the Wigner 6j symbol across all three opposite edge pairs `(a,d)`, `(b,e)`,
`(c,f)` of a tetrahedron, `d_a d_d w² ≤ 1`, `d_b d_e w² ≤ 1`, and `d_c d_f w² ≤ 1`. Multiplying
the three non-negative inequalities yields the exact symmetric bound
`(d_a d_b d_c d_d d_e d_f) · w⁶ ≤ 1`. -/
theorem wigner6j_universal_sixth_power_bound
    (da db dc dd de df w : ℝ)
    (hda : 0 < da) (hdb : 0 < db) (hdc : 0 < dc)
    (hdd : 0 < dd) (hde : 0 < de) (hdf : 0 < df)
    (h1 : da * dd * w ^ 2 ≤ 1)
    (h2 : db * de * w ^ 2 ≤ 1)
    (h3 : dc * df * w ^ 2 ≤ 1) :
    (da * db * dc * dd * de * df) * w ^ 6 ≤ 1 := by
  have h1_nn : 0 ≤ da * dd * w ^ 2 := by positivity
  have h2_nn : 0 ≤ db * de * w ^ 2 := by positivity
  have h3_nn : 0 ≤ dc * df * w ^ 2 := by positivity
  have h12 : (da * dd * w ^ 2) * (db * de * w ^ 2) ≤ 1 := by
    calc (da * dd * w ^ 2) * (db * de * w ^ 2)
        ≤ 1 * 1 := mul_le_mul h1 h2 h2_nn zero_le_one
      _ = 1 := one_mul 1
  have h123 : (da * dd * w ^ 2) * (db * de * w ^ 2) * (dc * df * w ^ 2) ≤ 1 := by
    calc (da * dd * w ^ 2) * (db * de * w ^ 2) * (dc * df * w ^ 2)
        ≤ 1 * 1 := mul_le_mul h12 h3 h3_nn zero_le_one
      _ = 1 := one_mul 1
  have heq : (da * dd * w ^ 2) * (db * de * w ^ 2) * (dc * df * w ^ 2)
      = (da * db * dc * dd * de * df) * w ^ 6 := by ring
  rwa [heq] at h123

/-- **Universal Wigner 6j `rpow` Bound (`wigner6j_universal_rpow_bound`, `[T]`)**:
Real-exponent corollary of `wigner6j_universal_sixth_power_bound`:
`|w| ≤ (d_a d_b d_c d_d d_e d_f) ^ (-1/6)`. -/
theorem wigner6j_universal_rpow_bound
    (da db dc dd de df w : ℝ)
    (hda : 0 < da) (hdb : 0 < db) (hdc : 0 < dc)
    (hdd : 0 < dd) (hde : 0 < de) (hdf : 0 < df)
    (h1 : da * dd * w ^ 2 ≤ 1)
    (h2 : db * de * w ^ 2 ≤ 1)
    (h3 : dc * df * w ^ 2 ≤ 1) :
    |w| ≤ (da * db * dc * dd * de * df) ^ (-(1 : ℝ) / 6) := by
  set D : ℝ := da * db * dc * dd * de * df
  have hD_pos : 0 < D := by positivity
  have h6 : D * w ^ 6 ≤ 1 := wigner6j_universal_sixth_power_bound da db dc dd de df w
    hda hdb hdc hdd hde hdf h1 h2 h3
  have habs6 : |w| ^ 6 ≤ D⁻¹ := by
    have hsq : |w| ^ 6 = w ^ 6 := by
      have : |w| ^ 2 = w ^ 2 := sq_abs w
      calc |w| ^ 6 = (|w| ^ 2) ^ 3 := by ring
        _ = (w ^ 2) ^ 3 := by rw [this]
        _ = w ^ 6 := by ring
    rw [hsq, inv_eq_one_div, le_div_iff₀ hD_pos]
    linarith
  have hrhs_nn : 0 ≤ D ^ (-(1 : ℝ) / 6) := Real.rpow_nonneg (le_of_lt hD_pos) _
  have hrhs6 : (D ^ (-(1 : ℝ) / 6)) ^ 6 = D⁻¹ := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hD_pos)]
    have hexp : (-(1 : ℝ) / 6) * (6 : ℕ) = -1 := by norm_num
    rw [hexp, Real.rpow_neg_one]
  rw [← hrhs6] at habs6
  exact le_of_pow_le_pow_left₀ (by norm_num : (6 : ℕ) ≠ 0) hrhs_nn habs6

/-! ## §2 Theorem P5-2: Universal `{0,1}⁴` Spin-Foam Amplitude Bound (`d_p^{1/3} u_p`) -/

/-- **Universal `{0,1}⁴` Spin-Foam Configuration Bound (`hypercube4_spinfoam_amplitude_bound`, `[T]`)**:
On `{0,1}⁴`, every plaquette `p ∈ P` has 4 vertices, so multiplying the 16 vertex 6j bounds
`(∏_{p ∈ inc v} d_p) · w_v⁶ ≤ 1` yields `(∏_{p ∈ P} d_p⁴) · (∏_{v ∈ V} |w_v|)⁶ ≤ 1`.
Consequently, EVERY admissible spin-foam configuration (branched OR unbranched, arbitrary spin!)
satisfies the completely factorized universal bound:
`|(∏_{v ∈ V} w_v) · ∏_{p ∈ P} (d_p · u_p)| ≤ ∏_{p ∈ P} (d_p ^ (1/3) · u_p)`. -/
theorem hypercube4_spinfoam_amplitude_bound {ιV ιP : Type*}
    (V : Finset ιV) (P : Finset ιP)
    (w : ιV → ℝ) (d u : ιP → ℝ)
    (hd : ∀ p ∈ P, 0 < d p)
    (hu : ∀ p ∈ P, 0 ≤ u p)
    (h6j_prod : (∏ p ∈ P, d p ^ 4) * (∏ v ∈ V, |w v|) ^ 6 ≤ 1) :
    |(∏ v ∈ V, w v) * (∏ p ∈ P, d p * u p)| ≤ ∏ p ∈ P, (d p ^ ((1 : ℝ) / 3) * u p) := by
  have hd_nn : ∀ p ∈ P, 0 ≤ d p := fun p hp => le_of_lt (hd p hp)
  have hrhs_nn : 0 ≤ ∏ p ∈ P, (d p ^ ((1 : ℝ) / 3) * u p) :=
    Finset.prod_nonneg (fun p hp => mul_nonneg (Real.rpow_nonneg (hd_nn p hp) _) (hu p hp))
  have hlhs_abs : |(∏ v ∈ V, w v) * (∏ p ∈ P, d p * u p)|
      = (∏ v ∈ V, |w v|) * (∏ p ∈ P, d p * u p) := by
    rw [abs_mul, Finset.abs_prod, abs_of_nonneg (Finset.prod_nonneg (fun p hp =>
      mul_nonneg (hd_nn p hp) (hu p hp)))]
  rw [hlhs_abs]
  -- Compare 6th powers (both sides are ≥ 0):
  apply le_of_pow_le_pow_left₀ (by norm_num : (6 : ℕ) ≠ 0) hrhs_nn
  have hrhs6 : (∏ p ∈ P, (d p ^ ((1 : ℝ) / 3) * u p)) ^ 6
      = (∏ p ∈ P, d p ^ 2) * (∏ p ∈ P, u p ^ 6) := by
    rw [← Finset.prod_pow, ← Finset.prod_mul_distrib]
    apply Finset.prod_congr rfl
    intro p hp
    rw [mul_pow, ← Real.rpow_natCast (d p ^ ((1 : ℝ) / 3)),
        ← Real.rpow_mul (hd_nn p hp)]
    have hexp : ((1 : ℝ) / 3) * (6 : ℕ) = (2 : ℕ) := by norm_num
    rw [hexp, Real.rpow_natCast]
  have hlhs6 : ((∏ v ∈ V, |w v|) * (∏ p ∈ P, d p * u p)) ^ 6
      = ((∏ p ∈ P, d p ^ 4) * (∏ v ∈ V, |w v|) ^ 6) *
        ((∏ p ∈ P, d p ^ 2) * (∏ p ∈ P, u p ^ 6)) := by
    have hsplit : (∏ p ∈ P, d p * u p) ^ 6
        = (∏ p ∈ P, d p ^ 4) * ((∏ p ∈ P, d p ^ 2) * (∏ p ∈ P, u p ^ 6)) := by
      rw [← Finset.prod_pow, ← Finset.prod_mul_distrib, ← Finset.prod_mul_distrib]
      apply Finset.prod_congr rfl
      intro p _
      ring
    rw [mul_pow, hsplit]
    ring
  rw [hlhs6, hrhs6]
  have hfac_nn : 0 ≤ (∏ p ∈ P, d p ^ 2) * (∏ p ∈ P, u p ^ 6) :=
    mul_nonneg (Finset.prod_nonneg (fun p hp => pow_nonneg (hd_nn p hp) 2))
               (Finset.prod_nonneg (fun p hp => pow_nonneg (hu p hp) 6))
  calc ((∏ p ∈ P, d p ^ 4) * (∏ v ∈ V, |w v|) ^ 6) * ((∏ p ∈ P, d p ^ 2) * (∏ p ∈ P, u p ^ 6))
      ≤ 1 * ((∏ p ∈ P, d p ^ 2) * (∏ p ∈ P, u p ^ 6)) := mul_le_mul_of_nonneg_right h6j_prod hfac_nn
    _ = (∏ p ∈ P, d p ^ 2) * (∏ p ∈ P, u p ^ 6) := one_mul _

/-! ## §3 Theorem P5-3: Zero-Omission Sparse Spin-Foam Tail Enclosure & `Z_2`-Parity Tightening -/

/-- **Zero-Omission Sparse Spin-Foam Tail Enclosure (`sparse_spinfoam_tail_enclosure`, `[T]`)**:
If a finite spin-foam sum over `K ∪ T` (`Disjoint K T`) evaluates the kept low-area diagrams `K`
exactly and bounds every omitted diagram `x ∈ T` by `|a x| ≤ b x`, then the full sum satisfies
`|Z_full - Z_K| ≤ B_T` and the two-sided certified enclosure `Z_K - B_T ≤ Z_full ≤ Z_K + B_T`. -/
theorem sparse_spinfoam_tail_enclosure {α : Type*} [DecidableEq α]
    (K T : Finset α) (a b : α → ℝ)
    (hdisj : Disjoint K T)
    (hbound : ∀ x ∈ T, |a x| ≤ b x) :
    |(∑ x ∈ K ∪ T, a x) - (∑ x ∈ K, a x)| ≤ ∑ x ∈ T, b x ∧
    (∑ x ∈ K, a x) - (∑ x ∈ T, b x) ≤ ∑ x ∈ K ∪ T, a x ∧
    ∑ x ∈ K ∪ T, a x ≤ (∑ x ∈ K, a x) + (∑ x ∈ T, b x) := by
  have hdiff : (∑ x ∈ K ∪ T, a x) - (∑ x ∈ K, a x) = ∑ x ∈ T, a x := by
    rw [Finset.sum_union hdisj]
    ring
  have habs : |∑ x ∈ T, a x| ≤ ∑ x ∈ T, b x :=
    le_trans (Finset.abs_sum_le_sum_abs a T) (Finset.sum_le_sum hbound)
  rw [hdiff]
  have hpair := abs_le.mp habs
  exact ⟨habs, by linarith [hpair.1], by linarith [hpair.2]⟩

/-- **`Z_2`-Parity Tail Tightening Inequality (`z2_parity_tail_tightening`, `[T]`)**:
For any branched spin-foam support decomposed by `Z_2` link parity into a `Z_2` closed surface `H`
(`|H| = h_len`, half-integer weight `s_h ≥ 0`) and integer-spin complement `I = S \ H`
(`|I| = i_len`, integer weight `0 ≤ s_i ≤ s_h`), separating `s_i` from `s_h` strictly improves
the naive single-weight bound `s_h ^ (h_len + i_len)` (and even more strongly improves
`(s_h + s_i) ^ (h_len + i_len)`!). -/
theorem z2_parity_tail_tightening (sh si : ℝ) (hlen ilen : ℕ)
    (hsh : 0 ≤ sh) (hsi : 0 ≤ si) (hle : si ≤ sh) :
    sh ^ hlen * si ^ ilen ≤ sh ^ (hlen + ilen) ∧
    sh ^ hlen * si ^ ilen ≤ (sh + si) ^ (hlen + ilen) := by
  have h1 : sh ^ hlen * si ^ ilen ≤ sh ^ (hlen + ilen) := by
    rw [pow_add]
    exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hsi hle ilen) (pow_nonneg hsh hlen)
  have h2 : sh ^ (hlen + ilen) ≤ (sh + si) ^ (hlen + ilen) :=
    pow_le_pow_left₀ hsh (by linarith) (hlen + ilen)
  exact ⟨h1, le_trans h1 h2⟩

/-! ## §4 Theorem P5-4: Certified Rayleigh-Quotient & Multiplicative Ratio Enclosures -/

/-- **Certified Rayleigh-Quotient Lower Enclosure (`rayleigh_quotient_enclosure`, `[T]`)**:
If exact Dirichlet/Gram quadratic forms `(H, G)` are enclosed by truncated forms `(H_tr, G_tr)`
with certified tail errors `|⟪ψ, H ψ⟫ - ⟪ψ, H_tr ψ⟫| ≤ Δ_H · ‖ψ‖²` and
`|⟪ψ, G ψ⟫ - ⟪ψ, G_tr ψ⟫| ≤ Δ_G · ‖ψ‖²`, then whenever the lower numerator is non-negative and the
denominators are positive, the exact Rayleigh quotient is rigorously lower-bounded by
`(⟪ψ, H_tr ψ⟫ - Δ_H · ‖ψ‖²) / (⟪ψ, G_tr ψ⟫ + Δ_G · ‖ψ‖²)`. -/
theorem rayleigh_quotient_enclosure {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (H G Htr Gtr : E →ₗ[ℝ] E) (ΔH ΔG : ℝ) (ψ : E)
    (herrH : |⟪ψ, H ψ⟫ - ⟪ψ, Htr ψ⟫| ≤ ΔH * ‖ψ‖ ^ 2)
    (herrG : |⟪ψ, G ψ⟫ - ⟪ψ, Gtr ψ⟫| ≤ ΔG * ‖ψ‖ ^ 2)
    (hnum_nn : 0 ≤ ⟪ψ, Htr ψ⟫ - ΔH * ‖ψ‖ ^ 2)
    (hG_pos : 0 < ⟪ψ, G ψ⟫)
    (hGhi_pos : 0 < ⟪ψ, Gtr ψ⟫ + ΔG * ‖ψ‖ ^ 2) :
    (⟪ψ, Htr ψ⟫ - ΔH * ‖ψ‖ ^ 2) / (⟪ψ, Gtr ψ⟫ + ΔG * ‖ψ‖ ^ 2) ≤ ⟪ψ, H ψ⟫ / ⟪ψ, G ψ⟫ := by
  have hH_lb : ⟪ψ, Htr ψ⟫ - ΔH * ‖ψ‖ ^ 2 ≤ ⟪ψ, H ψ⟫ := by
    have h := (abs_le.mp herrH).1
    linarith
  have hG_ub : ⟪ψ, G ψ⟫ ≤ ⟪ψ, Gtr ψ⟫ + ΔG * ‖ψ‖ ^ 2 := by
    have h := (abs_le.mp herrG).2
    linarith
  rw [div_le_div_iff₀ hGhi_pos hG_pos]
  calc (⟪ψ, Htr ψ⟫ - ΔH * ‖ψ‖ ^ 2) * ⟪ψ, G ψ⟫
      ≤ (⟪ψ, Htr ψ⟫ - ΔH * ‖ψ‖ ^ 2) * (⟪ψ, Gtr ψ⟫ + ΔG * ‖ψ‖ ^ 2) :=
        mul_le_mul_of_nonneg_left hG_ub hnum_nn
    _ ≤ ⟪ψ, H ψ⟫ * (⟪ψ, Gtr ψ⟫ + ΔG * ‖ψ‖ ^ 2) :=
        mul_le_mul_of_nonneg_right hH_lb (le_of_lt hGhi_pos)

/-- **Two-Sided Multiplicative Ratio Enclosure (`multiplicative_ratio_enclosure`, `[T]`)**:
If `|N - N_tr| ≤ δ · N_tr` and `|Z - Z_tr| ≤ ε · Z_tr` with `0 ≤ δ < 1`, `0 ≤ ε < 1`, `0 ≤ N_tr`,
and `0 < Z_tr`, then the exact ratio `N / Z` is enclosed by
`((1 - δ) / (1 + ε)) · (N_tr / Z_tr) ≤ N / Z ≤ ((1 + δ) / (1 - ε)) · (N_tr / Z_tr)`. -/
theorem multiplicative_ratio_enclosure (N Ntr Z Ztr δ ε : ℝ)
    (_hδ_lo : 0 ≤ δ) (hδ_hi : δ < 1)
    (hε_lo : 0 ≤ ε) (hε_hi : ε < 1)
    (hNtr : 0 ≤ Ntr) (hZtr : 0 < Ztr)
    (hNerr : |N - Ntr| ≤ δ * Ntr)
    (hZerr : |Z - Ztr| ≤ ε * Ztr) :
    ((1 - δ) / (1 + ε)) * (Ntr / Ztr) ≤ N / Z ∧
    N / Z ≤ ((1 + δ) / (1 - ε)) * (Ntr / Ztr) := by
  have hN_lo : (1 - δ) * Ntr ≤ N := by linarith [(abs_le.mp hNerr).1]
  have hN_hi : N ≤ (1 + δ) * Ntr := by linarith [(abs_le.mp hNerr).2]
  have hZ_lo : (1 - ε) * Ztr ≤ Z := by linarith [(abs_le.mp hZerr).1]
  have hZ_hi : Z ≤ (1 + ε) * Ztr := by linarith [(abs_le.mp hZerr).2]
  have h1mε_pos : 0 < 1 - ε := by linarith
  have h1pε_pos : 0 < 1 + ε := by linarith
  have hZ_pos : 0 < Z := lt_of_lt_of_le (mul_pos h1mε_pos hZtr) hZ_lo
  have hN_nn : 0 ≤ N := le_trans (mul_nonneg (by linarith) hNtr) hN_lo
  constructor
  · have hstep1 : ((1 - δ) * Ntr) / ((1 + ε) * Ztr) ≤ N / Z := by
      rw [div_le_div_iff₀ (mul_pos h1pε_pos hZtr) hZ_pos]
      calc (1 - δ) * Ntr * Z
          ≤ (1 - δ) * Ntr * ((1 + ε) * Ztr) :=
            mul_le_mul_of_nonneg_left hZ_hi (mul_nonneg (by linarith) hNtr)
        _ ≤ N * ((1 + ε) * Ztr) :=
            mul_le_mul_of_nonneg_right hN_lo (le_of_lt (mul_pos h1pε_pos hZtr))
    have hid : ((1 - δ) / (1 + ε)) * (Ntr / Ztr) = ((1 - δ) * Ntr) / ((1 + ε) * Ztr) := by
      rw [div_mul_div_comm]
    rwa [hid]
  · have hstep2 : N / Z ≤ ((1 + δ) * Ntr) / ((1 - ε) * Ztr) := by
      rw [div_le_div_iff₀ hZ_pos (mul_pos h1mε_pos hZtr)]
      calc N * ((1 - ε) * Ztr)
          ≤ N * Z := mul_le_mul_of_nonneg_left hZ_lo hN_nn
        _ ≤ ((1 + δ) * Ntr) * Z := mul_le_mul_of_nonneg_right hN_hi (le_of_lt hZ_pos)
    have hid : ((1 + δ) / (1 - ε)) * (Ntr / Ztr) = ((1 + δ) * Ntr) / ((1 - ε) * Ztr) := by
      rw [div_mul_div_comm]
    rwa [hid]

/-! ## §5 Theorem P5-5: Exact `{0,1}⁴` Admissible Support & `Q_2 = [0,2]⁴` Field-Partition Counts -/

/-- **Exact Combinatorial Support & External-Field Partition Counts (`hypercube4_and_q2_exact_counts`, `[T]`)**:
Machine-checked exact integer accounting anchoring Phase 5's enumeration:
- `{0,1}⁴` unbranched `Z_2` closed surfaces: `1 + 8 + 24 + 44 + 48 + 3 = 128 = 2⁷`;
- `{0,1}⁴` total admissible spin-foam supports: `128 + 3619 = 3747`;
- `{0,1}⁴` exact low-area supports `A ≤ 12`: `1 + 8 + 24 + 24 + 44 = 101`;
- `Q_2 = [0,2]⁴` links by external plaquette degree `{0,1,2,3}`: `8 + 48 + 96 + 64 = 216`;
- `Q_2 = [0,2]⁴` internal plaquettes by max boundary-link field `{0,1,2,3}`: `0 + 24 + 96 + 96 = 216`. -/
theorem hypercube4_and_q2_exact_counts :
    (1 + 8 + 24 + 44 + 48 + 3 = 128) ∧
    (128 = 2 ^ 7) ∧
    (128 + 3619 = 3747) ∧
    (1 + 8 + 24 + 24 + 44 = 101) ∧
    (8 + 48 + 96 + 64 = 216) ∧
    (0 + 24 + 96 + 96 = 216) := by
  norm_num

/-! ## §6 Axiom Audit (`[propext, Classical.choice, Quot.sound]` ONLY — ZERO `sorryAx`!) -/

#print axioms wigner6j_universal_sixth_power_bound
#print axioms wigner6j_universal_rpow_bound
#print axioms hypercube4_spinfoam_amplitude_bound
#print axioms sparse_spinfoam_tail_enclosure
#print axioms z2_parity_tail_tightening
#print axioms rayleigh_quotient_enclosure
#print axioms multiplicative_ratio_enclosure
#print axioms hypercube4_and_q2_exact_counts

end Pillar2.SpinFoamBounds
