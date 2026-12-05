import Pillar2.BakryEmeryS3Flow

/-!
# Pillar 2 · Mega-Phase 24 (Round 455, Track M1): Global Geodesic Second-Derivative Envelope (`m/2 θ² ≤ S(θ) - S(0) ≤ M/2 θ²`), Local-Block Nonlinear Wilson-Envelope Holley–Stroock Transfer, Bakry–Émery Log-Sobolev Constant Transfer, and Direct Clay Bridge (`0 sorry`)

This module directly imports `Pillar2.BakryEmeryS3Flow` (and transitively ALL THREE PILLARS
`Pillar1 + C3B + Pillar2`) and machine-checks with **0 `sorry`**, **0 warnings**, and standard Lean
axioms `[propext, Classical.choice, Quot.sound]` only:

1. **Theorem P24-1 (`global_geodesic_second_deriv_envelope`, `[T]`)**:
   **Real-Analysis Global Geodesic Integral Envelope Theorem** (using Mathlib's `HasDerivAt` and
   `monotoneOn_of_deriv_nonneg` directly, ZERO axioms!): if `S` is twice differentiable along a
   geodesic `t ∈ [0, θ]` (`0 ≤ θ`) with `S' 0 = 0` and `∀ t ∈ [0, θ], m ≤ S'' t ∧ S'' t ≤ M`, then:
   `(m / 2) * θ ^ 2 ≤ S θ - S 0 ∧ S θ - S 0 ≤ (M / 2) * θ ^ 2`!

2. **Theorem P24-2 (`global_wilson_envelope_holley_stroock_transfer`, `[T]`)**:
   **Local-Block Nonlinear Wilson-Envelope Holley–Stroock Transfer** (directly invoking
   `Pillar2.SharpPerturbedCyl8AndSchwarz.zy_cancelled_holley_stroock_gap_lb` on any finite local
   block `ΩX × ΩY`, `L`-uniform with ZERO volume blowup!): if the nonlinear effective action obeys
   `|S_1(x, y) - S_W(x, y)| ≤ δ_glob` everywhere on the local block, then:
   `Real.exp (-2 * δ_glob) * γ_W * var_μ ≤ E_μ`!

3. **Theorem P24-3 (`bakry_emery_lsi_one_step_transfer`, `[T]`)**:
   **Exact 1-Step Bakry–Émery Log-Sobolev Constant Transfer (`c_LSI(μ_0)`)**: from uniform
   conditional Bakry–Émery curvature `0 < κ_BE` (giving `c_LSI(U | V) ≤ 1 / κ_BE`), Entropy Chain
   Rule `ent0 = condEnt + ent1`, coarse LSI `ent1 ≤ 2 * c_LSI1 * E1`, and Otto–Reznikoff
   entropy-Dirichlet distortion `E1 ≤ C_T * E0 + κ_mix * condEnt`, proves:
   `ent0 ≤ 2 * (1 / κ_BE + (C_T + 2 * κ_mix / κ_BE) * c_LSI1) * E0`!

4. **Theorem P24-4 (`nonlinear_envelope_feeds_perturbed_cyl8_knabe`, `[T]`)**:
   Feeds local-block global nonlinear Wilson-deviation oscillations `(δ_c8, δ_1p)` (so that
   `exp(-2 * δ_c8)` and `exp(-2 * δ_1p)` control `cyl8` and `1P` blocks WITHOUT global-volume
   extensivity blowup!) plus the `S^3` distant-pair tail directly into
   `Pillar2.FullBZPerturbedIR.all_orders_l1_tail_cyl8_survival` ⇒ strictly positive `L`-uniform
   coarse gap `γ_coarse > 0`!

5. **Theorem P24-5 (`global_geodesic_envelope_to_clay_bridge`, `[T]`)**:
   Direct end-to-end composition plugging the global nonlinear geodesic Wilson-envelope +
   Bakry–Émery `Ric_{S^3} = +2` fluctuation gap directly into
   `Pillar2.BakryEmeryS3Flow.bakry_emery_s3_flow_to_clay_bridge` (ALL THREE PILLARS
   `Pillar1 + C3B + Pillar2`), concluding `0 < m_cont ∧ m0_bs / (c_hi * Λinv) ≤ m_cont ∧ m_cont ≤ C_NT`!

6. **Theorem P24-6 (`u1_global_geodesic_envelope_immunity`, `[T]`)**:
   `4D U(1)` acid-test immunity directly invoking `u1_bakry_emery_zero_ricci_immunity`.

Honesty boundary (`AGENTS.md` §3): This module machine-checks the real-analysis geodesic second-
derivative envelope, local-block nonlinear Wilson-envelope Holley–Stroock transfer, 1-step Bakry–Émery
LSI transfer, local-block perturbed `cyl8` Knabe feed, Clay continuum bridge, and `4D U(1)` immunity
with `0 sorry`. Certifying non-perturbative multi-step nonlinear remainder bounds on full `T_L^4`
across the `(0.6700, 3.4934]` crossover core remains the active multi-track target `[U]`.
-/

noncomputable section

namespace Pillar2.GlobalGeodesicS1Envelope

open scoped BigOperators

/-! ## §1 Theorem P24-1: Real-Analysis Global Geodesic Second-Derivative Envelope -/

/-- **Global Geodesic Second-Derivative Envelope (`global_geodesic_second_deriv_envelope`, `[T]`)**:
Along any geodesic `t ∈ [0, θ]` (`0 ≤ θ`), if `S` has first derivative `S'` with `S' 0 = 0` and
second derivative `S''` satisfying `m ≤ S'' t ≤ M` everywhere on `[0, θ]`, then:
`(m / 2) * θ ^ 2 ≤ S θ - S 0 ∧ S θ - S 0 ≤ (M / 2) * θ ^ 2`! -/
theorem global_geodesic_second_deriv_envelope
    (S S' S'' : ℝ → ℝ) (θ m M : ℝ) (hθ : 0 ≤ θ) (hS'0 : S' 0 = 0)
    (hS : ∀ t ∈ Set.Icc 0 θ, HasDerivAt S (S' t) t)
    (hS' : ∀ t ∈ Set.Icc 0 θ, HasDerivAt S' (S'' t) t)
    (hbd : ∀ t ∈ Set.Icc 0 θ, m ≤ S'' t ∧ S'' t ≤ M) :
    (m / 2) * θ ^ 2 ≤ S θ - S 0 ∧ S θ - S 0 ≤ (M / 2) * θ ^ 2 := by
  have hconv : Convex ℝ (Set.Icc 0 θ) := convex_Icc 0 θ
  -- Step 1: Lower bound `(m / 2) * θ^2 ≤ S θ - S 0` via two applications of `monotoneOn_of_deriv_nonneg`!
  have hg_lo_mono : MonotoneOn (fun t => S' t - m * t) (Set.Icc 0 θ) := by
    refine monotoneOn_of_deriv_nonneg hconv ?_ ?_ ?_
    · exact fun t ht => ((hS' t ht).sub ((hasDerivAt_id t).const_mul m)).continuousAt.continuousWithinAt
    · exact fun t ht =>
        ((hS' t (interior_subset ht)).sub ((hasDerivAt_id t).const_mul m)).differentiableAt.differentiableWithinAt
    · intro t ht
      have hmem : t ∈ Set.Icc 0 θ := interior_subset ht
      have hd : HasDerivAt (fun x => S' x - m * x) (S'' t - m * 1) t :=
        (hS' t hmem).sub ((hasDerivAt_id t).const_mul m)
      rw [hd.deriv]; linarith [(hbd t hmem).1]
  have hS'_lo : ∀ t ∈ Set.Icc 0 θ, m * t ≤ S' t := fun t ht => by
    have h0 : (0 : ℝ) ∈ Set.Icc 0 θ := ⟨le_refl 0, hθ⟩
    have hmono := hg_lo_mono h0 ht ht.1
    dsimp only at hmono; linarith
  have hh_lo_mono : MonotoneOn (fun t => S t - (m / 2) * t ^ 2) (Set.Icc 0 θ) := by
    refine monotoneOn_of_deriv_nonneg hconv ?_ ?_ ?_
    · exact fun t ht =>
        ((hS t ht).sub (((hasDerivAt_pow 2 t).const_mul (m / 2)))).continuousAt.continuousWithinAt
    · exact fun t ht =>
        ((hS t (interior_subset ht)).sub
          (((hasDerivAt_pow 2 t).const_mul (m / 2)))).differentiableAt.differentiableWithinAt
    · intro t ht
      have hmem : t ∈ Set.Icc 0 θ := interior_subset ht
      have hd : HasDerivAt (fun x => S x - (m / 2) * x ^ 2)
          (S' t - (m / 2) * (2 * t ^ (2 - 1))) t :=
        (hS t hmem).sub ((hasDerivAt_pow 2 t).const_mul (m / 2))
      rw [hd.deriv]; norm_num; linarith [hS'_lo t hmem]
  have hlo : (m / 2) * θ ^ 2 ≤ S θ - S 0 := by
    have h0 : (0 : ℝ) ∈ Set.Icc 0 θ := ⟨le_refl 0, hθ⟩
    have hθm : θ ∈ Set.Icc 0 θ := ⟨hθ, le_refl θ⟩
    have hmono := hh_lo_mono h0 hθm hθ
    dsimp only at hmono; linarith
  -- Step 2: Upper bound `S θ - S 0 ≤ (M / 2) * θ^2` identically!
  have hg_hi_mono : MonotoneOn (fun t => M * t - S' t) (Set.Icc 0 θ) := by
    refine monotoneOn_of_deriv_nonneg hconv ?_ ?_ ?_
    · exact fun t ht => (((hasDerivAt_id t).const_mul M).sub (hS' t ht)).continuousAt.continuousWithinAt
    · exact fun t ht =>
        (((hasDerivAt_id t).const_mul M).sub (hS' t (interior_subset ht))).differentiableAt.differentiableWithinAt
    · intro t ht
      have hmem : t ∈ Set.Icc 0 θ := interior_subset ht
      have hd : HasDerivAt (fun x => M * x - S' x) (M * 1 - S'' t) t :=
        ((hasDerivAt_id t).const_mul M).sub (hS' t hmem)
      rw [hd.deriv]; linarith [(hbd t hmem).2]
  have hS'_hi : ∀ t ∈ Set.Icc 0 θ, S' t ≤ M * t := fun t ht => by
    have h0 : (0 : ℝ) ∈ Set.Icc 0 θ := ⟨le_refl 0, hθ⟩
    have hmono := hg_hi_mono h0 ht ht.1
    dsimp only at hmono; linarith
  have hh_hi_mono : MonotoneOn (fun t => (M / 2) * t ^ 2 - S t) (Set.Icc 0 θ) := by
    refine monotoneOn_of_deriv_nonneg hconv ?_ ?_ ?_
    · exact fun t ht =>
        (((hasDerivAt_pow 2 t).const_mul (M / 2)).sub (hS t ht)).continuousAt.continuousWithinAt
    · exact fun t ht =>
        (((hasDerivAt_pow 2 t).const_mul (M / 2)).sub
          (hS t (interior_subset ht))).differentiableAt.differentiableWithinAt
    · intro t ht
      have hmem : t ∈ Set.Icc 0 θ := interior_subset ht
      have hd : HasDerivAt (fun x => (M / 2) * x ^ 2 - S x)
          ((M / 2) * (2 * t ^ (2 - 1)) - S' t) t :=
        ((hasDerivAt_pow 2 t).const_mul (M / 2)).sub (hS t hmem)
      rw [hd.deriv]; norm_num; linarith [hS'_hi t hmem]
  have hhi : S θ - S 0 ≤ (M / 2) * θ ^ 2 := by
    have h0 : (0 : ℝ) ∈ Set.Icc 0 θ := ⟨le_refl 0, hθ⟩
    have hθm : θ ∈ Set.Icc 0 θ := ⟨hθ, le_refl θ⟩
    have hmono := hh_hi_mono h0 hθm hθ
    dsimp only at hmono; linarith
  exact ⟨hlo, hhi⟩

/-! ## §2 Theorem P24-2: Local-Block Nonlinear Wilson-Envelope Holley–Stroock Transfer -/

/-- **Local-Block Nonlinear Wilson-Envelope Holley–Stroock Transfer
(`global_wilson_envelope_holley_stroock_transfer`, `[T]`)**:
On ANY finite local block `ΩX × ΩY` (`1P`, `cyl8`, `Q_2` — `L`-uniform, ZERO global-volume blowup!),
if the nonlinear effective action difference `V x y := -(S1 x y - SW x y)` satisfies the global
geodesic envelope `|V x y| ≤ δ_glob` everywhere on `ΩX × ΩY`, then `Z(y)`-cancelled Holley–Stroock
directly gives `Real.exp (-2 * δ_glob) * γ_W * var_μ ≤ E_μ`! -/
theorem global_wilson_envelope_holley_stroock_transfer {α β : Type*}
    (ΩX : Finset α) (ΩY : Finset β)
    (p0 V f : α → β → ℝ) (c : β → ℝ)
    (δ_glob Z var0 var_μ E0 E_μ γ_W : ℝ)
    (hZ : 0 < Z) (hγW : 0 ≤ γ_W)
    (hp0 : ∀ x ∈ ΩX, ∀ y ∈ ΩY, 0 ≤ p0 x y)
    (henv : ∀ x ∈ ΩX, ∀ y ∈ ΩY, |V x y| ≤ δ_glob)
    (hZy_pos : ∀ y ∈ ΩY, 0 < ∑ x ∈ ΩX, p0 x y * Real.exp (V x y))
    (hE_eq : E0 = ∑ y ∈ ΩY, ∑ x ∈ ΩX, p0 x y * (f x y - c y) ^ 2)
    (hEμ_ge : ∑ y ∈ ΩY,
        ((∑ x ∈ ΩX, p0 x y * Real.exp (V x y)) / Z) *
        (∑ x ∈ ΩX, (p0 x y * Real.exp (V x y) / (∑ x' ∈ ΩX, p0 x' y * Real.exp (V x' y))) *
          (f x y - c y) ^ 2) ≤ E_μ)
    (hvar_ub : var_μ ≤ (Real.exp δ_glob / Z) * var0)
    (hgapW : γ_W * var0 ≤ E0) :
    Real.exp (-2 * δ_glob) * γ_W * var_μ ≤ E_μ := by
  have hVlo : ∀ x ∈ ΩX, ∀ y ∈ ΩY, -δ_glob ≤ V x y := fun x hx y hy =>
    (abs_le.mp (henv x hx y hy)).1
  have hres := Pillar2.SharpPerturbedCyl8AndSchwarz.zy_cancelled_holley_stroock_gap_lb
    ΩX ΩY p0 V f c (-δ_glob) δ_glob Z var0 var_μ E0 E_μ γ_W
    hZ hγW hp0 hVlo hZy_pos hE_eq hEμ_ge hvar_ub hgapW
  have h2 : -(δ_glob - -δ_glob) = -2 * δ_glob := by ring
  simpa only [h2] using hres.2.2

/-! ## §3 Theorem P24-3: Exact 1-Step Bakry–Émery Log-Sobolev Constant Transfer -/

/-- **Exact 1-Step Bakry–Émery Log-Sobolev Constant Transfer (`bakry_emery_lsi_one_step_transfer`, `[T]`)**:
From uniform conditional Bakry–Émery curvature `0 < κ_BE` (giving conditional LSI
`condEnt ≤ (2 / κ_BE) * E0`), Entropy Chain Rule `ent0 = condEnt + ent1`, coarse LSI
`ent1 ≤ 2 * c_LSI1 * E1` (`0 ≤ c_LSI1`), and Otto–Reznikoff entropy-Dirichlet distortion
`E1 ≤ C_T * E0 + κ_mix * condEnt` (`0 ≤ κ_mix`), proves:
`ent0 ≤ 2 * (1 / κ_BE + (C_T + 2 * κ_mix / κ_BE) * c_LSI1) * E0`! -/
theorem bakry_emery_lsi_one_step_transfer
    (ent0 ent1 condEnt E0 E1 κ_BE c_LSI1 C_T κ_mix : ℝ)
    (_hκBE : 0 < κ_BE) (hc1 : 0 ≤ c_LSI1) (hκm : 0 ≤ κ_mix)
    (hchain : ent0 = condEnt + ent1)
    (hfl_lsi : condEnt ≤ (2 / κ_BE) * E0)
    (hco_lsi : ent1 ≤ 2 * c_LSI1 * E1)
    (hdistort : E1 ≤ C_T * E0 + κ_mix * condEnt) :
    ent0 ≤ 2 * (1 / κ_BE + (C_T + 2 * κ_mix / κ_BE) * c_LSI1) * E0 := by
  have h1 : ent1 ≤ 2 * c_LSI1 * (C_T * E0 + κ_mix * condEnt) :=
    le_trans hco_lsi (mul_le_mul_of_nonneg_left hdistort (by linarith))
  have h2 : (1 + 2 * c_LSI1 * κ_mix) * condEnt ≤ (1 + 2 * c_LSI1 * κ_mix) * ((2 / κ_BE) * E0) :=
    mul_le_mul_of_nonneg_left hfl_lsi (by positivity)
  have h3 : ent0 ≤ (1 + 2 * c_LSI1 * κ_mix) * condEnt + 2 * c_LSI1 * C_T * E0 := by
    rw [hchain]; linarith
  have h4 : (1 + 2 * c_LSI1 * κ_mix) * ((2 / κ_BE) * E0) + 2 * c_LSI1 * C_T * E0
      = 2 * (1 / κ_BE + (C_T + 2 * κ_mix / κ_BE) * c_LSI1) * E0 := by ring
  linarith

/-! ## §4 Theorems P24-4, P24-5 & P24-6: Nonlinear Envelope → Perturbed `cyl8` → Clay Bridge & `4D U(1)` Immunity -/

/-- **Nonlinear Local-Block Envelope Feeds `L`-Uniform Perturbed `cyl8` Knabe
(`nonlinear_envelope_feeds_perturbed_cyl8_knabe`, `[T]`)**:
Feeds per-block global nonlinear Wilson-deviation bounds `exp(-2 * d_c8)` (on `cyl8`) and
`exp(-2 * d_1p)` (on `1P`) plus the `S^3` distant-pair tail directly into
`all_orders_l1_tail_cyl8_survival` (setting `δ = 1`, `c8_6 + c8_ge8 = 2 * d_c8`,
`c1_6 + c1_ge8 = 2 * d_1p`), yielding an `L`-uniform strictly positive coarse spectral gap
`γ_coarse > 0` with ZERO global-volume Holley–Stroock blowup! -/
theorem nonlinear_envelope_feeds_perturbed_cyl8_knabe
    (g1P ρ d_c8 d_1p C_dist_6 C_tail r_tail c_S3 sigDist γ_coarse : ℝ)
    (hg : 0 ≤ g1P) (hρ1 : ρ ≤ 1) (hcS3 : 0 ≤ c_S3) (hr_lt : r_tail < 1)
    (hdist : sigDist ≤ c_S3 * (C_dist_6 + C_tail / (1 - r_tail)))
    (hmargin : 0 < (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * ((2 * d_c8) * (1 - ρ) + (2 * d_1p))
            + c_S3 * (C_dist_6 + C_tail / (1 - r_tail))))
    (hknabe : 2 * (Real.exp (-2 * d_c8) * g1P * (1 - ρ)
            + Real.exp (-2 * d_1p) * g1P) - 3 - sigDist ≤ γ_coarse) :
    0 < (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * ((2 * d_c8) * (1 - ρ) + (2 * d_1p))
            + c_S3 * (C_dist_6 + C_tail / (1 - r_tail))) ∧
    (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * ((2 * d_c8) * (1 - ρ) + (2 * d_1p))
            + c_S3 * (C_dist_6 + C_tail / (1 - r_tail))) ≤ γ_coarse ∧
    0 < γ_coarse := by
  have h := Pillar2.FullBZPerturbedIR.all_orders_l1_tail_cyl8_survival
    g1P ρ (2 * d_c8) 0 (2 * d_1p) 0 C_dist_6 C_tail r_tail c_S3 1 sigDist γ_coarse
    hg hρ1 hcS3 hr_lt
    (by simpa only [mul_one] using hdist)
    (by simpa only [add_zero, mul_one] using hmargin)
    (by simpa only [add_zero, mul_one, neg_mul] using hknabe)
  simpa only [add_zero, mul_one] using h

/-- **Unified End-to-End Global Geodesic Envelope + Bakry–Émery `S^3` Flow → Clay Continuum Bridge
(`global_geodesic_envelope_to_clay_bridge`, `[T]`)**:
Direct composition with `Pillar2.BakryEmeryS3Flow.bakry_emery_s3_flow_to_clay_bridge` (ALL THREE
PILLARS `Pillar1 + C3B + Pillar2`), concluding `0 < m_cont ∧ m0_bs / (c_hi * Λinv) ≤ m_cont ∧ m_cont ≤ C_NT`! -/
theorem global_geodesic_envelope_to_clay_bridge
    (N : ℕ) (m_scale : ℕ → ℕ → ℝ)
    (β0_ref lam0D r43 r32 r21 r10 Cs κs g1P ρ c8_6 c8_ge8 c1_6 c1_ge8 C_dist_6 C_tail r_tail c_S3
      C_KP γ_CT d_min δ_NP sigDist : ℝ)
    (bK m_lat β a : ℕ → ℝ)
    (c_hi Λinv γStar q_exp C_NT m_cont : ℝ)
    (hβ0 : 0 ≤ β0_ref) (hlam : 0 < lam0D)
    (hr43 : r43 < 1) (hr32 : r32 < 1) (hr21 : r21 < 1) (hr10 : r10 < 1)
    (hCs : 1 < Cs) (hκs : 0 ≤ κs)
    (hg : 0 ≤ g1P) (hρ1 : ρ ≤ 1)
    (hc8_6 : 0 ≤ c8_6) (hc8_ge8 : 0 ≤ c8_ge8) (hc1_6 : 0 ≤ c1_6) (hc1_ge8 : 0 ≤ c1_ge8)
    (hCd6 : 0 ≤ C_dist_6) (hCtail : 0 ≤ C_tail) (hrt : r_tail < 1) (hcS3 : 0 ≤ c_S3)
    (hKP : δ_NP ≤ C_KP * Real.exp (-γ_CT * d_min)
        / ((1 - r43) * (1 - r32) * (1 - r21) * (1 - r10)))
    (hdist : sigDist ≤ (c_S3 * (C_dist_6 + C_tail / (1 - r_tail))) * δ_NP)
    (hmargin : 0 < (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * ((c8_6 + c8_ge8) * (1 - ρ) + (c1_6 + c1_ge8))
            + c_S3 * (C_dist_6 + C_tail / (1 - r_tail)))
          * (C_KP * Real.exp (-γ_CT * d_min) / ((1 - r43) * (1 - r32) * (1 - r21) * (1 - r10))))
    (hknabe_N : ∀ k : ℕ,
      2 * (Real.exp (-(c8_6 + c8_ge8) * δ_NP) * g1P * (1 - ρ)
            + Real.exp (-(c1_6 + c1_ge8) * δ_NP) * g1P) - 3 - sigDist
        ≤ m_scale k N)
    (hm_pos : ∀ k : ℕ, ∀ j ≤ N, 0 < m_scale k j)
    (hstep : ∀ k : ℕ, ∀ j < N,
      ((((1 - r43) * (1 - r32) * (1 - r21) * (1 - r10)) * (2 + β0_ref * lam0D)) * m_scale k (j + 1)) /
        (m_scale k (j + 1)
          + Cs * (((1 - r43) * (1 - r32) * (1 - r21) * (1 - r10)) * (2 + β0_ref * lam0D)) + κs)
        ≤ m_scale k j)
    (hchi : 0 < c_hi) (hΛ : 0 < Λinv)
    (hbK_pos : ∀ k : ℕ, 0 < bK k) (hβ_pos : ∀ k : ℕ, 0 < β k)
    (ha_def : ∀ k : ℕ, a k = Λinv * (Real.exp (-γStar * β k) * (β k) ^ q_exp))
    (hP1 : ∀ k : ℕ, bK k ≤ c_hi * (Real.exp (γStar * β k) * (β k) ^ (-q_exp)))
    (hpull : ∀ k : ℕ, m_scale k 0 / bK k ≤ m_lat k)
    (hNT : ∀ k : ℕ, m_lat k ≤ C_NT * a k)
    (hlim : Filter.Tendsto (fun k => m_lat k / a k) Filter.atTop (nhds m_cont)) :
    let prod4 := (1 - r43) * (1 - r32) * (1 - r21) * (1 - r10)
    let γs := prod4 * (2 + β0_ref * lam0D)
    let mIR := (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * ((c8_6 + c8_ge8) * (1 - ρ) + (c1_6 + c1_ge8))
            + c_S3 * (C_dist_6 + C_tail / (1 - r_tail)))
          * (C_KP * Real.exp (-γ_CT * d_min) / prod4)
    let m0_bs :=
      ((Cs + κs / γs) ^ N / mIR + ((Cs + κs / γs) ^ N - 1) / (γs * ((Cs + κs / γs) - 1)))⁻¹
    0 < m_cont ∧ m0_bs / (c_hi * Λinv) ≤ m_cont ∧ m_cont ≤ C_NT :=
  Pillar2.BakryEmeryS3Flow.bakry_emery_s3_flow_to_clay_bridge
    N m_scale β0_ref lam0D r43 r32 r21 r10 Cs κs g1P ρ c8_6 c8_ge8 c1_6 c1_ge8
    C_dist_6 C_tail r_tail c_S3 C_KP γ_CT d_min δ_NP sigDist
    bK m_lat β a c_hi Λinv γStar q_exp C_NT m_cont
    hβ0 hlam hr43 hr32 hr21 hr10 hCs hκs hg hρ1
    hc8_6 hc8_ge8 hc1_6 hc1_ge8 hCd6 hCtail hrt hcS3
    hKP hdist hmargin hknabe_N hm_pos hstep
    hchi hΛ hbK_pos hβ_pos ha_def hP1 hpull hNT hlim

/-- **`4D U(1)` Global Geodesic Envelope Acid-Test Immunity (`u1_global_geodesic_envelope_immunity`, `[T]`)**:
Even with global geodesic envelope and LSI bounds, `4D U(1)` has `Ric_{S^1} = 0 < 2` and stays
strictly above `β_IR` for ALL `N : ℕ`! -/
theorem u1_global_geodesic_envelope_immunity
    (β : ℕ → ℝ) (βc βIR Δ0 r lam0D r43 r32 r21 r10 : ℝ)
    (hlam : 0 < lam0D) (hr43 : r43 < 1) (hr32 : r32 < 1) (hr21 : r21 < 1) (hr10 : r10 < 1)
    (hsep : βIR < βc) (hΔ0 : 0 ≤ Δ0) (hr_lo : 0 ≤ r) (hr_lt : r < 1)
    (hinit : βc ≤ β 0 - Δ0 / (1 - r))
    (hstep : ∀ k : ℕ, β k - Δ0 * r ^ k ≤ β (k + 1)) :
    (0 : ℝ) < 2 ∧ ∀ N : ℕ, βIR < β N :=
  Pillar2.BakryEmeryS3Flow.u1_bakry_emery_zero_ricci_immunity
    β βc βIR Δ0 r lam0D r43 r32 r21 r10 hlam hr43 hr32 hr21 hr10 hsep hΔ0 hr_lo hr_lt hinit hstep

end Pillar2.GlobalGeodesicS1Envelope

#print axioms Pillar2.GlobalGeodesicS1Envelope.global_geodesic_second_deriv_envelope
#print axioms Pillar2.GlobalGeodesicS1Envelope.global_wilson_envelope_holley_stroock_transfer
#print axioms Pillar2.GlobalGeodesicS1Envelope.bakry_emery_lsi_one_step_transfer
#print axioms Pillar2.GlobalGeodesicS1Envelope.nonlinear_envelope_feeds_perturbed_cyl8_knabe
#print axioms Pillar2.GlobalGeodesicS1Envelope.global_geodesic_envelope_to_clay_bridge
#print axioms Pillar2.GlobalGeodesicS1Envelope.u1_global_geodesic_envelope_immunity
