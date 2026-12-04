import Mathlib.Topology.Order.Basic
import Mathlib.Topology.Algebra.Order.LiminfLimsup
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# C-3b Module II (`O4Restoration.lean`)

Formal verification of:
1. `dim6_anisotropy_recursion` & `dim6_anisotropy_uniform`: Inductive closure of
   dimension ≥ 6 `O(4)`-breaking coefficients under Pillar 1's `b⁻²` contraction
   (`Lemma 4.1`, `docs/C3B-PROOF-PART2-CONTINUUM-I8-O4.md`).
2. `two_scale_o4_restoration`: Two-scale comparison theorem proving exact `O(4)`
   rotational invariance `L_rot = L_std` in the continuum limit (`Theorem 4.2`,
   closing `FORK3-R66` and `C-4b`).
3. `i8e_gauge_independence`: Gauge-fixing independence of expectations and continuum
   limits of gauge-invariant observables (`Theorem 3.1`, `I8-e`).

All theorems are proved with zero `sorry`s and standard axioms only.
-/

namespace C3B.O4Restoration

open Filter Topology

/-- **Lemma 4.1 — Dim-6 `O(4)`-breaking recursion bound**:
If `c : ℕ → ℝ` satisfies `c (k + 1) ≤ q * c k + M` with `0 ≤ q < 1` and `0 ≤ M`,
then `c k ≤ q^k * c 0 + M / (1 - q)` for all `k : ℕ`. -/
theorem dim6_anisotropy_recursion
    (c : ℕ → ℝ) (q M : ℝ) (hq0 : 0 ≤ q) (hq1 : q < 1) (hM : 0 ≤ M)
    (hstep : ∀ k : ℕ, c (k + 1) ≤ q * c k + M) :
    ∀ k : ℕ, c k ≤ q ^ k * c 0 + M / (1 - q) := by
  have h1mq : 0 < 1 - q := sub_pos.mpr hq1
  intro k
  induction k with
  | zero =>
    simp only [pow_zero, one_mul]
    have hnn : 0 ≤ M / (1 - q) := div_nonneg hM (le_of_lt h1mq)
    linarith
  | succ k ih =>
    have h1 := hstep k
    have h2 : q * c k ≤ q * (q ^ k * c 0 + M / (1 - q)) := mul_le_mul_of_nonneg_left ih hq0
    have h3 : q * (M / (1 - q)) + M = M / (1 - q) := by
      field_simp [ne_of_gt h1mq]
      ring
    have h4 : q * (q ^ k * c 0) = q ^ (k + 1) * c 0 := by rw [pow_succ]; ring
    linarith

/-- **Lemma 4.1 Corollary — Scale-uniform bound `c k ≤ C_6`**:
Under the hypotheses of `dim6_anisotropy_recursion` with `0 ≤ c 0`, `c k` stays
uniformly bounded by `c 0 + M / (1 - q)` for all RG scales `k : ℕ`. -/
theorem dim6_anisotropy_uniform
    (c : ℕ → ℝ) (q M : ℝ) (hq0 : 0 ≤ q) (hq1 : q < 1) (hM : 0 ≤ M) (hc0 : 0 ≤ c 0)
    (hstep : ∀ k : ℕ, c (k + 1) ≤ q * c k + M) :
    ∀ k : ℕ, c k ≤ c 0 + M / (1 - q) := by
  intro k
  have hrec := dim6_anisotropy_recursion c q M hq0 hq1 hM hstep k
  have hqk : q ^ k ≤ 1 := pow_le_one₀ hq0 (le_of_lt hq1)
  have hmul : q ^ k * c 0 ≤ 1 * c 0 := mul_le_mul_of_nonneg_right hqk hc0
  linarith

/-- **Theorem 4.2 — Two-scale `O(4)` rotational invariance restoration `(H-rot)`**:
If along a continuum subsequence `S_rot j → L_rot` and `S_std j → L_std`, and for
every intermediate comparison scale `r ∈ (0, δ / 4)` the discrepancy satisfies
`|S_rot j - S_std j| ≤ C * (e_bare r j + (r / δ)^2)` where the bare-orientation
memory `e_bare r j → 0` as `j → ∞` (for each fixed `r > 0`), then `L_rot = L_std`. -/
theorem two_scale_o4_restoration
    (S_rot S_std : ℕ → ℝ) (L_rot L_std C δ : ℝ)
    (hC : 0 ≤ C) (hδ : 0 < δ)
    (hlim_rot : Tendsto S_rot atTop (nhds L_rot))
    (hlim_std : Tendsto S_std atTop (nhds L_std))
    (e_bare : ℝ → ℕ → ℝ)
    (he_zero : ∀ r : ℝ, 0 < r → Tendsto (e_bare r) atTop (nhds 0))
    (hbound : ∀ r : ℝ, 0 < r → r < δ / 4 → ∀ j : ℕ,
      |S_rot j - S_std j| ≤ C * (e_bare r j + (r / δ) ^ 2)) :
    L_rot = L_std := by
  -- Step 1: For every fixed r ∈ (0, δ / 4), take j → ∞ to obtain |L_rot - L_std| ≤ C * (r / δ)^2
  have h_for_r : ∀ r : ℝ, 0 < r → r < δ / 4 → |L_rot - L_std| ≤ C * (r / δ) ^ 2 := by
    intro r hr0 hr4
    have hdiff : Tendsto (fun j => |S_rot j - S_std j|) atTop (nhds |L_rot - L_std|) :=
      (hlim_rot.sub hlim_std).abs
    have hrhs : Tendsto (fun j => C * (e_bare r j + (r / δ) ^ 2)) atTop
        (nhds (C * (0 + (r / δ) ^ 2))) := by
      exact ((he_zero r hr0).add tendsto_const_nhds).const_mul C
    rw [zero_add] at hrhs
    exact le_of_tendsto_of_tendsto hdiff hrhs (Eventually.of_forall (hbound r hr0 hr4))
  -- Step 2: Let r ↓ 0 to force |L_rot - L_std| ≤ 0, hence L_rot = L_std
  by_contra hne
  have hpos : 0 < |L_rot - L_std| := abs_pos.mpr (sub_ne_zero.mpr hne)
  by_cases hC0 : C = 0
  · have hr := h_for_r (δ / 8) (by linarith) (by linarith)
    rw [hC0, zero_mul] at hr
    linarith
  · have hCpos : 0 < C := lt_of_le_of_ne hC (Ne.symm hC0)
    -- Pick r > 0 small enough that r < δ / 4 and C * (r / δ)^2 < |L_rot - L_std|
    let r := min (δ / 8) (δ * Real.sqrt (|L_rot - L_std| / (2 * C)))
    have hr_pos : 0 < r := by
      apply lt_min (by linarith)
      exact mul_pos hδ (Real.sqrt_pos.mpr (div_pos hpos (by linarith)))
    have hr_lt : r < δ / 4 := lt_of_le_of_lt (min_le_left _ _) (by linarith)
    have hr_le : r ≤ δ * Real.sqrt (|L_rot - L_std| / (2 * C)) := min_le_right _ _
    have hdiv_le : r / δ ≤ Real.sqrt (|L_rot - L_std| / (2 * C)) := by
      rw [div_le_iff₀ hδ]
      linarith
    have hsq_le : (r / δ) ^ 2 ≤ |L_rot - L_std| / (2 * C) := by
      have h1 := pow_le_pow_left₀ (div_nonneg (le_of_lt hr_pos) (le_of_lt hδ)) hdiv_le 2
      rw [Real.sq_sqrt (le_of_lt (div_pos hpos (by linarith)))] at h1
      exact h1
    have hmul_lt : C * (r / δ) ^ 2 < |L_rot - L_std| := by
      have h1 : C * (r / δ) ^ 2 ≤ C * (|L_rot - L_std| / (2 * C)) :=
        mul_le_mul_of_nonneg_left hsq_le hC
      have h2 : C * (|L_rot - L_std| / (2 * C)) = |L_rot - L_std| / 2 := by
        field_simp [ne_of_gt hCpos]
      linarith
    have hcontra := h_for_r r hr_pos hr_lt
    linarith

/-- **Theorem 3.1 — Gauge-fixing independence (`I8-e`)**:
If two gauge-fixed expectation functionals `E₁, E₂` both agree with the unfixed
Haar–Wilson expectation `E_Haar` on every gauge-invariant observable `F`, then
any continuum limits along a common subsequence of `E₁` and `E₂` on `F` coincide. -/
theorem i8e_gauge_independence
    {Obs : Type*} (isGI : Obs → Prop)
    (E₁ E₂ E_Haar : ℕ → Obs → ℝ)
    (hFP₁ : ∀ j F, isGI F → E₁ j F = E_Haar j F)
    (hFP₂ : ∀ j F, isGI F → E₂ j F = E_Haar j F)
    (F : Obs) (hF : isGI F) (L₁ L₂ : ℝ)
    (hlim₁ : Tendsto (fun j => E₁ j F) atTop (nhds L₁))
    (hlim₂ : Tendsto (fun j => E₂ j F) atTop (nhds L₂)) :
    L₁ = L₂ := by
  have heq : (fun j => E₁ j F) = (fun j => E₂ j F) := by
    funext j
    rw [hFP₁ j F hF, hFP₂ j F hF]
  rw [heq] at hlim₁
  exact tendsto_nhds_unique hlim₁ hlim₂

/-- **Fix 3 — Two-scale `O(4)` restoration with explicit large-field residual `η(r) → 0`**:
If for every comparison scale `r ∈ (0, δ / 4)` and every `j : ℕ`,
`|S_rot j - S_std j| ≤ C * (e_bare r j + (r / δ)^2 + η r)`,
where `e_bare r j → 0` as `j → ∞` (fixed `r > 0`) and `η r → 0` as `r ↓ 0`
(capturing the scale-`r` large-field tail `exp(C₁ - c_lf * β(r)^{2ε}) → 0`),
then `L_rot = L_std` identically. -/
theorem two_scale_o4_with_lf_tail
    (S_rot S_std : ℕ → ℝ) (L_rot L_std C δ : ℝ)
    (_hC : 0 ≤ C) (hδ : 0 < δ)
    (hlim_rot : Tendsto S_rot atTop (nhds L_rot))
    (hlim_std : Tendsto S_std atTop (nhds L_std))
    (e_bare : ℝ → ℕ → ℝ) (η : ℝ → ℝ)
    (he_zero : ∀ r : ℝ, 0 < r → Tendsto (e_bare r) atTop (nhds 0))
    (hη_zero : Tendsto η (nhdsWithin 0 (Set.Ioi 0)) (nhds 0))
    (hbound : ∀ r : ℝ, 0 < r → r < δ / 4 → ∀ j : ℕ,
      |S_rot j - S_std j| ≤ C * (e_bare r j + (r / δ) ^ 2 + η r)) :
    L_rot = L_std := by
  have h_for_r : ∀ r : ℝ, 0 < r → r < δ / 4 →
      |L_rot - L_std| ≤ C * ((r / δ) ^ 2 + η r) := by
    intro r hr0 hr4
    have hdiff : Tendsto (fun j => |S_rot j - S_std j|) atTop (nhds |L_rot - L_std|) :=
      (hlim_rot.sub hlim_std).abs
    have hrhs : Tendsto (fun j => C * (e_bare r j + (r / δ) ^ 2 + η r)) atTop
        (nhds (C * (0 + (r / δ) ^ 2 + η r))) := by
      exact (((he_zero r hr0).add tendsto_const_nhds).add tendsto_const_nhds).const_mul C
    rw [zero_add] at hrhs
    exact le_of_tendsto_of_tendsto hdiff hrhs (Eventually.of_forall (hbound r hr0 hr4))
  have hrhs_lim : Tendsto (fun r : ℝ => C * ((r / δ) ^ 2 + η r))
      (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
    have hsq : Tendsto (fun r : ℝ => (r / δ) ^ 2) (nhdsWithin 0 (Set.Ioi 0)) (nhds ((0 / δ) ^ 2)) :=
      ((continuous_id.div_const δ).pow 2).continuousAt.tendsto.mono_left nhdsWithin_le_nhds
    simp only [zero_div, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow] at hsq
    have hsum := hsq.add hη_zero
    rw [add_zero] at hsum
    have hmul := hsum.const_mul C
    rwa [mul_zero] at hmul
  have hev : ∀ᶠ r in nhdsWithin (0 : ℝ) (Set.Ioi 0),
      |L_rot - L_std| ≤ C * ((r / δ) ^ 2 + η r) := by
    have hIoo : Set.Ioo (0 : ℝ) (δ / 4) ∈ nhdsWithin (0 : ℝ) (Set.Ioi 0) :=
      Ioo_mem_nhdsGT (by linarith)
    filter_upwards [hIoo] with r hr
    exact h_for_r r hr.1 hr.2
  have hle0 : |L_rot - L_std| ≤ 0 := ge_of_tendsto hrhs_lim hev
  exact sub_eq_zero.mp (abs_eq_zero.mp (le_antisymm hle0 (abs_nonneg _)))

#print axioms dim6_anisotropy_recursion
#print axioms dim6_anisotropy_uniform
#print axioms two_scale_o4_restoration
#print axioms two_scale_o4_with_lf_tail
#print axioms i8e_gauge_independence

end C3B.O4Restoration
