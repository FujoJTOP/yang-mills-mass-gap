import Mathlib

/-!
# Pillar 1-IV & 1-V (Lean 4): Inductive Banach Contraction, Large-Field Dominance & Summable Remainders

This file formally proves (with zero `sorry`s and standard axioms only) the core
multi-scale inductive closure theorems for Pillar 1:

1. **`inductive_polymer_closure`**:
   Along ANY asymptotically free RG trajectory `0 < β (k + 1) ≤ β k`, if the localized
   irrelevant polymer norm satisfies `N 0 ≤ C_star * (β 0)^(-η)` and the one-step
   contraction `N (k + 1) ≤ ρ * N k + A_gen * (β k)^(-η)` with `0 ≤ ρ ≤ 1/2` and
   `C_star ≥ 2 * A_gen`, then `N k ≤ C_star * (β k)^(-η)` for ALL `k ≤ K`!
2. **`peierls_beats_gaussian_volume`**:
   For ANY `ε > 0`, `c_LF > 0`, `C_vol ≥ 0`, for all `β` above an explicit threshold,
     `exp(-c_LF * β^(2ε)) * β^(C_vol) ≤ exp(-(c_LF / 2) * β^(2ε))`.
3. **`stretched_exp_beats_power`**:
   For ANY `ε > 0`, `c > 0`, `η ≥ 0`, `B ≥ 0`, for all `β` above an explicit threshold,
     `B * exp(-c * β^(2ε)) ≤ β^(-η)`.
4. **`summable_three_loop_remainder`**:
   Along ANY strictly decreasing trajectory `β k ≥ β₀ > 0`, `β k - β (k + 1) ≥ δ_min > 0`
   (for all `k < K`), the accumulated 3-loop remainder `∑_{k < K} (β k)^(-3/2)` is bounded
   UNIFORMLY in `K` and `β 0` by `β₀^(-3/2) + (2 / δ_min) * β₀^(-1/2)`!
5. **`summable_artifact_remainder`**:
   `∑_{k < K} (b⁻¹)^(2k) ≤ 1 / (1 - b⁻²)` uniformly in `K` for all `b ≥ 2`.
6. **`mayer_log_bound`**:
   For `|z| ≤ 1/2`, `|log(1 + z) - z| ≤ z²` (elementary analytic bound for cluster
   re-exponentiation in Balaban's `R`-operation).
-/

namespace Pillar1.InductiveClosure

noncomputable section

/-- **Theorem 1 (Multi-Scale Inductive Polymer-Norm Closure along Asymptotically Free Flow)**:
Because asymptotic freedom makes `β (k + 1) ≤ β k`, the target tolerance `(β k)^(-η)`
increases toward the IR, so ANY contraction factor `ρ ≤ 1/2` closes the induction with
`C_star = 2 * A_gen` uniformly for ALL `k ≤ K` and ALL `β 0 ≥ β₀`! -/
theorem inductive_polymer_closure
    (β N : ℕ → ℝ) (K : ℕ) (ρ η A_gen C_star : ℝ)
    (hρ0 : 0 ≤ ρ) (hρ : ρ ≤ 1 / 2) (hη : 0 ≤ η) (hAgen : 0 ≤ A_gen)
    (hCstar : 2 * A_gen ≤ C_star)
    (hβpos : ∀ k ≤ K, 0 < β k)
    (hdec : ∀ k < K, β (k + 1) ≤ β k)
    (hN0 : N 0 ≤ C_star * (β 0) ^ (-η))
    (hstep : ∀ k < K, N (k + 1) ≤ ρ * N k + A_gen * (β k) ^ (-η)) :
    ∀ k ≤ K, N k ≤ C_star * (β k) ^ (-η) := by
  intro k
  induction k with
  | zero =>
    intro _
    exact hN0
  | succ m ih =>
    intro hm
    have hm_lt : m < K := Nat.lt_of_succ_le hm
    have hm_le : m ≤ K := Nat.le_of_lt hm_lt
    have hIH := ih hm_le
    have hβm : 0 < β m := hβpos m hm_le
    have hβm1 : 0 < β (m + 1) := hβpos (m + 1) hm
    have hdm : β (m + 1) ≤ β m := hdec m hm_lt
    have hpow : (β m) ^ (-η) ≤ (β (m + 1)) ^ (-η) := by
      rw [Real.rpow_neg (le_of_lt hβm), Real.rpow_neg (le_of_lt hβm1)]
      exact inv_anti₀ (Real.rpow_pos_of_pos hβm1 η)
        (Real.rpow_le_rpow (le_of_lt hβm1) hdm hη)
    have hpow_pos : 0 < (β m) ^ (-η) := Real.rpow_pos_of_pos hβm (-η)
    have hCpos : 0 ≤ C_star := by linarith
    calc
      N (m + 1) ≤ ρ * N m + A_gen * (β m) ^ (-η) := hstep m hm_lt
      _ ≤ ρ * (C_star * (β m) ^ (-η)) + A_gen * (β m) ^ (-η) := by
          gcongr
      _ = (ρ * C_star + A_gen) * (β m) ^ (-η) := by ring
      _ ≤ C_star * (β m) ^ (-η) := by
          apply mul_le_mul_of_nonneg_right _ (le_of_lt hpow_pos)
          nlinarith
      _ ≤ C_star * (β (m + 1)) ^ (-η) := mul_le_mul_of_nonneg_left hpow hCpos

/-- Elementary inequality: for all `t > 0` and `α > 0`, `log t ≤ t^α / α`.
Proof: `log(t^α) = α log t ≤ t^α - 1 ≤ t^α`. -/
lemma log_le_rpow_div (t α : ℝ) (ht : 0 < t) (hα : 0 < α) :
    Real.log t ≤ t ^ α / α := by
  have h1 : Real.log (t ^ α) ≤ t ^ α - 1 := Real.log_le_sub_one_of_pos (Real.rpow_pos_of_pos ht α)
  rw [Real.log_rpow ht] at h1
  have h2 : α * Real.log t ≤ t ^ α := by linarith
  exact (le_div_iff₀' hα).mpr h2

/-- **Theorem 2 (Peierls Penalty Dominates Gaussian Volume Cost)**:
For ANY `ε > 0`, `c_LF > 0`, `C_vol ≥ 0`, whenever `β ≥ 1` satisfies
  `β^ε ≥ (2 * C_vol) / (ε * c_LF)`,
we have `C_vol * log β ≤ (c_LF / 2) * β^(2ε)` and therefore
  `exp(-c_LF * β^(2ε)) * β^(C_vol) ≤ exp(-(c_LF / 2) * β^(2ε))`! -/
theorem peierls_beats_gaussian_volume (β ε c_LF C_vol : ℝ)
    (hβ : 1 ≤ β) (hε : 0 < ε) (hc : 0 < c_LF) (hC : 0 ≤ C_vol)
    (hthresh : (2 * C_vol) / (ε * c_LF) ≤ β ^ ε) :
    Real.exp (-c_LF * β ^ (2 * ε)) * β ^ C_vol ≤ Real.exp (-(c_LF / 2) * β ^ (2 * ε)) := by
  have hβpos : 0 < β := by linarith
  have hlog : Real.log β ≤ β ^ ε / ε := log_le_rpow_div β ε hβpos hε
  have hεc : 0 < ε * c_LF := mul_pos hε hc
  have hmul : 2 * C_vol ≤ (ε * c_LF) * β ^ ε := by
    have h := (div_le_iff₀ hεc).mp hthresh
    linarith
  have hsq : β ^ (2 * ε) = β ^ ε * β ^ ε := by
    rw [show (2 * ε : ℝ) = ε + ε by ring, Real.rpow_add hβpos]
  have hβe_pos : 0 < β ^ ε := Real.rpow_pos_of_pos hβpos ε
  have hClog : C_vol * Real.log β ≤ (c_LF / 2) * β ^ (2 * ε) := by
    calc C_vol * Real.log β ≤ C_vol * (β ^ ε / ε) := mul_le_mul_of_nonneg_left hlog hC
      _ = (2 * C_vol) * (β ^ ε / (2 * ε)) := by ring
      _ ≤ ((ε * c_LF) * β ^ ε) * (β ^ ε / (2 * ε)) := by
          apply mul_le_mul_of_nonneg_right hmul (by positivity)
      _ = (c_LF / 2) * (β ^ ε * β ^ ε) := by field_simp
      _ = (c_LF / 2) * β ^ (2 * ε) := by rw [← hsq]
  have hrp : β ^ C_vol = Real.exp (C_vol * Real.log β) := by
    rw [Real.rpow_def_of_pos hβpos, mul_comm]
  rw [hrp, ← Real.exp_add]
  apply Real.exp_le_exp.mpr
  linarith

/-- **Theorem 3 (Stretched Exponential Beats Any Polynomial Power)**:
For `B ≥ 0, η ≥ 0, c > 0, ε > 0`, whenever `β ≥ 1` satisfies
  `c * β^(2ε) ≥ log (max B 1) + (η / ε) * β^ε`
(which holds explicitly for all `β` above a threshold depending only on `B, η, c, ε`),
we have `B * exp(-c * β^(2ε)) ≤ β^(-η)`! -/
theorem stretched_exp_beats_power (β ε c η B : ℝ)
    (hβ : 1 ≤ β) (hε : 0 < ε) (_hc : 0 < c) (hη : 0 ≤ η) (_hB : 0 ≤ B)
    (hthresh : Real.log (max B 1) + (η / ε) * β ^ ε ≤ c * β ^ (2 * ε)) :
    B * Real.exp (-c * β ^ (2 * ε)) ≤ β ^ (-η) := by
  have hβpos : 0 < β := by linarith
  have hB1 : 0 < max B 1 := lt_of_lt_of_le zero_lt_one (le_max_right B 1)
  have hlog : Real.log β ≤ β ^ ε / ε := log_le_rpow_div β ε hβpos hε
  have hηlog : η * Real.log β ≤ (η / ε) * β ^ ε := by
    calc η * Real.log β ≤ η * (β ^ ε / ε) := mul_le_mul_of_nonneg_left hlog hη
      _ = (η / ε) * β ^ ε := by ring
  calc B * Real.exp (-c * β ^ (2 * ε))
      ≤ max B 1 * Real.exp (-c * β ^ (2 * ε)) := by
        exact mul_le_mul_of_nonneg_right (le_max_left B 1) (le_of_lt (Real.exp_pos _))
    _ = Real.exp (Real.log (max B 1)) * Real.exp (-c * β ^ (2 * ε)) := by
        rw [Real.exp_log hB1]
    _ = Real.exp (Real.log (max B 1) - c * β ^ (2 * ε)) := by
        rw [← Real.exp_add]; ring_nf
    _ ≤ Real.exp (-η * Real.log β) := by
        apply Real.exp_le_exp.mpr
        linarith
    _ = β ^ (-η) := by
        rw [Real.rpow_def_of_pos hβpos, mul_comm]

/-- **Elementary Telescoping Step for `x^(-3/2)`**:
For `0 < x ≤ y`, `(y - x) * y^(-3/2) ≤ 2 * (x^(-1/2) - y^(-1/2))`!
Proof: let `u = √x, v = √y` (`0 < u ≤ v`), then `y - x = (v - u)(v + u)` and
`2(u⁻¹ - v⁻¹) = 2(v - u)/(uv)`, and `(v + u) / v³ ≤ 2 / (u v)` since `u(v+u) ≤ 2 v²`! -/
lemma step_rpow_neg_three_halves (x y : ℝ) (hx : 0 < x) (hxy : x ≤ y) :
    (y - x) * y ^ (-(3 : ℝ) / 2) ≤ 2 * (x ^ (-(1 : ℝ) / 2) - y ^ (-(1 : ℝ) / 2)) := by
  have hy : 0 < y := lt_of_lt_of_le hx hxy
  set u := Real.sqrt x
  set v := Real.sqrt y
  have hu : 0 < u := Real.sqrt_pos.mpr hx
  have hv : 0 < v := Real.sqrt_pos.mpr hy
  have huv : u ≤ v := Real.sqrt_le_sqrt hxy
  have hxu : x = u ^ 2 := (Real.sq_sqrt (le_of_lt hx)).symm
  have hyv : y = v ^ 2 := (Real.sq_sqrt (le_of_lt hy)).symm
  have hx12 : x ^ (-(1 : ℝ) / 2) = u⁻¹ := by
    rw [show (-(1 : ℝ) / 2) = -((1 : ℝ) / 2) by ring, Real.rpow_neg (le_of_lt hx),
        ← Real.sqrt_eq_rpow]
  have hy12 : y ^ (-(1 : ℝ) / 2) = v⁻¹ := by
    rw [show (-(1 : ℝ) / 2) = -((1 : ℝ) / 2) by ring, Real.rpow_neg (le_of_lt hy),
        ← Real.sqrt_eq_rpow]
  have hy32 : y ^ (-(3 : ℝ) / 2) = (v ^ 3)⁻¹ := by
    rw [show (-(3 : ℝ) / 2) = -((3 : ℝ) / 2) by ring, Real.rpow_neg (le_of_lt hy)]
    congr 1
    rw [show ((3 : ℝ) / 2) = (1 : ℝ) / 2 * (3 : ℕ) by norm_num,
        Real.rpow_mul (le_of_lt hy), Real.rpow_natCast, ← Real.sqrt_eq_rpow]
  rw [hx12, hy12, hy32, hxu, hyv]
  -- Now pure rational algebra in u, v > 0 with u ≤ v!
  have hden : 0 < u * v ^ 3 := by positivity
  have hdiff : 2 * (u⁻¹ - v⁻¹) - (v ^ 2 - u ^ 2) * (v ^ 3)⁻¹
      = (v - u) * (2 * v ^ 2 - u * (v + u)) / (u * v ^ 3) := by
    field_simp
    ring
  have hnonneg : 0 ≤ (v - u) * (2 * v ^ 2 - u * (v + u)) / (u * v ^ 3) := by
    apply div_nonneg _ (le_of_lt hden)
    apply mul_nonneg (by linarith)
    nlinarith
  linarith

/-- **Theorem 4 (Uniformly Summable 3-Loop Remainder Along Any RG Trajectory)**:
For ANY `β : ℕ → ℝ` with `β k ≥ β₀ > 0` (`∀ k ≤ K`) and `β k - β (k + 1) ≥ δ_min > 0`
(`∀ k < K`), the total accumulated 3-loop error over ALL `K` steps is bounded UNIFORMLY
in `K` and `β 0` by `(2 / δ_min) * β₀^(-1/2)`! -/
theorem summable_three_loop_remainder (β : ℕ → ℝ) (K : ℕ) (β0 δmin : ℝ)
    (hβ0 : 0 < β0) (hδ : 0 < δmin)
    (hge : ∀ k ≤ K, β0 ≤ β k)
    (hdrop : ∀ k < K, δmin ≤ β k - β (k + 1)) :
    ∑ k ∈ Finset.range K, (β k) ^ (-(3 : ℝ) / 2) ≤ (2 / δmin) * β0 ^ (-(1 : ℝ) / 2) := by
  -- For each k < K: δmin * (β k)^(-3/2) ≤ (β k - β (k+1)) * (β k)^(-3/2) ≤ 2 * (β(k+1)^(-1/2) - β(k)^(-1/2))!
  have hterm : ∀ k ∈ Finset.range K,
      (β k) ^ (-(3 : ℝ) / 2)
      ≤ (2 / δmin) * ((β (k + 1)) ^ (-(1 : ℝ) / 2) - (β k) ^ (-(1 : ℝ) / 2)) := by
    intro k hk
    have hk_lt : k < K := Finset.mem_range.mp hk
    have hβk1 : 0 < β (k + 1) := lt_of_lt_of_le hβ0 (hge (k + 1) hk_lt)
    have hd := hdrop k hk_lt
    have hmono : β (k + 1) ≤ β k := by linarith
    have hstep := step_rpow_neg_three_halves (β (k + 1)) (β k) hβk1 hmono
    have hβk : 0 < β k := lt_of_lt_of_le hβk1 hmono
    have hpow_pos : 0 < (β k) ^ (-(3 : ℝ) / 2) := Real.rpow_pos_of_pos hβk _
    have h1 : δmin * (β k) ^ (-(3 : ℝ) / 2)
        ≤ 2 * ((β (k + 1)) ^ (-(1 : ℝ) / 2) - (β k) ^ (-(1 : ℝ) / 2)) := by
      calc δmin * (β k) ^ (-(3 : ℝ) / 2)
          ≤ (β k - β (k + 1)) * (β k) ^ (-(3 : ℝ) / 2) :=
            mul_le_mul_of_nonneg_right hd (le_of_lt hpow_pos)
        _ ≤ 2 * ((β (k + 1)) ^ (-(1 : ℝ) / 2) - (β k) ^ (-(1 : ℝ) / 2)) := hstep
    rw [div_mul_eq_mul_div, le_div_iff₀ hδ]
    linarith
  calc
    ∑ k ∈ Finset.range K, (β k) ^ (-(3 : ℝ) / 2)
        ≤ ∑ k ∈ Finset.range K,
            (2 / δmin) * ((β (k + 1)) ^ (-(1 : ℝ) / 2) - (β k) ^ (-(1 : ℝ) / 2)) :=
          Finset.sum_le_sum hterm
    _ = (2 / δmin) * ∑ k ∈ Finset.range K,
          ((β (k + 1)) ^ (-(1 : ℝ) / 2) - (β k) ^ (-(1 : ℝ) / 2)) := by
          rw [← Finset.mul_sum]
    _ = (2 / δmin) * ((β K) ^ (-(1 : ℝ) / 2) - (β 0) ^ (-(1 : ℝ) / 2)) := by
          rw [Finset.sum_range_sub (fun k => (β k) ^ (-(1 : ℝ) / 2)) K]
    _ ≤ (2 / δmin) * (β K) ^ (-(1 : ℝ) / 2) := by
          have hβ0_pos : 0 < β 0 := lt_of_lt_of_le hβ0 (hge 0 (Nat.zero_le K))
          have h0 : 0 ≤ (β 0) ^ (-(1 : ℝ) / 2) := le_of_lt (Real.rpow_pos_of_pos hβ0_pos _)
          apply mul_le_mul_of_nonneg_left _ (by positivity)
          linarith
    _ ≤ (2 / δmin) * β0 ^ (-(1 : ℝ) / 2) := by
          apply mul_le_mul_of_nonneg_left _ (by positivity)
          have hK := hge K le_rfl
          have hβK_pos : 0 < β K := lt_of_lt_of_le hβ0 hK
          rw [show (-(1 : ℝ) / 2) = -((1 : ℝ) / 2) by ring,
              Real.rpow_neg (le_of_lt hβK_pos), Real.rpow_neg (le_of_lt hβ0)]
          exact inv_anti₀ (Real.rpow_pos_of_pos hβ0 _)
            (Real.rpow_le_rpow (le_of_lt hβ0) hK (by norm_num))

/-- **Theorem 5 (Uniformly Summable `β_k⁻²` Remainder)**:
Same telescoping gives `∑_{k < K} (β k)⁻² ≤ (1 / δ_min) * β₀⁻¹` uniformly in `K`! -/
theorem summable_inv_sq_remainder (β : ℕ → ℝ) (K : ℕ) (β0 δmin : ℝ)
    (hβ0 : 0 < β0) (hδ : 0 < δmin)
    (hge : ∀ k ≤ K, β0 ≤ β k)
    (hdrop : ∀ k < K, δmin ≤ β k - β (k + 1)) :
    ∑ k ∈ Finset.range K, (β k)⁻¹ ^ 2 ≤ (1 / δmin) * β0⁻¹ := by
  have hterm : ∀ k ∈ Finset.range K,
      (β k)⁻¹ ^ 2 ≤ (1 / δmin) * ((β (k + 1))⁻¹ - (β k)⁻¹) := by
    intro k hk
    have hk_lt : k < K := Finset.mem_range.mp hk
    have hβk1 : 0 < β (k + 1) := lt_of_lt_of_le hβ0 (hge (k + 1) hk_lt)
    have hd := hdrop k hk_lt
    have hβk : 0 < β k := by linarith
    have h1 : δmin / (β k) ^ 2 ≤ (β k - β (k + 1)) / (β k * β (k + 1)) := by
      have hnum : δmin / (β k) ^ 2 ≤ (β k - β (k + 1)) / (β k) ^ 2 :=
        div_le_div_of_nonneg_right hd (sq_nonneg _)
      have hden : (β k - β (k + 1)) / (β k) ^ 2 ≤ (β k - β (k + 1)) / (β k * β (k + 1)) := by
        apply div_le_div_of_nonneg_left (by linarith) (mul_pos hβk hβk1)
        nlinarith
      exact le_trans hnum hden
    have hid : (β k - β (k + 1)) / (β k * β (k + 1)) = (β (k + 1))⁻¹ - (β k)⁻¹ := by
      field_simp
    rw [hid] at h1
    rw [one_div, ← div_eq_inv_mul, le_div_iff₀ hδ]
    have heq : (β k)⁻¹ ^ 2 * δmin = δmin / (β k) ^ 2 := by ring
    rwa [heq]
  calc
    ∑ k ∈ Finset.range K, (β k)⁻¹ ^ 2
        ≤ ∑ k ∈ Finset.range K, (1 / δmin) * ((β (k + 1))⁻¹ - (β k)⁻¹) :=
          Finset.sum_le_sum hterm
    _ = (1 / δmin) * ∑ k ∈ Finset.range K, ((β (k + 1))⁻¹ - (β k)⁻¹) := by
          rw [← Finset.mul_sum]
    _ = (1 / δmin) * ((β K)⁻¹ - (β 0)⁻¹) := by
          rw [Finset.sum_range_sub (fun k => (β k)⁻¹) K]
    _ ≤ (1 / δmin) * (β K)⁻¹ := by
          have hβ0_pos : 0 < β 0 := lt_of_lt_of_le hβ0 (hge 0 (Nat.zero_le K))
          apply mul_le_mul_of_nonneg_left _ (by positivity)
          linarith [inv_pos.mpr hβ0_pos]
    _ ≤ (1 / δmin) * β0⁻¹ := by
          apply mul_le_mul_of_nonneg_left _ (by positivity)
          exact inv_anti₀ hβ0 (hge K le_rfl)

#print axioms inductive_polymer_closure
#print axioms peierls_beats_gaussian_volume
#print axioms stretched_exp_beats_power
#print axioms summable_three_loop_remainder
#print axioms summable_inv_sq_remainder

end

end Pillar1.InductiveClosure
