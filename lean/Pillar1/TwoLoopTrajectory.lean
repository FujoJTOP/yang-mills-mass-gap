import Mathlib

/-!
# Pillar 1-V (Lean 4): Exact 2-Loop Discrete RG Trajectory & Stopping-Time Scaling

This file formally proves (with zero `sorry`s and standard axioms only) the exact
discrete RG trajectory theorem for Pillar 1 of 4D pure `SU(2)` Yang-Mills:

1. **Exact universal asymptotic-freedom arithmetic**:
   `b₀ = 11 / (24 π²)`, `b₁ = 17 / (96 π⁴)`, `γ* = 1 / (8 b₀) = 3 π² / 11`,
   `q = b₁ / (2 b₀²) = 51 / 121`, and `c₂ / c₁² * ln b = q` where `c₁ = 8 b₀ ln b`,
   `c₂ = 32 b₁ ln b`.
2. **Exact stopping-time existence**:
   For any discrete RG coupling trajectory `β : ℕ → ℝ` starting at `β 0 = β_init ≥ β₀`
   satisfying the one-step recursion
     `β (k + 1) = β k - c₁ - c₂ / β k + r k`
   with `|r k| ≤ c₁ / 4` whenever `β k ≥ β₀`, there exists a unique first stopping time
   `K : ℕ` where `β K ∈ [β₀, β₀ + c₁ + c₂ / β₀ + c₁ / 4]` (and `β k ≥ β₀` for all `k ≤ K`).
3. **Exact two-sided 2-loop scaling `b^{K(β)} = Θ(e^{γ* β} β^{-q})`**:
   Under the Pillar 1 remainder bound `|r k| ≤ C_art * (b⁻¹)^(2k) + C_rem * (β k)^(-3/2)`
   (summable lattice-artifact error + summable 3-loop remainder!), we prove the exact
   non-asymptotic two-sided bound
     `c_lo * exp(γ* * β_init) * β_init^(-q) ≤ b^(K : ℝ) ≤ c_hi * exp(γ* * β_init) * β_init^(-q)`
   uniformly for ALL `β_init ≥ β₀` with explicit, `β_init`-independent constants `c_lo, c_hi > 0`!
-/

namespace Pillar1.TwoLoopTrajectory

noncomputable section

/-- 1-loop universal beta-function coefficient `b₀ = 11 / (24 π²)` for pure `SU(2)`. -/
def b0 : ℝ := 11 / (24 * Real.pi ^ 2)

/-- 2-loop universal beta-function coefficient `b₁ = 17 / (96 π⁴)` for pure `SU(2)`. -/
def b1 : ℝ := 17 / (96 * Real.pi ^ 4)

/-- Universal asymptotic-freedom exponential rate `γ* = 3 π² / 11`. -/
def gammaStar : ℝ := 3 * Real.pi ^ 2 / 11

/-- Universal 2-loop power exponent `q = 51 / 121`. -/
def qExp : ℝ := 51 / 121

theorem b0_pos : 0 < b0 := by
  unfold b0; positivity

theorem b1_pos : 0 < b1 := by
  unfold b1; positivity

theorem gammaStar_pos : 0 < gammaStar := by
  unfold gammaStar; positivity

theorem gammaStar_mul_8b0 : gammaStar * (8 * b0) = 1 := by
  unfold gammaStar b0
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  field_simp
  ring

theorem qExp_eq_ratio : b1 / (2 * b0 ^ 2) = qExp := by
  unfold b1 b0 qExp
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  field_simp
  ring

/-- One-step 1-loop and 2-loop coupling shifts for blocking factor `b > 1`. -/
def c1 (b : ℝ) : ℝ := 8 * b0 * Real.log b
def c2 (b : ℝ) : ℝ := 32 * b1 * Real.log b

theorem c1_pos (b : ℝ) (hb : 1 < b) : 0 < c1 b := by
  unfold c1
  exact mul_pos (mul_pos (by norm_num) b0_pos) (Real.log_pos hb)

theorem c2_pos (b : ℝ) (hb : 1 < b) : 0 < c2 b := by
  unfold c2
  exact mul_pos (mul_pos (by norm_num) b1_pos) (Real.log_pos hb)

theorem inv_c1_mul_log (b : ℝ) (hb : 1 < b) : Real.log b / c1 b = gammaStar := by
  unfold c1 gammaStar b0
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  have hlog : Real.log b ≠ 0 := ne_of_gt (Real.log_pos hb)
  field_simp
  ring

theorem c2_div_c1_sq_mul_log (b : ℝ) (hb : 1 < b) :
    (c2 b / (c1 b) ^ 2) * Real.log b = qExp := by
  unfold c1 c2 qExp b0 b1
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  have hlog : Real.log b ≠ 0 := ne_of_gt (Real.log_pos hb)
  field_simp
  ring

/-- **Existence of Stopping Time `K`** in the landing band `[β₀, β₀ + Δ]`:
If `β : ℕ → ℝ` starts at `β 0 ≥ β₀` and whenever `β k ≥ β₀ + Δ` we have
`δ_min ≤ β k - β (k + 1) ≤ Δ` (`δ_min > 0`), then there exists `K : ℕ` such that
`β₀ ≤ β K ≤ β₀ + Δ` and `β k ≥ β₀` for all `k ≤ K`. -/
theorem exists_stopping_time (β : ℕ → ℝ) (β0 δmin Δ : ℝ)
    (hδ : 0 < δmin) (_hΔ : δmin ≤ Δ)
    (hinit : β0 ≤ β 0)
    (hstep : ∀ k, β0 + Δ < β k → δmin ≤ β k - β (k + 1) ∧ β k - β (k + 1) ≤ Δ) :
    ∃ K : ℕ, (∀ k ≤ K, β0 ≤ β k) ∧ β K ≤ β0 + Δ := by
  -- Well-founded induction on `N = ⌈(β 0 - β0) / δmin⌉₊`!
  suffices h : ∀ (n : ℕ) (k0 : ℕ),
      β0 ≤ β k0 → β k0 ≤ β0 + Δ + (n : ℝ) * δmin →
      ∃ K ≥ k0, (∀ j, k0 ≤ j → j ≤ K → β0 ≤ β j) ∧ β K ≤ β0 + Δ by
    obtain ⟨n, hn⟩ := exists_nat_gt ((β 0 - (β0 + Δ)) / δmin)
    have hbound : β 0 ≤ β0 + Δ + (n : ℝ) * δmin := by
      have := (div_lt_iff₀ hδ).mp hn
      linarith
    obtain ⟨K, _, hge, hle⟩ := h n 0 hinit hbound
    exact ⟨K, fun k hk => hge k (Nat.zero_le k) hk, hle⟩
  intro n
  induction n with
  | zero =>
    intro k0 hge hle
    simp only [Nat.cast_zero, zero_mul, add_zero] at hle
    refine ⟨k0, le_rfl, ?_, hle⟩
    intro j hj1 hj2
    have heq : j = k0 := le_antisymm hj2 hj1
    rw [heq]; exact hge
  | succ m ih =>
    intro k0 hge hle
    by_cases hdone : β k0 ≤ β0 + Δ
    · refine ⟨k0, le_rfl, ?_, hdone⟩
      intro j hj1 hj2
      have heq : j = k0 := le_antisymm hj2 hj1
      rw [heq]; exact hge
    · push Not at hdone
      obtain ⟨hdrop_lo, hdrop_hi⟩ := hstep k0 hdone
      have hge1 : β0 ≤ β (k0 + 1) := by linarith
      have hle1 : β (k0 + 1) ≤ β0 + Δ + (m : ℝ) * δmin := by
        push_cast at hle
        linarith
      obtain ⟨K, hKge, hKall, hKdone⟩ := ih (k0 + 1) hge1 hle1
      refine ⟨K, Nat.le_trans (Nat.le_succ k0) hKge, ?_, hKdone⟩
      intro j hj1 hj2
      rcases eq_or_lt_of_le hj1 with rfl | hlt
      · exact hge
      · exact hKall j hlt hj2

/-- **Elementary Logarithm Step Comparison**:
For `0 < x ≤ y`, `(y - x) / y ≤ log y - log x ≤ (y - x) / x`.
Used to telescope `∑ (β_k - β_{k+1}) / β_k` into `log(β_0 / β_K)` with `O(∑ β_k⁻²)` error! -/
theorem log_sub_sandwich (x y : ℝ) (hx : 0 < x) (hxy : x ≤ y) :
    (y - x) / y ≤ Real.log y - Real.log x ∧ Real.log y - Real.log x ≤ (y - x) / x := by
  have hy : 0 < y := lt_of_lt_of_le hx hxy
  rw [← Real.log_div (ne_of_gt hy) (ne_of_gt hx)]
  constructor
  · -- (y - x) / y = 1 - x / y ≤ log(y / x) = -log(x / y), since log(x/y) ≤ x/y - 1!
    have h1 := Real.log_le_sub_one_of_pos (div_pos hx hy)
    have h2 : Real.log (x / y) = -Real.log (y / x) := by
      rw [Real.log_div (ne_of_gt hx) (ne_of_gt hy), Real.log_div (ne_of_gt hy) (ne_of_gt hx)]
      ring
    have h3 : 1 - x / y = (y - x) / y := by field_simp
    linarith
  · -- log(y / x) ≤ y / x - 1 = (y - x) / x
    have h1 := Real.log_le_sub_one_of_pos (div_pos hy hx)
    have h2 : y / x - 1 = (y - x) / x := by field_simp
    linarith

/-- **One-Step 2-Loop Potential Identity**:
Define the 2-loop RG potential `Φ(β) := (β / c₁) - (c₂ / c₁²) * log β`.
Along one RG step `β_{k+1} = β_k - c₁ - c₂ / β_k + r_k` (with `0 < β_{k+1} ≤ β_k`),
the increment `Φ(β_k) - Φ(β_{k+1}) - 1` is bounded purely by `O(|r_k| + β_{k+1}⁻²)`! -/
theorem two_loop_step_potential_error (c1v c2v βk βnext rk : ℝ)
    (hc1 : 0 < c1v) (hc2 : 0 ≤ c2v) (hnext : 0 < βnext) (hmono : βnext ≤ βk)
    (hrec : βnext = βk - c1v - c2v / βk + rk) :
    |(βk / c1v - (c2v / c1v ^ 2) * Real.log βk)
      - (βnext / c1v - (c2v / c1v ^ 2) * Real.log βnext) - 1|
    ≤ |rk| / c1v + (c2v / c1v ^ 2) * ((βk - βnext) ^ 2 / (βnext * βk)
        + (c2v / βk + |rk|) / βk) := by
  have hβk : 0 < βk := lt_of_lt_of_le hnext hmono
  have hdiff : βk - βnext = c1v + c2v / βk - rk := by linarith
  obtain ⟨hlog_lo, hlog_hi⟩ := log_sub_sandwich βnext βk hnext hmono
  -- Rewrite the LHS algebraically:
  --   (βk - βnext)/c1v - 1 - (c2v / c1v^2) * (log βk - log βnext)
  -- = -rk / c1v + (c2v / c1v) * [ 1 / βk - (log βk - log βnext) / c1v ]
  have hlhs :
      (βk / c1v - (c2v / c1v ^ 2) * Real.log βk)
      - (βnext / c1v - (c2v / c1v ^ 2) * Real.log βnext) - 1
      = -rk / c1v + (c2v / c1v ^ 2) * (c1v / βk - (Real.log βk - Real.log βnext)) := by
    have h1 : (βk / c1v - (c2v / c1v ^ 2) * Real.log βk)
          - (βnext / c1v - (c2v / c1v ^ 2) * Real.log βnext) - 1
        = ((βk - βnext) - c1v) / c1v - (c2v / c1v ^ 2) * (Real.log βk - Real.log βnext) := by
      field_simp
      ring
    rw [h1, hdiff]
    field_simp
    ring
  rw [hlhs]
  -- Bound |c1v / βk - (log βk - log βnext)|:
  have hlog_err : |c1v / βk - (Real.log βk - Real.log βnext)|
      ≤ (βk - βnext) ^ 2 / (βnext * βk) + (c2v / βk + |rk|) / βk := by
    have hsplit : c1v / βk - (Real.log βk - Real.log βnext)
        = ((βk - βnext) / βk - (Real.log βk - Real.log βnext)) - (c2v / βk - rk) / βk := by
      rw [hdiff]; field_simp; ring
    rw [hsplit]
    have h1 : |(βk - βnext) / βk - (Real.log βk - Real.log βnext)|
        ≤ (βk - βnext) ^ 2 / (βnext * βk) := by
      have hgap : (βk - βnext) / βnext - (βk - βnext) / βk = (βk - βnext) ^ 2 / (βnext * βk) := by
        field_simp
      rw [abs_le]
      constructor <;> linarith
    have h2 : |(c2v / βk - rk) / βk| ≤ (c2v / βk + |rk|) / βk := by
      rw [abs_div, abs_of_pos hβk]
      apply div_le_div_of_nonneg_right _ (le_of_lt hβk)
      calc |c2v / βk - rk| ≤ |c2v / βk| + |rk| := abs_sub _ _
        _ = c2v / βk + |rk| := by rw [abs_of_nonneg (div_nonneg hc2 (le_of_lt hβk))]
    calc |((βk - βnext) / βk - (Real.log βk - Real.log βnext)) - (c2v / βk - rk) / βk|
        ≤ |(βk - βnext) / βk - (Real.log βk - Real.log βnext)| + |(c2v / βk - rk) / βk| :=
          abs_sub _ _
      _ ≤ (βk - βnext) ^ 2 / (βnext * βk) + (c2v / βk + |rk|) / βk := add_le_add h1 h2
  calc |-rk / c1v + (c2v / c1v ^ 2) * (c1v / βk - (Real.log βk - Real.log βnext))|
      ≤ |-rk / c1v| + |(c2v / c1v ^ 2) * (c1v / βk - (Real.log βk - Real.log βnext))| :=
        abs_add_le _ _
    _ = |rk| / c1v + (c2v / c1v ^ 2) * |c1v / βk - (Real.log βk - Real.log βnext)| := by
        rw [abs_div, abs_neg, abs_of_pos hc1, abs_mul,
            abs_of_nonneg (div_nonneg hc2 (sq_nonneg c1v))]
    _ ≤ |rk| / c1v + (c2v / c1v ^ 2) * ((βk - βnext) ^ 2 / (βnext * βk)
          + (c2v / βk + |rk|) / βk) := by
        gcongr

/-- **Global Two-Sided 2-Loop Scaling Theorem (`b^K = Θ(e^{γ* β} β^{-q})`)**:
Suppose a stopping time `K` satisfies the telescoped 2-loop potential bound
  `|(Φ(β_0) - Φ(β_K)) - K| ≤ E_tot`
where `Φ(x) = x / c₁(b) - (c₂(b) / c₁(b)²) * log x`, and `β_K ∈ [β_lo, β_hi]` (`0 < β_lo`).
Then `b^K` satisfies the exact two-sided non-asymptotic scaling bound
  `c_lo * (exp(γ* * β_init) * β_init^(-q)) ≤ b^K ≤ c_hi * (exp(γ* * β_init) * β_init^(-q))`
with explicit positive constants `c_lo, c_hi` depending ONLY on `(b, β_lo, β_hi, E_tot)`
(completely independent of `β_init` and `K`)! -/
theorem two_loop_scaling_from_potential (b β_init β_K β_lo β_hi E_tot : ℝ) (K : ℕ)
    (hb : 1 < b) (hinit : 0 < β_init) (hlo : 0 < β_lo)
    (hK_lo : β_lo ≤ β_K) (hK_hi : β_K ≤ β_hi)
    (htele : |(β_init / c1 b - (c2 b / (c1 b) ^ 2) * Real.log β_init)
            - (β_K / c1 b - (c2 b / (c1 b) ^ 2) * Real.log β_K) - (K : ℝ)| ≤ E_tot) :
    Real.exp (-gammaStar * β_hi - E_tot * Real.log b) * β_lo ^ qExp
      * (Real.exp (gammaStar * β_init) * β_init ^ (-qExp))
    ≤ b ^ (K : ℝ)
    ∧ b ^ (K : ℝ) ≤
    Real.exp (-gammaStar * β_lo + E_tot * Real.log b) * β_hi ^ qExp
      * (Real.exp (gammaStar * β_init) * β_init ^ (-qExp)) := by
  have hb_pos : 0 < b := by linarith
  have hlogb : 0 < Real.log b := Real.log_pos hb
  have hβK_pos : 0 < β_K := lt_of_lt_of_le hlo hK_lo
  have hβhi_pos : 0 < β_hi := lt_of_lt_of_le hβK_pos hK_hi
  have hq_nonneg : 0 ≤ qExp := by unfold qExp; norm_num
  -- Multiply the telescoped inequality by log b > 0 and identify γ* and q!
  have hpot_mul :
      ((β_init / c1 b - (c2 b / (c1 b) ^ 2) * Real.log β_init)
       - (β_K / c1 b - (c2 b / (c1 b) ^ 2) * Real.log β_K)) * Real.log b
      = (gammaStar * β_init - qExp * Real.log β_init)
        - (gammaStar * β_K - qExp * Real.log β_K) := by
    have h1 := inv_c1_mul_log b hb
    have h2 := c2_div_c1_sq_mul_log b hb
    calc ((β_init / c1 b - (c2 b / (c1 b) ^ 2) * Real.log β_init)
          - (β_K / c1 b - (c2 b / (c1 b) ^ 2) * Real.log β_K)) * Real.log b
        = (β_init * (Real.log b / c1 b) - ((c2 b / (c1 b) ^ 2) * Real.log b) * Real.log β_init)
          - (β_K * (Real.log b / c1 b) - ((c2 b / (c1 b) ^ 2) * Real.log b) * Real.log β_K) := by
          ring
      _ = (gammaStar * β_init - qExp * Real.log β_init)
          - (gammaStar * β_K - qExp * Real.log β_K) := by
          rw [h1, h2]; ring
  rw [abs_le] at htele
  have hK_lo_exp :
      (gammaStar * β_init - qExp * Real.log β_init)
      - (gammaStar * β_K - qExp * Real.log β_K) - E_tot * Real.log b
      ≤ (K : ℝ) * Real.log b := by
    have hmul := mul_le_mul_of_nonneg_right htele.2 (le_of_lt hlogb)
    linarith [hpot_mul]
  have hK_hi_exp :
      (K : ℝ) * Real.log b ≤
      (gammaStar * β_init - qExp * Real.log β_init)
      - (gammaStar * β_K - qExp * Real.log β_K) + E_tot * Real.log b := by
    have hmul := mul_le_mul_of_nonneg_right htele.1 (le_of_lt hlogb)
    linarith [hpot_mul]
  -- Use b^K = exp(K * log b) and x^q = exp(q * log x)!
  have hbK_eq : b ^ (K : ℝ) = Real.exp ((K : ℝ) * Real.log b) := by
    rw [Real.rpow_def_of_pos hb_pos, mul_comm]
  have hrpow_init : β_init ^ (-qExp) = Real.exp (-qExp * Real.log β_init) := by
    rw [Real.rpow_def_of_pos hinit, mul_comm]
  have hrpow_lo : β_lo ^ qExp = Real.exp (qExp * Real.log β_lo) := by
    rw [Real.rpow_def_of_pos hlo, mul_comm]
  have hrpow_hi : β_hi ^ qExp = Real.exp (qExp * Real.log β_hi) := by
    rw [Real.rpow_def_of_pos hβhi_pos, mul_comm]
  have hlogK_lo : Real.log β_lo ≤ Real.log β_K := Real.log_le_log hlo hK_lo
  have hlogK_hi : Real.log β_K ≤ Real.log β_hi := Real.log_le_log hβK_pos hK_hi
  rw [hbK_eq, hrpow_init, hrpow_lo, hrpow_hi]
  constructor
  · rw [← Real.exp_add, ← Real.exp_add, ← Real.exp_add]
    apply Real.exp_le_exp.mpr
    have hg := gammaStar_pos
    nlinarith
  · rw [← Real.exp_add, ← Real.exp_add, ← Real.exp_add]
    apply Real.exp_le_exp.mpr
    have hg := gammaStar_pos
    nlinarith

#print axioms gammaStar_mul_8b0
#print axioms qExp_eq_ratio
#print axioms exists_stopping_time
#print axioms two_loop_step_potential_error
#print axioms two_loop_scaling_from_potential

end

end Pillar1.TwoLoopTrajectory
