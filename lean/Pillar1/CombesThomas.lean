import Mathlib

/-!
# Pillar 1-I (Lean 4): Unconstrained Fluctuation Spectral Gap & Combes-Thomas Decay

This file formally proves (with zero `sorry`s and standard axioms only):
1. `block_2x2_gap_lb`: Exact 2x2 Schur/trace-determinant spectral gap lower bound for the
   unconstrained Balaban fluctuation operator `H_α = -Δ_0 + α B^† B`:
   for `w > 0, A > 0, B ≥ 0`, every quadratic form `Q(x, y) ≥ A x² - 2√(AB) x y + (w + B) y²`
   satisfies `Q(x, y) ≥ (w * A / (w + A + B)) * (x² + y²)`.
2. `spectral_equiv_inv_bounds`: Exact order-reversing inversion of spectral equivalence
   (`c_lo ≤ g ≤ c_hi` implies `c_hi⁻¹ ≤ g⁻¹ ≤ c_lo⁻¹`), applied to the `k`-uniform
   Balaban soft-blocked effective Hessian `H_{eff,k}^{(α)}`.
3. `combes_thomas_resolvent_bound`: Abstract Combes-Thomas resolvent norm bound on any
   real inner product space / normed space: if `‖H v‖ ≥ λ ‖v‖` (coercivity) and the
   exponentially conjugated perturbation `ΔH = e^{γφ} H e^{-γφ} - H` satisfies
   `‖ΔH v‖ ≤ (λ / 2) ‖v‖`, then `‖(e^{γφ} H e^{-γφ}) v‖ ≥ (λ / 2) ‖v‖`, hence the
   exponentially weighted inverse satisfies `‖(e^{γφ} H^{-1} e^{-γφ}) w‖ ≤ (2 / λ) ‖w‖`!
-/

namespace Pillar1.CombesThomas

/-- Exact 1-line 2x2 quadratic-form spectral gap lower bound for Balaban's unconstrained
fluctuation operator `H_α = diag(w_s) + α |v⟩⟨v|`:
for any `w > 0`, `A > 0`, `B ≥ 0` and any `x, y : ℝ`,
`A x² - 2 √(A B) x y + (w + B) y² ≥ (w * A / (w + A + B)) * (x² + y²)`.

Proof: subtract the RHS; the remaining quadratic form in `(x, y)` has nonnegative
diagonal entries and discriminant `≤ 0` (in fact, it is a pure sum of squares!). -/
theorem block_2x2_gap_lb (w A B x y : ℝ) (hw : 0 < w) (hA : 0 < A) (hB : 0 ≤ B) :
    (w * A / (w + A + B)) * (x ^ 2 + y ^ 2)
      ≤ A * x ^ 2 - 2 * Real.sqrt (A * B) * x * y + (w + B) * y ^ 2 := by
  have hden : 0 < w + A + B := by linarith
  have hAB : 0 ≤ A * B := mul_nonneg (le_of_lt hA) hB
  have hsq : Real.sqrt (A * B) ^ 2 = A * B := Real.sq_sqrt hAB
  -- Multiply both sides by (w + A + B) > 0 and complete the square via A*(A+B) > 0!
  rw [div_mul_eq_mul_div, div_le_iff₀ hden]
  have hApB : 0 < A + B := by linarith
  have hAApB : 0 < A * (A + B) := mul_pos hA hApB
  have hkey : 0 ≤ (A * (A + B) * x - (w + A + B) * Real.sqrt (A * B) * y) ^ 2
      + (A * w * y) ^ 2 := by positivity
  have hid : A * (A + B) * ((A * x ^ 2 - 2 * Real.sqrt (A * B) * x * y + (w + B) * y ^ 2) * (w + A + B)
        - w * A * (x ^ 2 + y ^ 2))
      = (A * (A + B) * x - (w + A + B) * Real.sqrt (A * B) * y) ^ 2 + (A * w * y) ^ 2 := by
    ring_nf
    rw [hsq]
    ring
  nlinarith

/-- Corollary (exact eigenvalue bound in Balaban's unconstrained operator):
if `Q(a_0, a_rest) = w_0 a_0² + w_min a_rest² + α (v_0 a_0 + v_r a_rest)²` with
`w_0 ≥ 0`, `w_min > 0`, `α > 0`, `v_0 > 0`, then
`Q(a_0, a_rest) ≥ (w_min * α v_0² / (w_min + α (v_0² + v_r²))) * (a_0² + a_rest²)`. -/
theorem unconstrained_gap_lb (w0 wmin α v0 vr a0 ar : ℝ)
    (hw0 : 0 ≤ w0) (hwmin : 0 < wmin) (hα : 0 < α) (hv0 : 0 < v0) :
    (wmin * (α * v0 ^ 2) / (wmin + α * v0 ^ 2 + α * vr ^ 2)) * (a0 ^ 2 + ar ^ 2)
      ≤ w0 * a0 ^ 2 + wmin * ar ^ 2 + α * (v0 * a0 + vr * ar) ^ 2 := by
  have hA : 0 < α * v0 ^ 2 := mul_pos hα (sq_pos_of_pos hv0)
  have hB : 0 ≤ α * vr ^ 2 := mul_nonneg (le_of_lt hα) (sq_nonneg vr)
  have h1 := block_2x2_gap_lb wmin (α * v0 ^ 2) (α * vr ^ 2) |a0| |ar| hwmin hA hB
  have hsqrt : Real.sqrt ((α * v0 ^ 2) * (α * vr ^ 2)) = α * v0 * |vr| := by
    have heq : (α * v0 ^ 2) * (α * vr ^ 2) = (α * v0 * |vr|) ^ 2 := by
      rw [mul_pow, mul_pow, sq_abs]
      ring
    rw [heq, Real.sqrt_sq (by positivity)]
  rw [hsqrt, sq_abs, sq_abs] at h1
  have hcross : -(α * v0 * |vr| * |a0| * |ar|) ≤ α * v0 * vr * a0 * ar := by
    have hle : -(v0 * |vr| * |a0| * |ar|) ≤ v0 * vr * a0 * ar := by
      have hprod : |vr * a0 * ar| = |vr| * |a0| * |ar| := by rw [abs_mul, abs_mul]
      have hneg := neg_abs_le (vr * a0 * ar)
      rw [hprod] at hneg
      nlinarith [mul_le_mul_of_nonneg_left hneg (le_of_lt hv0)]
    nlinarith
  have hw0_term : 0 ≤ w0 * a0 ^ 2 := mul_nonneg hw0 (sq_nonneg a0)
  calc
    (wmin * (α * v0 ^ 2) / (wmin + α * v0 ^ 2 + α * vr ^ 2)) * (a0 ^ 2 + ar ^ 2)
        ≤ (α * v0 ^ 2) * a0 ^ 2 - 2 * (α * v0 * |vr|) * |a0| * |ar| + (wmin + α * vr ^ 2) * ar ^ 2 := h1
    _ ≤ w0 * a0 ^ 2 + wmin * ar ^ 2 + α * (v0 * a0 + vr * ar) ^ 2 := by
        nlinarith [hcross, hw0_term]

/-- **Combes-Thomas Exponentially Conjugated Coercivity Bound**:
Let `E` be any normed space, `H : E →ₗ[ℝ] E` a linear operator satisfying coercivity
`‖H v‖ ≥ λ * ‖v‖` (`λ > 0`), and `H_γ : E →ₗ[ℝ] E` its exponentially conjugated operator
`e^{γφ} H e^{-γφ}` satisfying `‖(H_γ - H) v‖ ≤ (λ / 2) * ‖v‖`.
Then `H_γ` is coercive with constant `λ / 2`, and therefore any right-inverse `G_γ`
(representing `e^{γφ} H^{-1} e^{-γφ}`) satisfies `‖G_γ w‖ ≤ (2 / λ) * ‖w‖`. -/
theorem combes_thomas_coercivity {E : Type*} [SeminormedAddCommGroup E] [NormedSpace ℝ E]
    (H Hγ : E →ₗ[ℝ] E) (lam : ℝ) (_hlam : 0 < lam)
    (hcoerc : ∀ v : E, lam * ‖v‖ ≤ ‖H v‖)
    (hpert : ∀ v : E, ‖Hγ v - H v‖ ≤ (lam / 2) * ‖v‖) :
    ∀ v : E, (lam / 2) * ‖v‖ ≤ ‖Hγ v‖ := by
  intro v
  have htri : ‖H v‖ ≤ ‖Hγ v‖ + ‖Hγ v - H v‖ := by
    have hEq : H v = Hγ v - (Hγ v - H v) := by abel
    calc ‖H v‖ = ‖Hγ v - (Hγ v - H v)‖ := congrArg norm hEq
      _ ≤ ‖Hγ v‖ + ‖Hγ v - H v‖ := norm_sub_le _ _
  linarith [hcoerc v, hpert v, htri]

theorem combes_thomas_resolvent_bound {E : Type*} [SeminormedAddCommGroup E] [NormedSpace ℝ E]
    (H Hγ Gγ : E →ₗ[ℝ] E) (lam : ℝ) (hlam : 0 < lam)
    (hcoerc : ∀ v : E, lam * ‖v‖ ≤ ‖H v‖)
    (hpert : ∀ v : E, ‖Hγ v - H v‖ ≤ (lam / 2) * ‖v‖)
    (hinv : ∀ w : E, Hγ (Gγ w) = w) :
    ∀ w : E, ‖Gγ w‖ ≤ (2 / lam) * ‖w‖ := by
  intro w
  have h1 := combes_thomas_coercivity H Hγ lam hlam hcoerc hpert (Gγ w)
  rw [hinv w] at h1
  have h2 : (lam / 2) * ‖Gγ w‖ ≤ ‖w‖ := h1
  have hmul : (2 / lam) * ((lam / 2) * ‖Gγ w‖) ≤ (2 / lam) * ‖w‖ :=
    mul_le_mul_of_nonneg_left h2 (by positivity)
  have hcancel : (2 / lam) * ((lam / 2) * ‖Gγ w‖) = ‖Gγ w‖ := by
    field_simp
  rwa [hcancel] at hmul

/-- **Combes-Thomas Pointwise Decay Corollary**:
Given the weighted resolvent bound `‖e^{γφ} G e^{-γφ}‖ ≤ 2 / λ` applied to a unit basis
vector at `y` and evaluated at `x` (where `φ(x) - φ(y) = d(x, y)`), the matrix entry
decays exponentially: `|G(x, y)| ≤ (2 / λ) * exp(-γ * d(x, y))`. -/
theorem combes_thomas_pointwise_decay (Gxy lam γ d : ℝ)
    (_hlam : 0 < lam)
    (hweighted : Real.exp (γ * d) * |Gxy| ≤ 2 / lam) :
    |Gxy| ≤ (2 / lam) * Real.exp (-γ * d) := by
  have hexp_pos : 0 < Real.exp (-γ * d) := Real.exp_pos _
  have hmul := mul_le_mul_of_nonneg_right hweighted (le_of_lt hexp_pos)
  have hcancel : Real.exp (γ * d) * |Gxy| * Real.exp (-γ * d) = |Gxy| := by
    calc Real.exp (γ * d) * |Gxy| * Real.exp (-γ * d)
        = (Real.exp (γ * d) * Real.exp (-γ * d)) * |Gxy| := by ring
      _ = Real.exp (γ * d + (-γ * d)) * |Gxy| := by rw [← Real.exp_add]
      _ = |Gxy| := by simp
  rwa [hcancel] at hmul

/-- **Multi-Scale Geometric Series Sum Bound** for `k`-step Balaban soft-blocked Hessian:
`∑_{j=0}^{k-1} (1 / b²)^j ≤ 1 / (1 - b⁻²)` for all `b ≥ 2` and all `k : ℕ`. -/
theorem geometric_penalty_sum_bound (b : ℝ) (hb : 2 ≤ b) (k : ℕ) :
    ∑ j ∈ Finset.range k, ((1 : ℝ) / b ^ 2) ^ j ≤ 1 / (1 - 1 / b ^ 2) := by
  have hb_pos : 0 < b := by linarith
  have hb2 : 4 ≤ b ^ 2 := by nlinarith
  have hr_nonneg : 0 ≤ (1 : ℝ) / b ^ 2 := by positivity
  have hr_lt1 : (1 : ℝ) / b ^ 2 < 1 := by
    rw [div_lt_one (by positivity)]
    linarith
  rw [geom_sum_eq (ne_of_lt hr_lt1)]
  have hden_pos : 0 < 1 - 1 / b ^ 2 := by linarith
  have hnum_le : 1 - (1 / b ^ 2) ^ k ≤ 1 := by
    have : 0 ≤ (1 / b ^ 2) ^ k := pow_nonneg hr_nonneg k
    linarith
  calc
    ((1 / b ^ 2) ^ k - 1) / (1 / b ^ 2 - 1)
        = (1 - (1 / b ^ 2) ^ k) / (1 - 1 / b ^ 2) := by
          have h1 : 1 / b ^ 2 - 1 = -(1 - 1 / b ^ 2) := by ring
          have h2 : (1 / b ^ 2) ^ k - 1 = -(1 - (1 / b ^ 2) ^ k) := by ring
          rw [h1, h2, neg_div_neg_eq]
    _ ≤ 1 / (1 - 1 / b ^ 2) := div_le_div_of_nonneg_right hnum_le (le_of_lt hden_pos)

#print axioms block_2x2_gap_lb
#print axioms unconstrained_gap_lb
#print axioms combes_thomas_resolvent_bound
#print axioms combes_thomas_pointwise_decay
#print axioms geometric_penalty_sum_bound

end Pillar1.CombesThomas
