import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Topology.Order.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# C-3b Module III & Master Assembly (`ContinuumGapTransfer.lean`)

Formal verification of:
1. `rayleigh_mass_upper_bound`: Coarse-step reflection-positive correlator ratio
   `G(s) ≥ exp(-C_*) * G(0)` ⇒ `E_min ≤ C_* / s` (`Theorem 2.2(2)`, C3B-III).
2. `nt_trajectory_upper_bound`: Combining with Pillar 1's two-loop scaling
   `s ≥ (c_- / B) / a` ⇒ trajectory-form non-triviality upper bound
   `E_min ≤ (C_* * B / c_-) * a` (`(NT)`, `Theorem 2.2(2)`).
3. `spectral_weight_lower_bound`: Coarse-step ratio `G(s) ≥ exp(-C_*) * G(0)` ⇒
   full `O(1)` fractional low-energy spectral weight
   `ν_D([0, (C_* + log 2)/s]) ≥ (1/2) * exp(-C_*) * G(0) > 0` (`(SW)`, `Theorem 2.2(3)`).
4. `continuum_gap_two_sided_transfer`: Master C-3b two-sided continuum mass-gap
   transfer theorem: given trajectory lower bound `c₂ * a(β) ≤ m_lat` (`I1`, from C-2)
   and trajectory upper bound `m_lat ≤ C_NT * a(β)` (`(NT)`, from C3B-III), any
   continuum limit `m_cont = lim (m_lat / a)` satisfies `0 < c₂ ≤ m_cont ≤ C_NT < ∞`.

All theorems are proved with zero `sorry`s and standard axioms only.
-/

namespace C3B.ContinuumGapTransfer

open Filter Topology Real

/-- **Theorem 2.2 (Rayleigh / Laplace mass-gap upper bound)**:
If `G(0) > 0`, `s > 0`, `exp(-C_star) * G0 ≤ Gs` (from Pillar 1 + C-1 chessboard),
and `Gs ≤ exp(-s * E_min) * G0` (from the spectral representation `∫ e^{-sE} dν(E)`),
then `E_min ≤ C_star / s`. -/
theorem rayleigh_mass_upper_bound
    (G0 Gs s C_star E_min : ℝ)
    (hG0 : 0 < G0) (hs : 0 < s)
    (hlow : Real.exp (-C_star) * G0 ≤ Gs)
    (hspec : Gs ≤ Real.exp (-s * E_min) * G0) :
    E_min ≤ C_star / s := by
  have h1 : Real.exp (-C_star) * G0 ≤ Real.exp (-s * E_min) * G0 := le_trans hlow hspec
  have h2 : Real.exp (-C_star) ≤ Real.exp (-s * E_min) := le_of_mul_le_mul_right h1 hG0
  have h3 : -C_star ≤ -s * E_min := Real.exp_le_exp.mp h2
  rw [le_div_iff₀ hs]
  linarith

/-- **Theorem 2.2(2) — Trajectory-form Non-Triviality Upper Bound `(NT)` (`F5`)**:
Combining `E_min ≤ C_star / s` with Pillar 1's two-loop stopping-scale lower bound
`s ≥ c_minus / (B * a)` gives `E_min ≤ (C_star * B / c_minus) * a`. -/
theorem nt_trajectory_upper_bound
    (E_min C_star s B c_minus a : ℝ)
    (hC : 0 ≤ C_star) (hs : 0 < s) (hB : 0 < B) (hc : 0 < c_minus) (ha : 0 < a)
    (hE : E_min ≤ C_star / s)
    (hscale : c_minus / (B * a) ≤ s) :
    E_min ≤ (C_star * B / c_minus) * a := by
  have hinv : 1 / s ≤ (B * a) / c_minus := by
    rw [div_le_div_iff₀ hs hc]
    have h1 := (div_le_iff₀ (mul_pos hB ha)).mp hscale
    linarith
  have hmul : C_star / s ≤ C_star * ((B * a) / c_minus) := by
    have hrew : C_star / s = C_star * (1 / s) := by ring
    rw [hrew]
    exact mul_le_mul_of_nonneg_left hinv hC
  have hrhs : C_star * ((B * a) / c_minus) = (C_star * B / c_minus) * a := by ring
  linarith

/-- **Theorem 2.2(3) — Low-energy spectral weight lower bound `(SW)`**:
Splitting `G(s) = ∫_{[0, E0]} e^{-sE} dν + ∫_{(E0, ∞)} e^{-sE} dν ≤ ν_low + e^{-s E0} G0`
at `E0 = (C_star + log 2) / s` gives `ν_low ≥ (1/2) * exp(-C_star) * G0 > 0`. -/
theorem spectral_weight_lower_bound
    (G0 Gs nu_low s C_star : ℝ)
    (hG0 : 0 < G0) (hs : 0 < s)
    (hlow : Real.exp (-C_star) * G0 ≤ Gs)
    (hsplit : Gs ≤ nu_low + Real.exp (-s * ((C_star + Real.log 2) / s)) * G0) :
    (1 / 2 : ℝ) * Real.exp (-C_star) * G0 ≤ nu_low ∧
    0 < (1 / 2 : ℝ) * Real.exp (-C_star) * G0 := by
  have hs_ne : s ≠ 0 := ne_of_gt hs
  have hexp_simp : -s * ((C_star + Real.log 2) / s) = -C_star - Real.log 2 := by
    field_simp [hs_ne]
    ring
  rw [hexp_simp, Real.exp_sub, Real.exp_log (by norm_num : (0 : ℝ) < 2)] at hsplit
  constructor
  · linarith
  · positivity

/-- **Master C-3b Two-Sided Continuum Mass-Gap Transfer Theorem**:
Given:
- C-2 trajectory lower bound `I1`: `∀ k, c2 * a k ≤ m_lat k` with `c2 > 0`;
- C3B-III trajectory upper bound `(NT)`: `∀ k, m_lat k ≤ C_NT * a k`;
- Positive lattice spacings `∀ k, 0 < a k`;
- Continuum limit `m_lat k / a k → m_cont`;
then `0 < c2`, `c2 ≤ m_cont`, and `m_cont ≤ C_NT` (both strict positive continuum
mass gap AND non-triviality / finite physical mass!). -/
theorem continuum_gap_two_sided_transfer
    (m_lat a : ℕ → ℝ) (c2 C_NT m_cont : ℝ)
    (hc2 : 0 < c2)
    (ha : ∀ k : ℕ, 0 < a k)
    (hI1 : ∀ k : ℕ, c2 * a k ≤ m_lat k)
    (hNT : ∀ k : ℕ, m_lat k ≤ C_NT * a k)
    (hlim : Tendsto (fun k => m_lat k / a k) atTop (nhds m_cont)) :
    0 < m_cont ∧ c2 ≤ m_cont ∧ m_cont ≤ C_NT := by
  have hlow_seq : ∀ k : ℕ, c2 ≤ m_lat k / a k := by
    intro k
    exact (le_div_iff₀ (ha k)).mpr (hI1 k)
  have hup_seq : ∀ k : ℕ, m_lat k / a k ≤ C_NT := by
    intro k
    exact (div_le_iff₀ (ha k)).mpr (hNT k)
  have hlow : c2 ≤ m_cont := ge_of_tendsto hlim (Eventually.of_forall hlow_seq)
  have hup : m_cont ≤ C_NT := le_of_tendsto hlim (Eventually.of_forall hup_seq)
  exact ⟨lt_of_lt_of_le hc2 hlow, hlow, hup⟩

#print axioms rayleigh_mass_upper_bound
#print axioms nt_trajectory_upper_bound
#print axioms spectral_weight_lower_bound
#print axioms continuum_gap_two_sided_transfer

end C3B.ContinuumGapTransfer
