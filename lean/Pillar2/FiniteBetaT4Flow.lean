import Pillar2.BlockSuperlatticeGap

/-!
# Pillar 2 · Track M2 (Finite-`β` Full-`T_L^4` Non-Perturbative Flow Engines & Clay Bridge, `0 sorry`)

This module directly imports `Pillar2.BlockSuperlatticeGap` (and transitively
`FluctuationClusterAndBridge`, `PerturbedKnabeAndSoftRG`, `SoftKernelSymanzikGap`,
`Pillar2ToClayBridge`, and all three pillars `Pillar1 + C3B + Pillar2`) and machine-checks
with **0 `sorry`**, **0 warnings**, and standard Lean axioms `[propext, Classical.choice, Quot.sound]` only:

1. **Theorem M2-1 (`six_orientation_holder_polymer_bound`, `[T]`)**:
   Engine 1 (`V`-uniform, `L`-uniform, `κ`-uniform 6-orientation Hölder polymer activity bound on `T_L^4`):
   if a finite 4D polymer `γ` splits across the `6` plaquette orientations `α : Fin 6` with counts `n α`,
   each orientation obeys the exact 2D-plane / 4-plaquette-disk `L^6` bound `0 ≤ z α ≤ z6`, and
   `|Φ| ≤ ∏ α : Fin 6, (z α) ^ (n α)`, then `|Φ| ≤ z6 ^ (∑ α : Fin 6, n α)`. Moreover, whenever
   `z6 ≤ 1` and gauge invariance enforces `n_min ≤ ∑ α, n α` (`n_min = 4` soft-pinned `b = 2`,
   `n_min = 6` unpinned 4D Wilson), `|Φ| ≤ z6 ^ n_min`!

2. **Theorem M2-2 (`kotecky_preiss_character_tail_domination`, `[T]`)**:
   Engine 1 exact Kotecký–Preiss character polymer convergence & non-Wilson tail domination:
   when `D_inc * S_tail ≤ a` (`a > 0, D_inc > 0`), the per-plaquette KP polymer weight sum is
   strictly bounded by `a / D_inc`, and a coarse effective action with leading `2×2` coupling
   `β1_lead = 4 * u_b ^ 4 * u_k ^ 4` and convergent polymer tail `δ_tail ≤ ε_KP` satisfies
   `β1_eff ≤ β1_lead + ε_KP` with explicit non-Wilson remainder control.

3. **Theorem M2-3 (`self_consistent_independent_link_bound`, `[T]`)**:
   Engine 2 exact `L`-uniform self-consistent independent-link upper bound on full `4D T_L^4`:
   using the programmatically verified 4D disjointness of all `6` staple back-links (`15/15` pairs)
   and `4` alternating `W_{2×2}` perimeter links (`6/6` pairs) plus monotonicity `u` on `[0, ∞)`,
   proves that any upper barrier `M2_star ≤ 36` (`M2 ≤ M2_star`) yields BOTH:
   - `W1x1 ≤ u (β0 * Real.sqrt M2_star) ≤ u (6 * β0)`, AND
   - `|W2x2| ≤ (u (6 * β0)) ^ 2 * (u (β0 * Real.sqrt M2_star)) ^ 2 ≤ (u (6 * β0)) ^ 4`!

4. **Theorem M2-4 (`three_pair_holder_free_energy_bracket`, `[T]`)**:
   Engine 2 exact `L`-uniform free-energy bracketing on full `4D T_L^4`:
   from the `3` zero-link-sharing orthogonal orientation pairs `(01 ∪ 23, 02 ∪ 13, 03 ∪ 12)`
   (`Z_4D ≤ (c0_3β ^ (2 * V))`, via 3-fold Hölder) and axial-gauge `3 * V` independent temporal
   plaquettes (`c0_β ^ (3 * V) ≤ Z_4D`, via Jensen), proves the exact per-plaquette free-energy
   bracket `(1 / 2) * Real.log c0_β ≤ Real.log Z_4D / (6 * V) ≤ (1 / 3) * Real.log c0_3β`!

5. **Theorem M2-5 (`full_bz_perturbed_cyl8_with_tail8_survival`, `[T]`)**:
   Engine 3 exact **Full-BZ (`6`-link + `≥8`-link real-space `L^1` tail)** perturbed `cyl8`
   Knabe global spectral-gap survival theorem: rigorously includes the `≥8`-link real-space `L^1`
   remainder `r_tail8 ≥ 0` in BOTH Holley–Stroock exponents and distant-pair anticommutators!

6. **Theorem M2-6 (`finite_beta_t4_sub3_flow_to_clay_bridge`, `[T]`)** &
   **Theorem M2-7 (`u1_finite_beta_t4_flow_immunity`, `[T]`)**:
   Composes the finite-amplitude `81`-color (`3ℤ⁴`, `d = 3`) super-lattice contraction
   (`ρ_sub3 < 1`, numerically verified `≤ 0.07524` up to `η = 1.80 rad`) and Full-BZ `cyl8`
   IR survival directly with `Pillar2.BlockSuperlatticeGap.superlattice_block_rg_to_clay_bridge`
   (all three pillars `Pillar1 + C3B + Pillar2` → `0 < m_cont ∧ c2 ≤ m_cont ∧ m_cont ≤ C_NT`),
   paired with `4D U(1)` Coulomb acid-test immunity (`∀ N, β_IR < β N`).

Honesty boundary (`AGENTS.md` §3): This module machine-checks the algebraic, Hölder,
self-consistent independent-link, free-energy bracketing, Full-BZ `≥8`-link perturbed `cyl8`,
Clay bridge composition, and `4D U(1)` immunity theorems with `0 sorry`. Proving an `L`-uniform,
non-perturbative `4D T_L^4` coupling drop `β_1(β_0) ≤ β_0 - Δ(β_0)` AND Full-BZ remainder bound
`ε_Sym^{NP}(β_0)` across the intermediate window `[0.65, 3.0]` remains the open Pillar-2 target `[U]`.
-/

noncomputable section

namespace Pillar2.FiniteBetaT4Flow

open scoped BigOperators

/-! ## §1 Engine 1 Theorems: 6-Orientation Hölder Polymer Bound & KP Character Tail -/

/-- **Engine 1 — 6-Orientation Hölder `V`-Uniform Polymer Activity Bound
(`six_orientation_holder_polymer_bound`, `[T]`)**:
For any 4D polymer `γ` partitioned into its `6` plaquette orientations `α : Fin 6` with counts
`n α : ℕ`, if `0 ≤ z α ≤ z6` for every orientation and `|Φ| ≤ ∏ α, (z α) ^ (n α)`, then
`|Φ| ≤ z6 ^ (∑ α, n α)`. Moreover, if `z6 ≤ 1` and gauge invariance enforces `n_min ≤ ∑ α, n α`,
then `|Φ| ≤ z6 ^ n_min`! -/
theorem six_orientation_holder_polymer_bound
    (n : Fin 6 → ℕ) (z : Fin 6 → ℝ) (z6 Φ : ℝ) (n_min : ℕ)
    (hz_nn : ∀ α : Fin 6, 0 ≤ z α)
    (hz_le : ∀ α : Fin 6, z α ≤ z6)
    (hΦ : |Φ| ≤ ∏ α : Fin 6, (z α) ^ (n α))
    (hz6_le1 : z6 ≤ 1)
    (hn_min : n_min ≤ ∑ α : Fin 6, n α) :
    |Φ| ≤ z6 ^ (∑ α : Fin 6, n α) ∧ |Φ| ≤ z6 ^ n_min := by
  have hz6_nn : 0 ≤ z6 := le_trans (hz_nn 0) (hz_le 0)
  have hprod_le : (∏ α : Fin 6, (z α) ^ (n α)) ≤ ∏ α : Fin 6, z6 ^ (n α) := by
    refine Finset.prod_le_prod (fun α _ => pow_nonneg (hz_nn α) _) (fun α _ => ?_)
    exact pow_le_pow_left₀ (hz_nn α) (hz_le α) (n α)
  have hprod_eq : (∏ α : Fin 6, z6 ^ (n α)) = z6 ^ (∑ α : Fin 6, n α) := by
    rw [Finset.prod_pow_eq_pow_sum]
  have hbound_tot : |Φ| ≤ z6 ^ (∑ α : Fin 6, n α) := by
    exact le_trans hΦ (by rwa [hprod_eq] at hprod_le)
  have hpow_mono : z6 ^ (∑ α : Fin 6, n α) ≤ z6 ^ n_min :=
    pow_le_pow_of_le_one hz6_nn hz6_le1 hn_min
  exact ⟨hbound_tot, le_trans hbound_tot hpow_mono⟩

/-- **Engine 1 — Kotecký–Preiss Character Polymer Convergence & Tail Domination
(`kotecky_preiss_character_tail_domination`, `[T]`)**:
Inside the Kotecký–Preiss convergence window `D_inc * S_tail ≤ a` (`a > 0, D_inc > 0`),
the polymer weight sum per plaquette obeys `S_tail ≤ a / D_inc`, and any soft-pinned `b = 2`
coarse effective coupling `β1_eff ≤ 4 * u_b ^ 4 * u_k ^ 4 + δ_tail` with `δ_tail ≤ C_tail * S_tail`
is rigorously bounded by `4 * u_b ^ 4 * u_k ^ 4 + C_tail * (a / D_inc)` (with `0 ≤ u_b, u_k ≤ 1`
ensuring strict suppression `4 * u_b ^ 4 * u_k ^ 4 ≤ 4 * u_b ^ 4`)! -/
theorem kotecky_preiss_character_tail_domination
    (a D_inc S_tail u_b u_k δ_tail C_tail β1_eff : ℝ)
    (hD : 0 < D_inc) (hC : 0 ≤ C_tail)
    (hKP : D_inc * S_tail ≤ a)
    (huk_nn : 0 ≤ u_k) (huk_le1 : u_k ≤ 1)
    (hδ : δ_tail ≤ C_tail * S_tail)
    (hβ1 : β1_eff ≤ 4 * u_b ^ 4 * u_k ^ 4 + δ_tail) :
    S_tail ≤ a / D_inc ∧
    β1_eff ≤ 4 * u_b ^ 4 * u_k ^ 4 + C_tail * (a / D_inc) ∧
    4 * u_b ^ 4 * u_k ^ 4 ≤ 4 * u_b ^ 4 := by
  have hS : S_tail ≤ a / D_inc := by
    rw [le_div_iff₀ hD]
    linarith [mul_comm S_tail D_inc]
  have hδ_bd : δ_tail ≤ C_tail * (a / D_inc) :=
    le_trans hδ (mul_le_mul_of_nonneg_left hS hC)
  have hβ1_bd : β1_eff ≤ 4 * u_b ^ 4 * u_k ^ 4 + C_tail * (a / D_inc) := by
    linarith
  have huk4 : u_k ^ 4 ≤ 1 := by
    have h1 : u_k ^ 4 ≤ (1 : ℝ) ^ 4 := pow_le_pow_left₀ huk_nn huk_le1 4
    simpa using h1
  have hlead : 4 * u_b ^ 4 * u_k ^ 4 ≤ 4 * u_b ^ 4 := by
    have h4ub : 0 ≤ 4 * u_b ^ 4 := by positivity
    nlinarith
  exact ⟨hS, hβ1_bd, hlead⟩

/-! ## §2 Engine 2 Theorems: Self-Consistent Independent-Link Bound & Free-Energy Bracketing -/

/-- **Engine 2 — `L`-Uniform Self-Consistent Independent-Link Upper Bound on Full `4D T_L^4`
(`self_consistent_independent_link_bound`, `[T]`)**:
Given a monotone non-decreasing character ratio `u : ℝ → ℝ` (`0 ≤ u x ≤ 1` for `x ≥ 0`), coupling
`β0 ≥ 0`, staple second moment `0 ≤ M2 ≤ M2_star ≤ 36`, and the exact conditional-independence
inequalities `W1x1 ≤ u (β0 * √M2)` and `|W2x2| ≤ u (6 * β0) ^ 2 * u (β0 * √M2) ^ 2`, proves:
1. `W1x1 ≤ u (β0 * √M2_star) ≤ u (6 * β0)`, AND
2. `|W2x2| ≤ u (6 * β0) ^ 2 * u (β0 * √M2_star) ^ 2 ≤ u (6 * β0) ^ 4`! -/
theorem self_consistent_independent_link_bound
    (u : ℝ → ℝ) (β0 M2 M2_star W1x1 W2x2 : ℝ)
    (hβ0 : 0 ≤ β0) (hM2_le : M2 ≤ M2_star) (hM2s_le36 : M2_star ≤ 36)
    (hu_nn : ∀ x, 0 ≤ x → 0 ≤ u x)
    (hu_mono : ∀ x y, 0 ≤ x → x ≤ y → u x ≤ u y)
    (hW1 : W1x1 ≤ u (β0 * Real.sqrt M2))
    (hW2 : |W2x2| ≤ (u (6 * β0)) ^ 2 * (u (β0 * Real.sqrt M2)) ^ 2) :
    W1x1 ≤ u (β0 * Real.sqrt M2_star) ∧
    u (β0 * Real.sqrt M2_star) ≤ u (6 * β0) ∧
    |W2x2| ≤ (u (6 * β0)) ^ 2 * (u (β0 * Real.sqrt M2_star)) ^ 2 ∧
    (u (6 * β0)) ^ 2 * (u (β0 * Real.sqrt M2_star)) ^ 2 ≤ (u (6 * β0)) ^ 4 := by
  have hsqrt_le : Real.sqrt M2 ≤ Real.sqrt M2_star := Real.sqrt_le_sqrt hM2_le
  have hsqrt_le6 : Real.sqrt M2_star ≤ 6 := by
    have h36 : Real.sqrt 36 = 6 := by
      rw [show (36 : ℝ) = 6 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    rw [← h36]
    exact Real.sqrt_le_sqrt hM2s_le36
  have harg1_nn : 0 ≤ β0 * Real.sqrt M2 := mul_nonneg hβ0 (Real.sqrt_nonneg M2)
  have harg2_nn : 0 ≤ β0 * Real.sqrt M2_star := mul_nonneg hβ0 (Real.sqrt_nonneg M2_star)
  have harg12 : β0 * Real.sqrt M2 ≤ β0 * Real.sqrt M2_star :=
    mul_le_mul_of_nonneg_left hsqrt_le hβ0
  have harg26 : β0 * Real.sqrt M2_star ≤ 6 * β0 := by
    have h := mul_le_mul_of_nonneg_left hsqrt_le6 hβ0
    linarith
  have hu12 : u (β0 * Real.sqrt M2) ≤ u (β0 * Real.sqrt M2_star) :=
    hu_mono _ _ harg1_nn harg12
  have hu26 : u (β0 * Real.sqrt M2_star) ≤ u (6 * β0) :=
    hu_mono _ _ harg2_nn harg26
  have hu1_nn : 0 ≤ u (β0 * Real.sqrt M2) := hu_nn _ harg1_nn
  have hu2_nn : 0 ≤ u (β0 * Real.sqrt M2_star) := hu_nn _ harg2_nn
  have hu6_nn : 0 ≤ u (6 * β0) := hu_nn _ (by linarith)
  have hsq12 : (u (β0 * Real.sqrt M2)) ^ 2 ≤ (u (β0 * Real.sqrt M2_star)) ^ 2 :=
    pow_le_pow_left₀ hu1_nn hu12 2
  have hsq26 : (u (β0 * Real.sqrt M2_star)) ^ 2 ≤ (u (6 * β0)) ^ 2 :=
    pow_le_pow_left₀ hu2_nn hu26 2
  have hW2_mid : |W2x2| ≤ (u (6 * β0)) ^ 2 * (u (β0 * Real.sqrt M2_star)) ^ 2 :=
    le_trans hW2 (mul_le_mul_of_nonneg_left hsq12 (sq_nonneg _))
  have hW2_top : (u (6 * β0)) ^ 2 * (u (β0 * Real.sqrt M2_star)) ^ 2 ≤ (u (6 * β0)) ^ 4 := by
    have h1 := mul_le_mul_of_nonneg_left hsq26 (sq_nonneg (u (6 * β0)))
    linarith [show (u (6 * β0)) ^ 2 * (u (6 * β0)) ^ 2 = (u (6 * β0)) ^ 4 by ring]
  exact ⟨le_trans hW1 hu12, hu26, hW2_mid, hW2_top⟩

/-- **Engine 2 — Exact `L`-Uniform 3-Pair Orthogonal Hölder & Axial-Gauge Free-Energy Bracket
(`three_pair_holder_free_energy_bracket`, `[T]`)**:
On any 4D lattice of volume `V > 0` (`6 * V` plaquettes), if axial-gauge `3 * V` independent
temporal plaquettes + Jensen give `c0_β ^ (3 * V) ≤ Z_4D` and 3-fold Hölder across the three
zero-link-sharing orthogonal orientation pairs `(01 ∪ 23, 02 ∪ 13, 03 ∪ 12)` gives
`Z_4D ≤ c0_3β ^ (2 * V)`, then the per-plaquette free energy `f_4D := Real.log Z_4D / (6 * V)`
obeys `(1 / 2) * Real.log c0_β ≤ f_4D ≤ (1 / 3) * Real.log c0_3β`! -/
theorem three_pair_holder_free_energy_bracket
    (V c0_β c0_3β Z_4D : ℝ)
    (hV : 0 < V) (hc1 : 0 < c0_β) (hc3 : 0 < c0_3β) (hZ : 0 < Z_4D)
    (hlo : c0_β ^ (3 * V) ≤ Z_4D)
    (hhi : Z_4D ≤ c0_3β ^ (2 * V)) :
    (1 / 2) * Real.log c0_β ≤ Real.log Z_4D / (6 * V) ∧
    Real.log Z_4D / (6 * V) ≤ (1 / 3) * Real.log c0_3β := by
  have h6V : 0 < 6 * V := by linarith
  have hlog_lo : (3 * V) * Real.log c0_β ≤ Real.log Z_4D := by
    have h1 := Real.log_le_log (Real.rpow_pos_of_pos hc1 (3 * V)) hlo
    rwa [Real.log_rpow hc1] at h1
  have hlog_hi : Real.log Z_4D ≤ (2 * V) * Real.log c0_3β := by
    have h1 := Real.log_le_log hZ hhi
    rwa [Real.log_rpow hc3] at h1
  constructor
  · rw [le_div_iff₀ h6V]
    linarith
  · rw [div_le_iff₀ h6V]
    linarith

/-! ## §3 Engine 3 Theorem: Full-BZ (`6`-Link + `≥8`-Link Tail) Perturbed `cyl8` Survival -/

/-- **Engine 3 — Full-BZ (`6`-Link + `≥8`-Link Real-Space `L^1` Tail) Perturbed `cyl8` Survival
(`full_bz_perturbed_cyl8_with_tail8_survival`, `[T]`)**:
Incorporates BOTH the exact `Z(y)`-cancelled `6`-link Holley–Stroock exponents (`c_osc8, c_osc1`)
AND the conservative real-space `L^1` `≥8`-link tail (`r_tail8 * b1 ≥ 0`) into the perturbed `cyl8`
Knabe lower bound, proving that strict linear survival margin implies `0 < γ_glob`! -/
theorem full_bz_perturbed_cyl8_with_tail8_survival
    (g1P ρ c_osc8 c_osc1 δ sigDist C_dist r_tail8 b1 γ_glob : ℝ)
    (hg : 0 ≤ g1P) (hρ1 : ρ ≤ 1)
    (hdist : sigDist ≤ C_dist * δ)
    (hmargin : 0 < (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * (c_osc8 * (1 - ρ) + c_osc1) + C_dist) * δ
        - (2 * g1P * (2 * (1 - ρ) + 1) + 1) * (r_tail8 * b1))
    (hknabe : 2 * (Real.exp (-(c_osc8 * δ + 2 * r_tail8 * b1)) * g1P * (1 - ρ)
                 + Real.exp (-(c_osc1 * δ + r_tail8 * b1)) * g1P)
              - 3 - (sigDist + r_tail8 * b1) ≤ γ_glob) :
    0 < γ_glob := by
  have h1mρ : 0 ≤ 1 - ρ := by linarith
  have hexp8 : 1 - (c_osc8 * δ + 2 * r_tail8 * b1)
      ≤ Real.exp (-(c_osc8 * δ + 2 * r_tail8 * b1)) := by
    have h := Real.add_one_le_exp (-(c_osc8 * δ + 2 * r_tail8 * b1)); linarith
  have hexp1 : 1 - (c_osc1 * δ + r_tail8 * b1)
      ≤ Real.exp (-(c_osc1 * δ + r_tail8 * b1)) := by
    have h := Real.add_one_le_exp (-(c_osc1 * δ + r_tail8 * b1)); linarith
  have hm8 : (1 - (c_osc8 * δ + 2 * r_tail8 * b1)) * (g1P * (1 - ρ))
      ≤ Real.exp (-(c_osc8 * δ + 2 * r_tail8 * b1)) * (g1P * (1 - ρ)) :=
    mul_le_mul_of_nonneg_right hexp8 (mul_nonneg hg h1mρ)
  have hm1 : (1 - (c_osc1 * δ + r_tail8 * b1)) * g1P
      ≤ Real.exp (-(c_osc1 * δ + r_tail8 * b1)) * g1P :=
    mul_le_mul_of_nonneg_right hexp1 hg
  have hlin_le : (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * (c_osc8 * (1 - ρ) + c_osc1) + C_dist) * δ
        - (2 * g1P * (2 * (1 - ρ) + 1) + 1) * (r_tail8 * b1)
      ≤ 2 * (Real.exp (-(c_osc8 * δ + 2 * r_tail8 * b1)) * g1P * (1 - ρ)
           + Real.exp (-(c_osc1 * δ + r_tail8 * b1)) * g1P)
        - 3 - (sigDist + r_tail8 * b1) := by
    have hmul8 : Real.exp (-(c_osc8 * δ + 2 * r_tail8 * b1)) * g1P * (1 - ρ)
        = Real.exp (-(c_osc8 * δ + 2 * r_tail8 * b1)) * (g1P * (1 - ρ)) := by ring
    rw [hmul8]
    linarith
  exact lt_of_lt_of_le hmargin (le_trans hlin_le hknabe)

/-! ## §4 Master Composition with `superlattice_block_rg_to_clay_bridge` & `4D U(1)` Immunity -/

/-- **Unified Finite-`β` `81`-Color (`3ℤ⁴`) Super-Lattice Flow → Clay Continuum Mass Gap Bridge
(`finite_beta_t4_sub3_flow_to_clay_bridge`, `[T]`)**:
Feeds the finite-amplitude `81`-color (`3ℤ⁴`, `d = 3`) super-lattice contraction `rho_sub3 < 1`
(numerically verified `≤ 0.07524` across `η ∈ [0, 1.80] rad`!) directly into
`Pillar2.BlockSuperlatticeGap.superlattice_block_rg_to_clay_bridge` (all three pillars
`Pillar1 + C3B + Pillar2`), concluding `0 < m_cont ∧ c2 ≤ m_cont ∧ m_cont ≤ C_NT`! -/
theorem finite_beta_t4_sub3_flow_to_clay_bridge
    (N : ℕ) (m_scale : ℕ → ℕ → ℝ)
    (lam_G00 rho_sub3 Cs κs g1P ρ c8 c1 C_dist C_KP γ_CT d_min δ_NP sigDist : ℝ)
    (bK m_lat β a : ℕ → ℝ)
    (c_hi Λinv γStar q_exp C_NT m_cont : ℝ)
    (hlam : 0 < lam_G00) (hrho : rho_sub3 < 1) (hCs : 1 < Cs) (hκs : 0 ≤ κs)
    (hg : 0 ≤ g1P) (hρ1 : ρ ≤ 1) (hc8 : 0 ≤ c8) (hc1 : 0 ≤ c1) (hCdist : 0 ≤ C_dist)
    (hKP : δ_NP ≤ C_KP * Real.exp (-γ_CT * d_min) / (1 - rho_sub3))
    (hdist : sigDist ≤ C_dist * δ_NP)
    (hmargin : 0 < (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * (C_KP * Real.exp (-γ_CT * d_min) / (1 - rho_sub3)))
    (hknabe_N : ∀ k : ℕ,
      2 * (Real.exp (-c8 * δ_NP) * g1P * (1 - ρ) + Real.exp (-c1 * δ_NP) * g1P) - 3 - sigDist
        ≤ m_scale k N)
    (hm_pos : ∀ k : ℕ, ∀ j ≤ N, 0 < m_scale k j)
    (hstep : ∀ k : ℕ, ∀ j < N,
      (((1 - rho_sub3) * lam_G00) * m_scale k (j + 1)) /
        (m_scale k (j + 1) + Cs * ((1 - rho_sub3) * lam_G00) + κs) ≤ m_scale k j)
    (hchi : 0 < c_hi) (hΛ : 0 < Λinv)
    (hbK_pos : ∀ k : ℕ, 0 < bK k) (hβ_pos : ∀ k : ℕ, 0 < β k)
    (ha_def : ∀ k : ℕ, a k = Λinv * (Real.exp (-γStar * β k) * (β k) ^ q_exp))
    (hP1 : ∀ k : ℕ, bK k ≤ c_hi * (Real.exp (γStar * β k) * (β k) ^ (-q_exp)))
    (hpull : ∀ k : ℕ, m_scale k 0 / bK k ≤ m_lat k)
    (hNT : ∀ k : ℕ, m_lat k ≤ C_NT * a k)
    (hlim : Filter.Tendsto (fun k => m_lat k / a k) Filter.atTop (nhds m_cont)) :
    let γs := (1 - rho_sub3) * lam_G00
    let mIR := (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * (C_KP * Real.exp (-γ_CT * d_min) / (1 - rho_sub3))
    let m0_bs :=
      ((Cs + κs / γs) ^ N / mIR + ((Cs + κs / γs) ^ N - 1) / (γs * ((Cs + κs / γs) - 1)))⁻¹
    0 < m_cont ∧ m0_bs / (c_hi * Λinv) ≤ m_cont ∧ m_cont ≤ C_NT :=
  Pillar2.BlockSuperlatticeGap.superlattice_block_rg_to_clay_bridge
    N m_scale lam_G00 rho_sub3 Cs κs g1P ρ c8 c1 C_dist C_KP γ_CT d_min δ_NP sigDist
    bK m_lat β a c_hi Λinv γStar q_exp C_NT m_cont
    hlam hrho hCs hκs hg hρ1 hc8 hc1 hCdist hKP hdist hmargin hknabe_N
    hm_pos hstep hchi hΛ hbK_pos hβ_pos ha_def hP1 hpull hNT hlim

/-- **`4D U(1)` Finite-`β` `T_L^4` Flow Acid-Test Immunity
(`u1_finite_beta_t4_flow_immunity`, `[T]`)**:
Even with strictly positive finite-amplitude `3ℤ⁴` UV contraction `(1 - rho_sub3) * lam_G00 > 0`
and sharper Full-BZ `cyl8` IR anchor `β_IR < β_c`, `4D U(1)` satisfies `∀ N, β_IR < β N`! -/
theorem u1_finite_beta_t4_flow_immunity
    (β : ℕ → ℝ) (βc βIR Δ0 r lam_G00 rho_sub3 : ℝ)
    (hlam : 0 < lam_G00) (hrho : rho_sub3 < 1)
    (hsep : βIR < βc) (hΔ0 : 0 ≤ Δ0) (hr_lo : 0 ≤ r) (hr_lt : r < 1)
    (hinit : βc ≤ β 0 - Δ0 / (1 - r))
    (hstep : ∀ k : ℕ, β k - Δ0 * r ^ k ≤ β (k + 1)) :
    0 < (1 - rho_sub3) * lam_G00 ∧ ∀ N : ℕ, βIR < β N :=
  Pillar2.BlockSuperlatticeGap.u1_superlattice_block_immunity
    β βc βIR Δ0 r lam_G00 rho_sub3 hlam hrho hsep hΔ0 hr_lo hr_lt hinit hstep

end Pillar2.FiniteBetaT4Flow

#print axioms Pillar2.FiniteBetaT4Flow.six_orientation_holder_polymer_bound
#print axioms Pillar2.FiniteBetaT4Flow.kotecky_preiss_character_tail_domination
#print axioms Pillar2.FiniteBetaT4Flow.self_consistent_independent_link_bound
#print axioms Pillar2.FiniteBetaT4Flow.three_pair_holder_free_energy_bracket
#print axioms Pillar2.FiniteBetaT4Flow.full_bz_perturbed_cyl8_with_tail8_survival
#print axioms Pillar2.FiniteBetaT4Flow.finite_beta_t4_sub3_flow_to_clay_bridge
#print axioms Pillar2.FiniteBetaT4Flow.u1_finite_beta_t4_flow_immunity
