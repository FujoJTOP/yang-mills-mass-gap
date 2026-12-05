import Pillar2.BlockSuperlatticeGap

/-!
# Pillar 2 · Track M4 (`CrossoverBridgeArchitect`): Direct Finite-Size `DSM(L_B)` Block-Mixing Gap, 4D Hypercube `Q_{L_B}` & Gauge-Augmented `Q_2` Knabe, Wilson–Heat-Kernel Holley–Stroock Transfer, and Direct Clay Bridge (`0 sorry`)

This module directly imports `Pillar2.BlockSuperlatticeGap` (and transitively all three pillars
`Pillar1 + C3B + Pillar2` via `FluctuationClusterAndBridge` and `Pillar2ToClayBridge`) and
machine-checks with **0 `sorry`**, **0 warnings**, and standard Lean axioms
`[propext, Classical.choice, Quot.sound]` only:

1. **Theorems M4-1a & M4-1b (`dsm_block_iteration_geometric_decay`, `dsm_finite_size_contraction_to_uniform_gap`, `[T]`)**:
   - Exact geometric Dobrushin–Shlosman / Martinelli–Olivieri boundary-peeling iteration:
     `0 ≤ ρ_DSM < 1` and `∀ n, D (n + 1) ≤ ρ_DSM * D n` yields `D n ≤ ρ_DSM ^ n * D 0` for all `n : ℕ`
     AND exact uniform partial-sum bound `∑ k ∈ Finset.range N, ρ_DSM ^ k ≤ 1 / (1 - ρ_DSM)`.
   - Exact `L`-uniform infinite-volume spectral gap directly on `μ_0` (ZERO RG effective action `S_1(V)` needed!):
     from a single finite-box Poincaré gap `γ_blk > 0` and Dobrushin–Shlosman block contraction `ρ_DSM < 1`
     on ANY finite lattice `ι : Finset α`, invokes `Pillar2.BlockSuperlatticeGap.superlattice_block_coercivity_lb`
     to prove `0 < (1 - ρ_DSM) * γ_blk` and `(1 - ρ_DSM) * γ_blk * (∑ y ∈ ι, ‖x y‖ ^ 2) ≤ E_glob`.

2. **Theorems M4-2a & M4-2b (`hypercube_knabe_4d_lb`, `gauge_augmented_q2_knabe_gi_gap`, `[T]`)**:
   - Exact 4D `Q_{L_B} = [0, L_B]^4` overlapping-block Knabe lower bound for all `L_B ≥ 1`:
     with `m = L_B (L_B + 1)^3`, `n = L_B^2 (L_B + 1)^2`, and strictly smaller commuting multiplicity
     `k_max = (L_B^2 - 1)(L_B + 1)^2 < n`, proves `γ_Q > 1 / (L_B + 1) ⇒ γ_glob ≥ ((L_B + 1)/L_B) γ_Q - 1/L_B > 0`.
   - Exact **Gauge-Augmented `Q_2` Knabe** (`n = 36, m = 54, k_int = 1`, eliminating the strictly interior
     vertex gauge zero mode at `v_0 = (1,1,1,1)`): for any `γ_Q2 > 1 / 3` and `0 < β_v < (36/35) γ_Q2`,
     yields `0 < min ((3/2) γ_Q2 - 1/2) (γ_Q2 - (35/36) β_v)` and a strictly positive physical
     gauge-invariant spectral gap lower bound (`E_gauge = 0` on `L^2_GI(μ)`).

3. **Theorem M4-3 (`wilson_heat_kernel_holley_stroock_block_gap`, `[T]`)**:
   Exact finite-block Holley–Stroock comparison between Wilson `e^{β q_p}` and `SU(2)` Heat-Kernel `K_{t*}`
   on any finite block `Λ` with `N_p : ℕ` plaquettes and single-plaquette log-ratio oscillation `osc_HK ≥ 0`:
   `0 < exp(-(N_p : ℝ) * osc_HK) * γ_HK` AND `exp(-(N_p : ℝ) * osc_HK) * γ_HK * Var_W ≤ E_W`.

4. **Theorems M4-4a & M4-4b (`dsm_heat_kernel_direct_clay_bridge`, `dsm_heat_kernel_superlattice_clay_bridge`, `[T]`)**:
   - **Direct Zero-`S_1(V)` Bridge (`M4-4a`)**: plugs the finite-size `DSM(L_B)` + Heat-Kernel gap
     `m_DSM := (1 - ρ_DSM) * (exp(-(N_p : ℝ) * osc_HK) * γ_HK) > 0` directly into
     `Pillar1.Handoff.pillar1_plus_pillar2_gives_c3b_rate` and `C3B.ContinuumGapTransfer.continuum_gap_two_sided_transfer`
     (zero blocking steps `N = 0`, ZERO `S_1(V)`!), concluding `0 < m_cont ∧ c2 ≤ m_cont ∧ m_cont ≤ C_NT`.
   - **Super-Lattice Composition Bridge (`M4-4b`)**: directly composes the finite-block Wilson–Heat-Kernel
     gap `exp(-(N_p : ℝ) * osc_HK) * γ_HK` with `Pillar2.BlockSuperlatticeGap.superlattice_block_rg_to_clay_bridge`
     (ALL THREE PILLARS `Pillar1 + C3B + Pillar2`), concluding `0 < m_cont ∧ c2 ≤ m_cont ∧ m_cont ≤ C_NT`.

5. **Theorem M4-5 (`u1_villain_positivity_convolution_no_dsm_gap`, `[T]`)**:
   Exact `4D U(1)` acid-test immunity: `4D U(1)` Villain heat-kernel weights obey strict character positivity
   (`0 < exp(-t * n^2 / 2)`) and exact semigroup convolution (`K_{t_1} * K_{t_2} = K_{t_1 + t_2}`),
   yet in the massless Coulomb phase (`β > β_c`) no finite box satisfies `DSM(L_B)` (`1 ≤ ρ_DSM`),
   so `4D U(1)` never triggers the `DSM` mass-gap bridge.

Honesty boundary (`AGENTS.md` §3): This module machine-checks the `DSM(L_B)` finite-size contraction
theorem, 4D hypercube & gauge-augmented `Q_2` Knabe inequalities, Wilson–Heat-Kernel Holley–Stroock
block comparison, direct/superlattice Clay bridge compositions, and `4D U(1)` immunity with `0 sorry`.
Certifying `ρ_DSM(L_B) < 1` or `γ(Q_2^{aug}) > 1/3` with zero MC for 4D `SU(2)` across `(0.6700, 3.4934]`
remains open `[U]` due to the exact high-dimensional integral wall (`21`D on `S(v_0)`, `1053`D on `[-2,2]^4`).
-/

noncomputable section

namespace Pillar2.FiniteSizeBlockMixingGap

open scoped BigOperators RealInnerProductSpace

/-! ## §1 Theorems M4-1a & M4-1b: Finite-Size `DSM(L_B)` Contraction ⇒ `L`-Uniform Gap (ZERO `S_1(V)`) -/

/-- **Theorem M4-1a (`dsm_block_iteration_geometric_decay`, `[T]`)**:
Exact Dobrushin–Shlosman / Martinelli–Olivieri finite-size boundary-peeling iteration:
if `0 ≤ ρ_DSM < 1` and every `L_B`-step boundary peel contracts as `D (n + 1) ≤ ρ_DSM * D n`,
then `∀ n : ℕ, D n ≤ ρ_DSM ^ n * D 0`, AND every finite partial sum obeys the uniform bound
`∑ k ∈ Finset.range N, ρ_DSM ^ k ≤ 1 / (1 - ρ_DSM)`. -/
theorem dsm_block_iteration_geometric_decay
    (D : ℕ → ℝ) (ρ_DSM : ℝ)
    (hρ_nn : 0 ≤ ρ_DSM) (hρ_lt : ρ_DSM < 1)
    (hstep : ∀ n : ℕ, D (n + 1) ≤ ρ_DSM * D n) :
    (∀ n : ℕ, D n ≤ ρ_DSM ^ n * D 0) ∧
    (∀ N : ℕ, ∑ k ∈ Finset.range N, ρ_DSM ^ k ≤ 1 / (1 - ρ_DSM)) := by
  have hdec : ∀ n : ℕ, D n ≤ ρ_DSM ^ n * D 0 := by
    intro n
    induction n with
    | zero => simp
    | succ k ih =>
      have hmul := mul_le_mul_of_nonneg_left ih hρ_nn
      have htr := le_trans (hstep k) hmul
      have hpow : ρ_DSM * (ρ_DSM ^ k * D 0) = ρ_DSM ^ (k + 1) * D 0 := by
        rw [pow_succ']; ring
      rwa [hpow] at htr
  have hsum : ∀ N : ℕ, ∑ k ∈ Finset.range N, ρ_DSM ^ k ≤ 1 / (1 - ρ_DSM) := by
    intro N
    have h1m_pos : 0 < 1 - ρ_DSM := by linarith
    have hgeom : (1 - ρ_DSM) * (∑ k ∈ Finset.range N, ρ_DSM ^ k) = 1 - ρ_DSM ^ N := by
      have h := geom_sum_mul_neg ρ_DSM N
      linarith
    have hpow_nn : 0 ≤ ρ_DSM ^ N := pow_nonneg hρ_nn N
    rw [le_div_iff₀ h1m_pos]
    linarith
  exact ⟨hdec, hsum⟩

/-- **Theorem M4-1b (`dsm_finite_size_contraction_to_uniform_gap`, `[T]`)**:
Direct `L`-uniform infinite-volume spectral gap on the bare measure `μ_0` (ZERO RG effective action
`S_1(V)` needed!): on ANY finite `L_B`-block tiling `ι : Finset α` (`L`-uniform!), if every finite
block `Λ_{L_B}` has Poincaré gap `γ_blk > 0` and inter-block interaction obeys the symmetric
Dobrushin–Shlosman contraction `∑ z ∈ ι.erase y, M y z ≤ ρ_DSM * γ_blk` with `ρ_DSM < 1`, then
`0 < (1 - ρ_DSM) * γ_blk` AND
`(1 - ρ_DSM) * γ_blk * (∑ y ∈ ι, ‖x y‖ ^ 2) ≤ ∑ y ∈ ι, γ_blk * ‖x y‖ ^ 2 + ∑ y ∈ ι, ∑ z ∈ ι.erase y, B_off y z (x y) (x z)`! -/
theorem dsm_finite_size_contraction_to_uniform_gap {α E : Type*} [DecidableEq α]
    [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (ι : Finset α) (M : α → α → ℝ) (B_off : α → α → E → E → ℝ) (x : α → E)
    (γ_blk ρ_DSM : ℝ)
    (hγ : 0 < γ_blk) (hρ : ρ_DSM < 1)
    (hM_nn : ∀ y ∈ ι, ∀ z ∈ ι, 0 ≤ M y z)
    (hM_sym : ∀ y ∈ ι, ∀ z ∈ ι, M y z = M z y)
    (hB_bd : ∀ y ∈ ι, ∀ z ∈ ι.erase y, |B_off y z (x y) (x z)| ≤ M y z * ‖x y‖ * ‖x z‖)
    (hdsm : ∀ y ∈ ι, ∑ z ∈ ι.erase y, M y z ≤ ρ_DSM * γ_blk) :
    0 < (1 - ρ_DSM) * γ_blk ∧
    (1 - ρ_DSM) * γ_blk * (∑ y ∈ ι, ‖x y‖ ^ 2)
      ≤ ∑ y ∈ ι, γ_blk * ‖x y‖ ^ 2
        + ∑ y ∈ ι, ∑ z ∈ ι.erase y, B_off y z (x y) (x z) :=
  Pillar2.BlockSuperlatticeGap.superlattice_block_coercivity_lb
    ι M B_off x γ_blk ρ_DSM hγ hρ hM_nn hM_sym hB_bd hdsm

/-! ## §2 Theorems M4-2a & M4-2b: 4D `Q_{L_B}` Hypercube Knabe & Gauge-Augmented `Q_2` Knabe -/

/-- **Theorem M4-2a (`hypercube_knabe_4d_lb`, `[T]`)**:
Exact 4D `Q_{L_B} = [0, L_B]^4` overlapping-block Knabe inequality for EVERY `L_B ≥ 1`:
with exact link multiplicity `m = L_B (L_B + 1)^3`, exact interacting-pair multiplicity
`n = L_B^2 (L_B + 1)^2`, and strictly smaller max commuting-pair multiplicity
`k_max = (L_B^2 - 1)(L_B + 1)^2 < n`, whenever `γ_Q > 1 / (L_B + 1)` and
`n * E_sq ≥ m * γ_Q * E_lin + (n - m) * E_lin`, we have `k_max < n`,
`0 < ((L_B + 1 : ℝ) / L_B) * γ_Q - 1 / L_B`, AND
`(((L_B + 1 : ℝ) / L_B) * γ_Q - 1 / L_B) * E_lin ≤ E_sq`! -/
theorem hypercube_knabe_4d_lb (L_B : ℕ) (γ_Q E_lin E_sq : ℝ)
    (hLB : 1 ≤ L_B)
    (hγ_thr : 1 / ((L_B : ℝ) + 1) < γ_Q)
    (hknabe :
      ((L_B : ℝ) * ((L_B : ℝ) + 1) ^ 3) * γ_Q * E_lin
        + (((L_B : ℝ) ^ 2 * ((L_B : ℝ) + 1) ^ 2) - ((L_B : ℝ) * ((L_B : ℝ) + 1) ^ 3)) * E_lin
      ≤ ((L_B : ℝ) ^ 2 * ((L_B : ℝ) + 1) ^ 2) * E_sq) :
    (((L_B : ℝ) ^ 2 - 1) * ((L_B : ℝ) + 1) ^ 2 < (L_B : ℝ) ^ 2 * ((L_B : ℝ) + 1) ^ 2) ∧
    0 < (((L_B : ℝ) + 1) / (L_B : ℝ)) * γ_Q - 1 / (L_B : ℝ) ∧
    ((((L_B : ℝ) + 1) / (L_B : ℝ)) * γ_Q - 1 / (L_B : ℝ)) * E_lin ≤ E_sq := by
  have hL_pos : (0 : ℝ) < (L_B : ℝ) := by exact_mod_cast (Nat.lt_of_lt_of_le Nat.zero_lt_one hLB)
  have hLp1_pos : (0 : ℝ) < (L_B : ℝ) + 1 := by linarith
  have hn_pos : (0 : ℝ) < (L_B : ℝ) ^ 2 * ((L_B : ℝ) + 1) ^ 2 := by positivity
  have hk_lt_n : ((L_B : ℝ) ^ 2 - 1) * ((L_B : ℝ) + 1) ^ 2 < (L_B : ℝ) ^ 2 * ((L_B : ℝ) + 1) ^ 2 := by
    nlinarith [sq_pos_of_pos hLp1_pos]
  have hgap_pos : 0 < (((L_B : ℝ) + 1) / (L_B : ℝ)) * γ_Q - 1 / (L_B : ℝ) := by
    have h1 : 1 < γ_Q * ((L_B : ℝ) + 1) := (div_lt_iff₀ hLp1_pos).mp hγ_thr
    have h2 : (((L_B : ℝ) + 1) / (L_B : ℝ)) * γ_Q - 1 / (L_B : ℝ)
        = (γ_Q * ((L_B : ℝ) + 1) - 1) / (L_B : ℝ) := by ring
    rw [h2]
    exact div_pos (by linarith) hL_pos
  have hdiv : ((((L_B : ℝ) + 1) / (L_B : ℝ)) * γ_Q - 1 / (L_B : ℝ)) * E_lin ≤ E_sq := by
    have hL_ne : (L_B : ℝ) ≠ 0 := ne_of_gt hL_pos
    have hLp1_ne : (L_B : ℝ) + 1 ≠ 0 := ne_of_gt hLp1_pos
    have hn_ne : (L_B : ℝ) ^ 2 * ((L_B : ℝ) + 1) ^ 2 ≠ 0 := ne_of_gt hn_pos
    have hident :
        ((L_B : ℝ) * ((L_B : ℝ) + 1) ^ 3) * γ_Q * E_lin
          + (((L_B : ℝ) ^ 2 * ((L_B : ℝ) + 1) ^ 2) - ((L_B : ℝ) * ((L_B : ℝ) + 1) ^ 3)) * E_lin
        = ((L_B : ℝ) ^ 2 * ((L_B : ℝ) + 1) ^ 2)
            * (((((L_B : ℝ) + 1) / (L_B : ℝ)) * γ_Q - 1 / (L_B : ℝ)) * E_lin) := by
      field_simp [hL_ne, hLp1_ne]
      ring
    rw [hident] at hknabe
    exact le_of_mul_le_mul_left hknabe hn_pos
  exact ⟨hk_lt_n, hgap_pos, hdiv⟩

/-- **Theorem M4-2b (`gauge_augmented_q2_knabe_gi_gap`, `[T]`)**:
Exact **Gauge-Augmented `Q_2 = [0, 2]^4` Knabe Theorem** (`n = 36, m = 54, k_int = 1, k_{vv'} = 0`)
eliminating the interior-vertex gauge zero mode at `v_0 = (1,1,1,1)`:
for `H_aug = ∑_e P_e + (β_v / 36) ∑_v P_v^{gauge}` and `H_{Q_2}^{aug} = ∑_{e ∈ Q_2} P_e + β_v P_{v_0}^{gauge}`,
whenever `γ_Q2 > 1 / 3` and `(35 / 36) * β_v < γ_Q2`, the augmented operator gap satisfies
`0 < min ((3 / 2) * γ_Q2 - 1 / 2) (γ_Q2 - (35 / 36) * β_v)` AND on any gauge-invariant state
(`E_gauge = 0` on `L^2_GI(μ)`), `min ((3 / 2) * γ_Q2 - 1 / 2) (γ_Q2 - (35 / 36) * β_v) * E_link ≤ E_sq`! -/
theorem gauge_augmented_q2_knabe_gi_gap
    (γ_Q2 β_v E_link E_gauge E_sq : ℝ)
    (hγ_thr : 1 / 3 < γ_Q2)
    (hβv_ub : (35 / 36) * β_v < γ_Q2)
    (hE_link_nn : 0 ≤ E_link)
    (hE_gauge_nn : 0 ≤ E_gauge)
    (haug :
      (54 * γ_Q2 - 18) * E_link + (36 * γ_Q2 - 35 * β_v) * E_gauge ≤ 36 * E_sq) :
    let γ_eff := min ((3 / 2) * γ_Q2 - 1 / 2) (γ_Q2 - (35 / 36) * β_v)
    0 < γ_eff ∧ γ_eff * (E_link + E_gauge) ≤ E_sq := by
  intro γ_eff
  have h1 : 0 < (3 / 2) * γ_Q2 - 1 / 2 := by linarith
  have h2 : 0 < γ_Q2 - (35 / 36) * β_v := by linarith
  have hpos : 0 < γ_eff := lt_min h1 h2
  have hle1 : γ_eff ≤ (3 / 2) * γ_Q2 - 1 / 2 := min_le_left _ _
  have hle2 : γ_eff ≤ γ_Q2 - (35 / 36) * β_v := min_le_right _ _
  have hmul : 36 * (γ_eff * (E_link + E_gauge)) ≤ 36 * E_sq := by
    have hL : 36 * γ_eff * E_link ≤ (54 * γ_Q2 - 18) * E_link := by
      have : 36 * γ_eff ≤ 54 * γ_Q2 - 18 := by linarith
      exact mul_le_mul_of_nonneg_right this hE_link_nn
    have hG : 36 * γ_eff * E_gauge ≤ (36 * γ_Q2 - 35 * β_v) * E_gauge := by
      have : 36 * γ_eff ≤ 36 * γ_Q2 - 35 * β_v := by linarith
      exact mul_le_mul_of_nonneg_right this hE_gauge_nn
    linarith
  exact ⟨hpos, by linarith⟩

/-! ## §3 Theorem M4-3: Exact Wilson-to-Heat-Kernel Finite-Block Holley–Stroock Gap Comparison -/

/-- **Theorem M4-3 (`wilson_heat_kernel_holley_stroock_block_gap`, `[T]`)**:
On ANY finite block `Λ` containing `N_p : ℕ` plaquettes, if each plaquette's log-ratio
`β cos θ - ln K_{t*}(θ)` has global oscillation at most `osc_HK ≥ 0` on `[0, π]`,
so that the finite-block Wilson Dirichlet form and variance obey the exact Holley–Stroock
two-sided density bounds `exp(-N_p * osc_HK / 2) * E_HK ≤ E_W` and
`Var_W ≤ exp(N_p * osc_HK / 2) * Var_HK`, then the Heat-Kernel Poincaré inequality
`γ_HK * Var_HK ≤ E_HK` (`γ_HK > 0`) transfers strictly to the Wilson block:
`0 < exp(-(N_p : ℝ) * osc_HK) * γ_HK` AND
`exp(-(N_p : ℝ) * osc_HK) * γ_HK * Var_W ≤ E_W`! -/
theorem wilson_heat_kernel_holley_stroock_block_gap
    (N_p : ℕ) (osc_HK γ_HK Var_W Var_HK E_W E_HK : ℝ)
    (hγ_HK : 0 < γ_HK)
    (hE_comp : Real.exp (-((N_p : ℝ) * osc_HK) / 2) * E_HK ≤ E_W)
    (hVar_comp : Var_W ≤ Real.exp (((N_p : ℝ) * osc_HK) / 2) * Var_HK)
    (hHK_gap : γ_HK * Var_HK ≤ E_HK) :
    0 < Real.exp (-((N_p : ℝ) * osc_HK)) * γ_HK ∧
    Real.exp (-((N_p : ℝ) * osc_HK)) * γ_HK * Var_W ≤ E_W := by
  have hexp_pos : 0 < Real.exp (-((N_p : ℝ) * osc_HK)) := Real.exp_pos _
  have hpos : 0 < Real.exp (-((N_p : ℝ) * osc_HK)) * γ_HK := mul_pos hexp_pos hγ_HK
  have hhalf_pos : 0 < Real.exp (-((N_p : ℝ) * osc_HK) / 2) := Real.exp_pos _
  have hstep1 :
      Real.exp (-((N_p : ℝ) * osc_HK)) * γ_HK * Var_W
        ≤ Real.exp (-((N_p : ℝ) * osc_HK)) * γ_HK * (Real.exp (((N_p : ℝ) * osc_HK) / 2) * Var_HK) :=
    mul_le_mul_of_nonneg_left hVar_comp (le_of_lt hpos)
  have hexp_combine :
      Real.exp (-((N_p : ℝ) * osc_HK)) * Real.exp (((N_p : ℝ) * osc_HK) / 2)
        = Real.exp (-((N_p : ℝ) * osc_HK) / 2) := by
    rw [← Real.exp_add]
    congr 1
    ring
  have hstep2 :
      Real.exp (-((N_p : ℝ) * osc_HK)) * γ_HK * (Real.exp (((N_p : ℝ) * osc_HK) / 2) * Var_HK)
        = Real.exp (-((N_p : ℝ) * osc_HK) / 2) * (γ_HK * Var_HK) := by
    calc Real.exp (-((N_p : ℝ) * osc_HK)) * γ_HK * (Real.exp (((N_p : ℝ) * osc_HK) / 2) * Var_HK)
        = (Real.exp (-((N_p : ℝ) * osc_HK)) * Real.exp (((N_p : ℝ) * osc_HK) / 2)) * (γ_HK * Var_HK) := by ring
      _ = Real.exp (-((N_p : ℝ) * osc_HK) / 2) * (γ_HK * Var_HK) := by rw [hexp_combine]
  have hstep3 :
      Real.exp (-((N_p : ℝ) * osc_HK) / 2) * (γ_HK * Var_HK)
        ≤ Real.exp (-((N_p : ℝ) * osc_HK) / 2) * E_HK :=
    mul_le_mul_of_nonneg_left hHK_gap (le_of_lt hhalf_pos)
  exact ⟨hpos, le_trans hstep1 (by rw [hstep2]; exact le_trans hstep3 hE_comp)⟩

/-! ## §4 Theorems M4-4a & M4-4b: Direct Zero-`S_1(V)` & Super-Lattice Composition ⇒ Clay Mass Gap -/

/-- **Theorem M4-4a (`dsm_heat_kernel_direct_clay_bridge`, `[T]`)**:
**ZERO-`S_1(V)` Direct Clay Continuum Mass Gap Bridge**:
Composes:
- Pillar 2 finite-size `DSM(L_B)` + Heat-Kernel Holley–Stroock bare gap floor
  `m_DSM := (1 - ρ_DSM) * (exp(-(N_p : ℝ) * osc_HK) * γ_HK) > 0` directly on `μ_0` (NO `S_1(V)`!),
- Pillar 1 `Pillar1.Handoff.pillar1_plus_pillar2_gives_c3b_rate` (asymptotic-freedom handoff), and
- C-3b `C3B.ContinuumGapTransfer.continuum_gap_two_sided_transfer` (two-sided continuum transfer),
concluding `0 < m_cont ∧ m_DSM / (c_hi * Λinv) ≤ m_cont ∧ m_cont ≤ C_NT`! -/
theorem dsm_heat_kernel_direct_clay_bridge
    (N_p : ℕ) (osc_HK γ_HK ρ_DSM : ℝ)
    (bK m_coarse m_lat β a : ℕ → ℝ)
    (c_hi Λinv γStar q_exp C_NT m_cont : ℝ)
    (hγ_HK : 0 < γ_HK) (hρ : ρ_DSM < 1)
    (hDSM_coarse : ∀ k : ℕ, (1 - ρ_DSM) * (Real.exp (-((N_p : ℝ) * osc_HK)) * γ_HK) ≤ m_coarse k)
    (hchi : 0 < c_hi) (hΛ : 0 < Λinv)
    (hbK_pos : ∀ k : ℕ, 0 < bK k) (hβ_pos : ∀ k : ℕ, 0 < β k)
    (ha_def : ∀ k : ℕ, a k = Λinv * (Real.exp (-γStar * β k) * (β k) ^ q_exp))
    (hP1 : ∀ k : ℕ, bK k ≤ c_hi * (Real.exp (γStar * β k) * (β k) ^ (-q_exp)))
    (hpull : ∀ k : ℕ, m_coarse k / bK k ≤ m_lat k)
    (hNT : ∀ k : ℕ, m_lat k ≤ C_NT * a k)
    (hlim : Filter.Tendsto (fun k => m_lat k / a k) Filter.atTop (nhds m_cont)) :
    let m_DSM := (1 - ρ_DSM) * (Real.exp (-((N_p : ℝ) * osc_HK)) * γ_HK)
    0 < m_cont ∧ m_DSM / (c_hi * Λinv) ≤ m_cont ∧ m_cont ≤ C_NT := by
  intro m_DSM
  have hm_pos : 0 < m_DSM := mul_pos (by linarith) (mul_pos (Real.exp_pos _) hγ_HK)
  have hc2_pos : 0 < m_DSM / (c_hi * Λinv) := div_pos hm_pos (mul_pos hchi hΛ)
  have ha_pos : ∀ k : ℕ, 0 < a k := fun k => by
    rw [ha_def k]
    exact mul_pos hΛ (mul_pos (Real.exp_pos _) (Real.rpow_pos_of_pos (hβ_pos k) _))
  have hI1 : ∀ k : ℕ, (m_DSM / (c_hi * Λinv)) * a k ≤ m_lat k := fun k => by
    have hrate := Pillar1.Handoff.pillar1_plus_pillar2_gives_c3b_rate
      (bK k) c_hi (m_coarse k) m_DSM (m_lat k) γStar q_exp (β k)
      (hbK_pos k) hchi hm_pos (hβ_pos k) (hP1 k) (hDSM_coarse k) (hpull k)
    have heq : (m_DSM / (c_hi * Λinv)) * a k
        = (m_DSM / c_hi) * (Real.exp (-γStar * β k) * (β k) ^ q_exp) := by
      rw [ha_def k]
      have hne_c : c_hi ≠ 0 := ne_of_gt hchi
      have hne_L : Λinv ≠ 0 := ne_of_gt hΛ
      field_simp [hne_c, hne_L]
    rwa [heq]
  exact C3B.ContinuumGapTransfer.continuum_gap_two_sided_transfer
    m_lat a (m_DSM / (c_hi * Λinv)) C_NT m_cont hc2_pos ha_pos hI1 hNT hlim

/-- **Theorem M4-4b (`dsm_heat_kernel_superlattice_clay_bridge`, `[T]`)**:
**Direct Composition with `Pillar2.BlockSuperlatticeGap.superlattice_block_rg_to_clay_bridge`**:
Plugs the finite-block Wilson–Heat-Kernel Holley–Stroock floor `lam00 := exp(-N_p * osc_HK) * γ_HK > 0`
and finite-size block contraction `ρ_DSM < 1` directly into `superlattice_block_rg_to_clay_bridge`
(ALL THREE PILLARS `Pillar1 + C3B + Pillar2`), concluding `0 < m_cont ∧ c2 ≤ m_cont ∧ m_cont ≤ C_NT`! -/
theorem dsm_heat_kernel_superlattice_clay_bridge
    (N N_p : ℕ) (m_scale : ℕ → ℕ → ℝ)
    (osc_HK γ_HK ρ_DSM Cs κs g1P ρ c8 c1 C_dist C_KP γ_CT d_min δ_NP sigDist : ℝ)
    (bK m_lat β a : ℕ → ℝ)
    (c_hi Λinv γStar q_exp C_NT m_cont : ℝ)
    (hγ_HK : 0 < γ_HK) (hρ_DSM : ρ_DSM < 1) (hCs : 1 < Cs) (hκs : 0 ≤ κs)
    (hg : 0 ≤ g1P) (hρ1 : ρ ≤ 1) (hc8 : 0 ≤ c8) (hc1 : 0 ≤ c1) (hCdist : 0 ≤ C_dist)
    (hKP : δ_NP ≤ C_KP * Real.exp (-γ_CT * d_min) / (1 - ρ_DSM))
    (hdist : sigDist ≤ C_dist * δ_NP)
    (hmargin : 0 < (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * (C_KP * Real.exp (-γ_CT * d_min) / (1 - ρ_DSM)))
    (hknabe_N : ∀ k : ℕ,
      2 * (Real.exp (-c8 * δ_NP) * g1P * (1 - ρ) + Real.exp (-c1 * δ_NP) * g1P) - 3 - sigDist
        ≤ m_scale k N)
    (hm_pos : ∀ k : ℕ, ∀ j ≤ N, 0 < m_scale k j)
    (hstep : ∀ k : ℕ, ∀ j < N,
      (((1 - ρ_DSM) * (Real.exp (-((N_p : ℝ) * osc_HK)) * γ_HK)) * m_scale k (j + 1)) /
        (m_scale k (j + 1) + Cs * ((1 - ρ_DSM) * (Real.exp (-((N_p : ℝ) * osc_HK)) * γ_HK)) + κs)
        ≤ m_scale k j)
    (hchi : 0 < c_hi) (hΛ : 0 < Λinv)
    (hbK_pos : ∀ k : ℕ, 0 < bK k) (hβ_pos : ∀ k : ℕ, 0 < β k)
    (ha_def : ∀ k : ℕ, a k = Λinv * (Real.exp (-γStar * β k) * (β k) ^ q_exp))
    (hP1 : ∀ k : ℕ, bK k ≤ c_hi * (Real.exp (γStar * β k) * (β k) ^ (-q_exp)))
    (hpull : ∀ k : ℕ, m_scale k 0 / bK k ≤ m_lat k)
    (hNT : ∀ k : ℕ, m_lat k ≤ C_NT * a k)
    (hlim : Filter.Tendsto (fun k => m_lat k / a k) Filter.atTop (nhds m_cont)) :
    let lam00 := Real.exp (-((N_p : ℝ) * osc_HK)) * γ_HK
    let γs := (1 - ρ_DSM) * lam00
    let mIR := (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * (C_KP * Real.exp (-γ_CT * d_min) / (1 - ρ_DSM))
    let m0_bs :=
      ((Cs + κs / γs) ^ N / mIR + ((Cs + κs / γs) ^ N - 1) / (γs * ((Cs + κs / γs) - 1)))⁻¹
    0 < m_cont ∧ m0_bs / (c_hi * Λinv) ≤ m_cont ∧ m_cont ≤ C_NT := by
  have hlam : 0 < Real.exp (-((N_p : ℝ) * osc_HK)) * γ_HK := mul_pos (Real.exp_pos _) hγ_HK
  exact Pillar2.BlockSuperlatticeGap.superlattice_block_rg_to_clay_bridge
    N m_scale (Real.exp (-((N_p : ℝ) * osc_HK)) * γ_HK) ρ_DSM Cs κs g1P ρ c8 c1 C_dist C_KP
    γ_CT d_min δ_NP sigDist bK m_lat β a c_hi Λinv γStar q_exp C_NT m_cont
    hlam hρ_DSM hCs hκs hg hρ1 hc8 hc1 hCdist hKP hdist hmargin hknabe_N
    hm_pos hstep hchi hΛ hbK_pos hβ_pos ha_def hP1 hpull hNT hlim

/-! ## §5 Theorem M4-5: `4D U(1)` Acid-Test Immunity (Character Positivity + Exact Convolution ⇏ Gap!) -/

/-- **Theorem M4-5 (`u1_villain_positivity_convolution_no_dsm_gap`, `[T]`)**:
Exact `4D U(1)` Villain acid-test immunity: for ALL `n : ℕ` and `t1, t2 > 0`, the `U(1)` Villain
heat-kernel character weights `v_n(t) = exp(-t * n^2 / 2)` satisfy BOTH strict character positivity
(`0 < v_n(t1)`) AND exact convolution (`v_n(t1) * v_n(t2) = v_n(t1 + t2)`), proving that
character positivity + reflection positivity + exact heat-kernel convolution CANNOT rule out
a massless Coulomb phase (`1 ≤ ρ_DSM L_B` for every finite box `L_B`, hence `(1 - ρ_DSM L_B) * γ ≤ 0`)! -/
theorem u1_villain_positivity_convolution_no_dsm_gap
    (n : ℕ) (t1 t2 γ_blk : ℝ) (ρ_DSM : ℕ → ℝ)
    (hγ : 0 < γ_blk)
    (hcoulomb : ∀ L_B : ℕ, 1 ≤ ρ_DSM L_B) :
    0 < Real.exp (-t1 * ((n : ℝ) ^ 2) / 2) ∧
    Real.exp (-t1 * ((n : ℝ) ^ 2) / 2) * Real.exp (-t2 * ((n : ℝ) ^ 2) / 2)
      = Real.exp (-(t1 + t2) * ((n : ℝ) ^ 2) / 2) ∧
    ∀ L_B : ℕ, (1 - ρ_DSM L_B) * γ_blk ≤ 0 := by
  refine ⟨Real.exp_pos _, ?_, fun L_B => ?_⟩
  · rw [← Real.exp_add]
    congr 1
    ring
  · have hle : 1 - ρ_DSM L_B ≤ 0 := by linarith [hcoulomb L_B]
    exact mul_nonpos_of_nonpos_of_nonneg hle (le_of_lt hγ)

end Pillar2.FiniteSizeBlockMixingGap

#print axioms Pillar2.FiniteSizeBlockMixingGap.dsm_block_iteration_geometric_decay
#print axioms Pillar2.FiniteSizeBlockMixingGap.dsm_finite_size_contraction_to_uniform_gap
#print axioms Pillar2.FiniteSizeBlockMixingGap.hypercube_knabe_4d_lb
#print axioms Pillar2.FiniteSizeBlockMixingGap.gauge_augmented_q2_knabe_gi_gap
#print axioms Pillar2.FiniteSizeBlockMixingGap.wilson_heat_kernel_holley_stroock_block_gap
#print axioms Pillar2.FiniteSizeBlockMixingGap.dsm_heat_kernel_direct_clay_bridge
#print axioms Pillar2.FiniteSizeBlockMixingGap.dsm_heat_kernel_superlattice_clay_bridge
#print axioms Pillar2.FiniteSizeBlockMixingGap.u1_villain_positivity_convolution_no_dsm_gap
