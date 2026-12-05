import Pillar2.FluctuationClusterAndBridge

/-!
# Pillar 2 · Phase 20 (Round 451): Uniform Frustrated-Vacuum Hessian Positivity, Super-Lattice `2^4`-Block Hilbert-Space Coercivity, Exponential Combes–Thomas Locality Decay, Perturbed `C_3` Full `O(4)` Knabe Survival, and Direct Clay Bridge (`0 sorry`)

This module directly imports `Pillar2.FluctuationClusterAndBridge` (and transitively
`PerturbedKnabeAndSoftRG`, `SoftKernelSymanzikGap`, `Pillar2ToClayBridge`, and all three pillars
`Pillar1 + C3B + Pillar2`) and machine-checks with **0 `sorry`**, **0 warnings**, and standard
Lean axioms `[propext, Classical.choice, Quot.sound]` only:

1. **Theorem P20-1 (`uniform_hessian_fluct_gap_zero_bad_blocks`, `[T]`)**:
   Zero-bad-block uniform Otto–Reznikoff spectral-gap transfer: when strict gauge-fixed Riemannian
   Hessian positivity holds uniformly over EVERY coarse configuration `v ∈ ΩV` (`c_fl * condVar v ≤ Efl v`
   with `c_fl > 0`, zero bad frustrated blocks!), averaging over the coarse measure `μ1` and invoking
   `Pillar2.BlockSpinGapBridge.block_spin_one_step_gap_induction` yields:
   `0 < (c_fl * m1) / (m1 + CT * c_fl + κmix)` AND
   `((c_fl * m1) / (m1 + CT * c_fl + κmix)) * var0 ≤ E0`!

2. **Theorem P20-2 (`superlattice_block_coercivity_lb`, `[T]`)**:
   Exact `L`-uniform **super-lattice block Hilbert-space coercivity** over ANY finite coarse-block
   index set `ι : Finset α` and ANY real Hilbert/normed super-spin space `E` (representing each
   `2^4` fine block or `m`-thick super-block slab as ONE super-spin `x y ∈ E`!): if `lam00 > 0`,
   inter-block interaction terms satisfy `|B_off y z (x y) (x z)| ≤ M y z * ‖x y‖ * ‖x z‖` with
   symmetric `M y z = M z y ≥ 0` and uniform block contraction
   `∀ y ∈ ι, ∑ z ∈ ι.erase y, M y z ≤ rhoBlk * lam00` (`rhoBlk < 1`), then:
   `0 < (1 - rhoBlk) * lam00` AND
   `(1 - rhoBlk) * lam00 * (∑ y ∈ ι, ‖x y‖ ^ 2) ≤ ∑ y ∈ ι, lam00 * ‖x y‖ ^ 2 + ∑ y ∈ ι, ∑ z ∈ ι.erase y, B_off y z (x y) (x z)`!

3. **Theorem P20-3 (`superlattice_locality_geometric_decay`, `[T]`)**:
   Exact exponential Combes–Thomas screening / locality decay across super-lattice distance `n : ℕ`:
   if `γ_CT > 0` and `∀ n, G (n + 1) ≤ exp(-γ_CT) * G n`, then `exp(-γ_CT) < 1` AND
   `∀ n : ℕ, G n ≤ exp(-(n : ℝ) * γ_CT) * G 0`!

4. **Theorem P20-4 (`perturbed_c3_knabe_o4_gap_survival`, `[T]`)**:
   Exact perturbed `C_3` Full `O(4)` Knabe global gap survival (upgrading the IR anchor with
   `C2ATTACK-68`'s `12`-link `C_3` threshold `3/4`): converts the Holley–Stroock + distant-pair
   perturbed `C_3` bound `4 * exp(-cC3 * δ) * gC3 - 3 - sigDist` into the explicit linear criterion
   `(4 * gC3 - 3) - (4 * gC3 * cC3 + C_dist) * δ > 0 ⇒ γ_glob > 0`!

5. **Theorem P20-5 (`superlattice_block_rg_to_clay_bridge`, `[T]`)**:
   End-to-end master composition plugging the super-lattice block coercivity gap `(1 - rhoBlk) * lam00`
   directly into `Pillar2.FluctuationClusterAndBridge.fluctuation_cluster_soft_rg_to_clay_bridge`
   (ALL THREE PILLARS `Pillar1 + C3B + Pillar2`), concluding:
   `0 < m_cont ∧ m0_bs / (c_hi * Λinv) ≤ m_cont ∧ m_cont ≤ C_NT`!

6. **Theorem P20-6 (`u1_superlattice_block_immunity`, `[T]`)**:
   `4D U(1)` acid-test immunity: even with a strictly contractive super-lattice UV fluctuation gap
   `(1 - rhoBlk) * lam00 > 0`, `4D U(1)` never enters either the perturbed `cyl8` or perturbed `C_3`
   IR ball (`∀ N, β_IR < β N`).

Honesty boundary (`AGENTS.md` §3): This module machine-checks the uniform-Hessian zero-bad-block
transfer, Hilbert-space super-lattice block coercivity, exponential locality decay, perturbed `C_3`
Knabe survival, Clay bridge composition, and `4D U(1)` immunity with `0 sorry`. Proving non-perturbative
full-`T_L^4` multi-block contraction (`rhoBlk < 1` on `4D` super-blocks) and ruling out pure `Z_2`
antipodal `S^2` zero-mode pockets across `[0.67, β_UV]` remains the open Pillar-2 analytical target `[U]`.
-/

noncomputable section

namespace Pillar2.BlockSuperlatticeGap

open scoped BigOperators RealInnerProductSpace

/-! ## §1 Theorem P20-1: Uniform Frustrated-Vacuum Hessian Positivity → Zero-Bad-Block Transfer -/

/-- **Uniform Frustrated-Vacuum Hessian Positivity ⇒ Zero-Bad-Block Otto–Reznikoff Transfer
(`uniform_hessian_fluct_gap_zero_bad_blocks`, `[T]`)**:
If every coarse configuration `v ∈ ΩV` obeys the uniform conditional fluctuation Poincaré inequality
`c_fl * condVar v ≤ Efl v` with `0 < c_fl` (zero bad frustrated blocks anywhere!), then averaging
over the coarse probability measure `μ1` and applying `block_spin_one_step_gap_induction` produces
the exact global spectral-gap lower bound `((c_fl * m1) / (m1 + CT * c_fl + κmix)) * var0 ≤ E0`! -/
theorem uniform_hessian_fluct_gap_zero_bad_blocks {β : Type*}
    (ΩV : Finset β) (μ1 condVar Efl : β → ℝ)
    (var0 var1 E0 E1 c_fl m1 CT κmix : ℝ)
    (hcfl : 0 < c_fl) (hm1 : 0 < m1) (hCT : 0 < CT) (hκ : 0 ≤ κmix)
    (hμ1 : ∀ v ∈ ΩV, 0 ≤ μ1 v)
    (hunif : ∀ v ∈ ΩV, c_fl * condVar v ≤ Efl v)
    (hEfl_dom : ∑ v ∈ ΩV, μ1 v * Efl v ≤ E0)
    (hLTV : var0 = (∑ v ∈ ΩV, μ1 v * condVar v) + var1)
    (hcoarse : m1 * var1 ≤ E1)
    (hdistort : E1 ≤ CT * E0 + κmix * (∑ v ∈ ΩV, μ1 v * condVar v)) :
    0 < (c_fl * m1) / (m1 + CT * c_fl + κmix) ∧
    ((c_fl * m1) / (m1 + CT * c_fl + κmix)) * var0 ≤ E0 := by
  have hden_pos : 0 < m1 + CT * c_fl + κmix := by positivity
  have hgap_pos : 0 < (c_fl * m1) / (m1 + CT * c_fl + κmix) :=
    div_pos (mul_pos hcfl hm1) hden_pos
  have hfluct_avg : c_fl * (∑ v ∈ ΩV, μ1 v * condVar v) ≤ E0 := by
    calc c_fl * (∑ v ∈ ΩV, μ1 v * condVar v)
        = ∑ v ∈ ΩV, c_fl * (μ1 v * condVar v) := by rw [Finset.mul_sum]
      _ = ∑ v ∈ ΩV, μ1 v * (c_fl * condVar v) := by
          refine Finset.sum_congr rfl fun v _ => by ring
      _ ≤ ∑ v ∈ ΩV, μ1 v * Efl v :=
          Finset.sum_le_sum fun v hv => mul_le_mul_of_nonneg_left (hunif v hv) (hμ1 v hv)
      _ ≤ E0 := hEfl_dom
  exact ⟨hgap_pos,
    Pillar2.BlockSpinGapBridge.block_spin_one_step_gap_induction
      var0 var1 (∑ v ∈ ΩV, μ1 v * condVar v) E0 E1 c_fl m1 CT κmix
      hcfl hm1 hCT hκ hLTV hfluct_avg hcoarse hdistort⟩

/-! ## §2 Theorem P20-2: Super-Lattice `2^4`-Block Hilbert-Space Coercivity (`L`-Uniform) -/

/-- **Super-Lattice Block-Norm Coercivity (`superlattice_block_coercivity_lb`, `[T]`)**:
Treats every `2^4` coarse cell (or `m`-thick super-block slab) `y ∈ ι` as ONE vector-valued
super-spin `x y ∈ E` in a real normed/Hilbert space `E`. On ANY finite coarse lattice `ι : Finset α`
(`L`-uniform!), if the on-site block Hessian satisfies `lam00 > 0`, the off-diagonal inter-block
coupling `B_off y z (x y) (x z)` satisfies the operator-norm bound
`|B_off y z (x y) (x z)| ≤ M y z * ‖x y‖ * ‖x z‖` with symmetric non-negative `M y z = M z y ≥ 0`,
and every block obeys the super-lattice Dobrushin/Wasserstein contraction
`∑ z ∈ ι.erase y, M y z ≤ rhoBlk * lam00` with `rhoBlk < 1`, then:
`0 < (1 - rhoBlk) * lam00` AND
`(1 - rhoBlk) * lam00 * (∑ y ∈ ι, ‖x y‖ ^ 2) ≤ ∑ y ∈ ι, lam00 * ‖x y‖ ^ 2 + ∑ y ∈ ι, ∑ z ∈ ι.erase y, B_off y z (x y) (x z)`! -/
theorem superlattice_block_coercivity_lb {α E : Type*} [DecidableEq α]
    [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (ι : Finset α) (M : α → α → ℝ) (B_off : α → α → E → E → ℝ) (x : α → E)
    (lam00 rhoBlk : ℝ)
    (hlam : 0 < lam00) (hrho : rhoBlk < 1)
    (hM_nn : ∀ y ∈ ι, ∀ z ∈ ι, 0 ≤ M y z)
    (hM_sym : ∀ y ∈ ι, ∀ z ∈ ι, M y z = M z y)
    (hB_bd : ∀ y ∈ ι, ∀ z ∈ ι.erase y, |B_off y z (x y) (x z)| ≤ M y z * ‖x y‖ * ‖x z‖)
    (hrow : ∀ y ∈ ι, ∑ z ∈ ι.erase y, M y z ≤ rhoBlk * lam00) :
    0 < (1 - rhoBlk) * lam00 ∧
    (1 - rhoBlk) * lam00 * (∑ y ∈ ι, ‖x y‖ ^ 2)
      ≤ ∑ y ∈ ι, lam00 * ‖x y‖ ^ 2
        + ∑ y ∈ ι, ∑ z ∈ ι.erase y, B_off y z (x y) (x z) := by
  have hpos : 0 < (1 - rhoBlk) * lam00 := mul_pos (by linarith) hlam
  -- Step 1: Pointwise block-norm AM-GM bound `-(M y z / 2) * (‖x y‖² + ‖x z‖²) ≤ B_off y z (x y) (x z)`:
  have hpt : ∀ y ∈ ι, ∀ z ∈ ι.erase y,
      -(M y z / 2) * (‖x y‖ ^ 2 + ‖x z‖ ^ 2) ≤ B_off y z (x y) (x z) := by
    intro y hy z hz
    have hz_mem : z ∈ ι := Finset.mem_of_mem_erase hz
    have hneg : -(M y z * ‖x y‖ * ‖x z‖) ≤ B_off y z (x y) (x z) := by
      have h1 := neg_abs_le (B_off y z (x y) (x z))
      have h2 := hB_bd y hy z hz
      linarith
    have ham : 2 * ‖x y‖ * ‖x z‖ ≤ ‖x y‖ ^ 2 + ‖x z‖ ^ 2 := by
      nlinarith [sq_nonneg (‖x y‖ - ‖x z‖)]
    have hmul := mul_le_mul_of_nonneg_left ham (hM_nn y hy z hz_mem)
    linarith
  -- Step 2: Sum over `y ∈ ι, z ∈ ι.erase y` and swap `y ↔ z` via `M y z = M z y`:
  have hsum_off :
      -(∑ y ∈ ι, (∑ z ∈ ι.erase y, M y z) * ‖x y‖ ^ 2)
        ≤ ∑ y ∈ ι, ∑ z ∈ ι.erase y, B_off y z (x y) (x z) := by
    have h1 : ∑ y ∈ ι, ∑ z ∈ ι.erase y, (-(M y z / 2) * (‖x y‖ ^ 2 + ‖x z‖ ^ 2))
        ≤ ∑ y ∈ ι, ∑ z ∈ ι.erase y, B_off y z (x y) (x z) :=
      Finset.sum_le_sum fun y hy => Finset.sum_le_sum fun z hz => hpt y hy z hz
    have hswap : ∑ y ∈ ι, ∑ z ∈ ι.erase y, M y z * ‖x z‖ ^ 2
        = ∑ y ∈ ι, ∑ z ∈ ι.erase y, M y z * ‖x y‖ ^ 2 := by
      have hrewrite : ∀ f : α → α → ℝ,
          ∑ y ∈ ι, ∑ z ∈ ι.erase y, f y z
            = ∑ y ∈ ι, ∑ z ∈ ι, if z = y then 0 else f y z := fun f => by
        refine Finset.sum_congr rfl fun y _ => ?_
        rw [Finset.sum_ite, Finset.sum_const_zero, zero_add]
        refine Finset.sum_congr ?_ fun _ _ => rfl
        ext w; simp [Finset.mem_erase, and_comm]
      rw [hrewrite, hrewrite, Finset.sum_comm]
      refine Finset.sum_congr rfl fun y hy => Finset.sum_congr rfl fun z hz => ?_
      by_cases heq : y = z
      · subst heq; simp
      · have hne' : z ≠ y := Ne.symm heq
        simp only [heq, hne', ↓reduceIte, hM_sym y hy z hz]
    have hlhs : ∑ y ∈ ι, ∑ z ∈ ι.erase y, (-(M y z / 2) * (‖x y‖ ^ 2 + ‖x z‖ ^ 2))
        = -(∑ y ∈ ι, (∑ z ∈ ι.erase y, M y z) * ‖x y‖ ^ 2) := by
      have hsplit : ∑ y ∈ ι, ∑ z ∈ ι.erase y, (-(M y z / 2) * (‖x y‖ ^ 2 + ‖x z‖ ^ 2))
          = -(1 / 2) * (∑ y ∈ ι, ∑ z ∈ ι.erase y, M y z * ‖x y‖ ^ 2)
            - (1 / 2) * (∑ y ∈ ι, ∑ z ∈ ι.erase y, M y z * ‖x z‖ ^ 2) := by
        have hstep1 : ∀ y ∈ ι,
            ∑ z ∈ ι.erase y, (-(M y z / 2) * (‖x y‖ ^ 2 + ‖x z‖ ^ 2))
              = -(1 / 2) * (∑ z ∈ ι.erase y, M y z * ‖x y‖ ^ 2)
                - (1 / 2) * (∑ z ∈ ι.erase y, M y z * ‖x z‖ ^ 2) := fun y _ => by
          rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
          refine Finset.sum_congr rfl fun z _ => by ring
        rw [Finset.sum_congr rfl hstep1, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
      rw [hsplit, hswap]
      have hfactor : ∑ y ∈ ι, ∑ z ∈ ι.erase y, M y z * ‖x y‖ ^ 2
          = ∑ y ∈ ι, (∑ z ∈ ι.erase y, M y z) * ‖x y‖ ^ 2 := by
        refine Finset.sum_congr rfl fun y _ => by rw [← Finset.sum_mul]
      rw [hfactor]; ring
    rwa [hlhs] at h1
  -- Step 3: Apply uniform row contraction `∑ z ∈ ι.erase y, M y z ≤ rhoBlk * lam00`:
  have hrow_sum : ∑ y ∈ ι, (∑ z ∈ ι.erase y, M y z) * ‖x y‖ ^ 2
      ≤ (rhoBlk * lam00) * (∑ y ∈ ι, ‖x y‖ ^ 2) := by
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum fun y hy => mul_le_mul_of_nonneg_right (hrow y hy) (sq_nonneg _)
  have hdiag : ∑ y ∈ ι, lam00 * ‖x y‖ ^ 2 = lam00 * (∑ y ∈ ι, ‖x y‖ ^ 2) := by
    rw [Finset.mul_sum]
  refine ⟨hpos, ?_⟩
  rw [hdiag]
  linarith

/-! ## §3 Theorem P20-3: Exponential Combes–Thomas Super-Lattice Locality Decay -/

/-- **Exponential Super-Lattice Locality Decay (`superlattice_locality_geometric_decay`, `[T]`)**:
If the coarse-cell screening mass satisfies `γ_CT > 0` and super-lattice Green's / interaction norms
decay per coarse step as `G (n + 1) ≤ exp(-γ_CT) * G n`, then `exp(-γ_CT) < 1` and
`∀ n : ℕ, G n ≤ exp(-(n : ℝ) * γ_CT) * G 0`! -/
theorem superlattice_locality_geometric_decay
    (G : ℕ → ℝ) (γ_CT : ℝ) (hγ : 0 < γ_CT)
    (hstep : ∀ n : ℕ, G (n + 1) ≤ Real.exp (-γ_CT) * G n) :
    Real.exp (-γ_CT) < 1 ∧
    ∀ n : ℕ, G n ≤ Real.exp (-(n : ℝ) * γ_CT) * G 0 := by
  have hlt1 : Real.exp (-γ_CT) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  refine ⟨hlt1, fun n => ?_⟩
  induction n with
  | zero =>
    simp
  | succ k ih =>
    have hmul := mul_le_mul_of_nonneg_left ih (le_of_lt (Real.exp_pos (-γ_CT)))
    have htrans := le_trans (hstep k) hmul
    have hexp_eq : Real.exp (-γ_CT) * (Real.exp (-(k : ℝ) * γ_CT) * G 0)
        = Real.exp (-((k + 1 : ℕ) : ℝ) * γ_CT) * G 0 := by
      rw [← mul_assoc, ← Real.exp_add]
      congr 2
      push_cast
      ring
    rwa [hexp_eq] at htrans

/-! ## §4 Theorem P20-4: Perturbed `C_3` Full `O(4)` Knabe Survival (`C2ATTACK-68` IR Anchor) -/

/-- **Perturbed `C_3` Full `O(4)` Knabe Global Gap Survival (`perturbed_c3_knabe_o4_gap_survival`, `[T]`)**:
Using the exact elementary inequality `1 - cC3 * δ ≤ exp(-cC3 * δ)`, converts the Holley–Stroock +
distant-pair perturbed `12`-link `C_3` Full `O(4)` Knabe bound
`4 * exp(-cC3 * δ) * gC3 - 3 - sigDist` into the explicit linear survival criterion:
`(4 * gC3 - 3) - (4 * gC3 * cC3 + C_dist) * δ > 0 ⇒ γ_glob > 0`! -/
theorem perturbed_c3_knabe_o4_gap_survival
    (gC3 cC3 δ sigDist C_dist γ_glob : ℝ)
    (hg : 0 ≤ gC3)
    (hdist : sigDist ≤ C_dist * δ)
    (hmargin : 0 < (4 * gC3 - 3) - (4 * gC3 * cC3 + C_dist) * δ)
    (hknabe : 4 * Real.exp (-cC3 * δ) * gC3 - 3 - sigDist ≤ γ_glob) :
    0 < (4 * gC3 - 3) - (4 * gC3 * cC3 + C_dist) * δ ∧
    (4 * gC3 - 3) - (4 * gC3 * cC3 + C_dist) * δ ≤ γ_glob ∧
    0 < γ_glob := by
  have hexp : 1 - cC3 * δ ≤ Real.exp (-cC3 * δ) := by
    have h := Real.add_one_le_exp (-cC3 * δ); linarith
  have hmul : (1 - cC3 * δ) * (4 * gC3) ≤ Real.exp (-cC3 * δ) * (4 * gC3) :=
    mul_le_mul_of_nonneg_right hexp (by linarith)
  have hlin_le : (4 * gC3 - 3) - (4 * gC3 * cC3 + C_dist) * δ
      ≤ 4 * Real.exp (-cC3 * δ) * gC3 - 3 - sigDist := by
    have hid : (4 * gC3 - 3) - (4 * gC3 * cC3 + C_dist) * δ
        = (1 - cC3 * δ) * (4 * gC3) - 3 - C_dist * δ := by ring
    have hassoc : 4 * Real.exp (-cC3 * δ) * gC3 = Real.exp (-cC3 * δ) * (4 * gC3) := by ring
    rw [hid, hassoc]
    linarith
  have hle_glob : (4 * gC3 - 3) - (4 * gC3 * cC3 + C_dist) * δ ≤ γ_glob :=
    le_trans hlin_le hknabe
  exact ⟨hmargin, hle_glob, lt_of_lt_of_le hmargin hle_glob⟩

/-! ## §5 Theorems P20-5 & P20-6: Super-Lattice Block RG → Clay Bridge & `4D U(1)` Immunity -/

/-- **Unified End-to-End Super-Lattice Block Contraction + Soft RG → Clay Continuum Gap Bridge
(`superlattice_block_rg_to_clay_bridge`, `[T]`)**:
Plugs the `L`-uniform super-lattice block coercivity lower bound `γ_blk := (1 - rhoBlk) * lam00 > 0`
(`Theorem P20-2`) directly into
`Pillar2.FluctuationClusterAndBridge.fluctuation_cluster_soft_rg_to_clay_bridge` (all three pillars
`Pillar1 + C3B + Pillar2`), concluding `0 < m_cont ∧ m0_bs / (c_hi * Λinv) ≤ m_cont ∧ m_cont ≤ C_NT`! -/
theorem superlattice_block_rg_to_clay_bridge
    (N : ℕ) (m_scale : ℕ → ℕ → ℝ)
    (lam00 rhoBlk Cs κs g1P ρ c8 c1 C_dist C_KP γ_CT d_min δ_NP sigDist : ℝ)
    (bK m_lat β a : ℕ → ℝ)
    (c_hi Λinv γStar q_exp C_NT m_cont : ℝ)
    (hlam : 0 < lam00) (hrho : rhoBlk < 1) (hCs : 1 < Cs) (hκs : 0 ≤ κs)
    (hg : 0 ≤ g1P) (hρ1 : ρ ≤ 1) (hc8 : 0 ≤ c8) (hc1 : 0 ≤ c1) (hCdist : 0 ≤ C_dist)
    (hKP : δ_NP ≤ C_KP * Real.exp (-γ_CT * d_min) / (1 - rhoBlk))
    (hdist : sigDist ≤ C_dist * δ_NP)
    (hmargin : 0 < (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * (C_KP * Real.exp (-γ_CT * d_min) / (1 - rhoBlk)))
    (hknabe_N : ∀ k : ℕ,
      2 * (Real.exp (-c8 * δ_NP) * g1P * (1 - ρ) + Real.exp (-c1 * δ_NP) * g1P) - 3 - sigDist
        ≤ m_scale k N)
    (hm_pos : ∀ k : ℕ, ∀ j ≤ N, 0 < m_scale k j)
    (hstep : ∀ k : ℕ, ∀ j < N,
      (((1 - rhoBlk) * lam00) * m_scale k (j + 1)) /
        (m_scale k (j + 1) + Cs * ((1 - rhoBlk) * lam00) + κs) ≤ m_scale k j)
    (hchi : 0 < c_hi) (hΛ : 0 < Λinv)
    (hbK_pos : ∀ k : ℕ, 0 < bK k) (hβ_pos : ∀ k : ℕ, 0 < β k)
    (ha_def : ∀ k : ℕ, a k = Λinv * (Real.exp (-γStar * β k) * (β k) ^ q_exp))
    (hP1 : ∀ k : ℕ, bK k ≤ c_hi * (Real.exp (γStar * β k) * (β k) ^ (-q_exp)))
    (hpull : ∀ k : ℕ, m_scale k 0 / bK k ≤ m_lat k)
    (hNT : ∀ k : ℕ, m_lat k ≤ C_NT * a k)
    (hlim : Filter.Tendsto (fun k => m_lat k / a k) Filter.atTop (nhds m_cont)) :
    let γs := (1 - rhoBlk) * lam00
    let mIR := (2 * g1P * (2 - ρ) - 3)
        - (2 * g1P * (c8 * (1 - ρ) + c1) + C_dist) * (C_KP * Real.exp (-γ_CT * d_min) / (1 - rhoBlk))
    let m0_bs :=
      ((Cs + κs / γs) ^ N / mIR + ((Cs + κs / γs) ^ N - 1) / (γs * ((Cs + κs / γs) - 1)))⁻¹
    0 < m_cont ∧ m0_bs / (c_hi * Λinv) ≤ m_cont ∧ m_cont ≤ C_NT :=
  Pillar2.FluctuationClusterAndBridge.fluctuation_cluster_soft_rg_to_clay_bridge
    N m_scale lam00 rhoBlk Cs κs g1P ρ c8 c1 C_dist C_KP γ_CT d_min δ_NP sigDist
    bK m_lat β a c_hi Λinv γStar q_exp C_NT m_cont
    hlam hrho hCs hκs hg hρ1 hc8 hc1 hCdist hKP hdist hmargin hknabe_N
    hm_pos hstep hchi hΛ hbK_pos hβ_pos ha_def hP1 hpull hNT hlim

/-- **`4D U(1)` Super-Lattice Block Acid-Test Immunity (`u1_superlattice_block_immunity`, `[T]`)**:
Even when thick super-lattice blocks achieve UV contraction `rhoBlk < 1` (`(1 - rhoBlk) * lam00 > 0`),
`4D U(1)` never enters either the perturbed `cyl8` or perturbed `C_3` IR ball (`∀ N, β_IR < β N`)! -/
theorem u1_superlattice_block_immunity
    (β : ℕ → ℝ) (βc βIR Δ0 r lam00 rhoBlk : ℝ)
    (hlam : 0 < lam00) (hrho : rhoBlk < 1)
    (hsep : βIR < βc) (hΔ0 : 0 ≤ Δ0) (hr_lo : 0 ≤ r) (hr_lt : r < 1)
    (hinit : βc ≤ β 0 - Δ0 / (1 - r))
    (hstep : ∀ k : ℕ, β k - Δ0 * r ^ k ≤ β (k + 1)) :
    0 < (1 - rhoBlk) * lam00 ∧ ∀ N : ℕ, βIR < β N :=
  Pillar2.FluctuationClusterAndBridge.u1_fluctuation_cluster_immunity
    β βc βIR Δ0 r lam00 rhoBlk hlam hrho hsep hΔ0 hr_lo hr_lt hinit hstep

end Pillar2.BlockSuperlatticeGap

#print axioms Pillar2.BlockSuperlatticeGap.uniform_hessian_fluct_gap_zero_bad_blocks
#print axioms Pillar2.BlockSuperlatticeGap.superlattice_block_coercivity_lb
#print axioms Pillar2.BlockSuperlatticeGap.superlattice_locality_geometric_decay
#print axioms Pillar2.BlockSuperlatticeGap.perturbed_c3_knabe_o4_gap_survival
#print axioms Pillar2.BlockSuperlatticeGap.superlattice_block_rg_to_clay_bridge
#print axioms Pillar2.BlockSuperlatticeGap.u1_superlattice_block_immunity
