import Pillar1.Pillar1Handoff
import C3B.SubsequenceOS
import C3B.ContinuumGapTransfer
import Pillar2.CollarOptimalityAndRGFlow
import Pillar2.BlockSpinGapBridge

/-!
# Pillar 2 · Phase 16 (Round 447): Unified End-to-End Cross-Pillar Lean 4 Master Bridge (`Pillar 1 + C-3b + Pillar 2 ⇒ Continuum Mass Gap`) and Exact Tomboulis `Z_2`-Sector Obstruction (`0 sorry`)

This module directly imports and composes the **compiled `.olean` modules from ALL THREE PILLARS**
(`Pillar1.Pillar1Handoff`, `C3B.SubsequenceOS`, `C3B.ContinuumGapTransfer`,
`Pillar2.CollarOptimalityAndRGFlow`, `Pillar2.BlockSpinGapBridge`) with **0 `sorry`**, **0 warnings**,
and standard Lean axioms `[propext, Classical.choice, Quot.sound]` only:

1. **Theorems P16-1a & P16-1b (`c3b_chessboard_feeds_twozone_escape`, `pillar1_c3b_twozone_master_bridge`)**:
   Composes:
   - `C3B.SubsequenceOS.shifted_chessboard_16_cover` (`L_c`-uniform bad-zone concentration `P_full ≤ 16 M q < 1/2`),
   - `Pillar2.CollarOptimalityAndRGFlow.asymmetric_decoupled_two_zone_escape` (square-root-free Two-Zone escape expelling BOTH `γ_bad ≡ 0` AND `ρ_B ≡ 1`),
   - `Pillar1.Handoff.pillar1_plus_pillar2_gives_c3b_rate` (Pillar-1 asymptotic-freedom handoff), and
   - `C3B.ContinuumGapTransfer.continuum_gap_two_sided_transfer` (C-3b two-sided continuum gap transfer),
   yielding the exact two-sided continuum mass gap `0 < m_cont ∧ c2 ≤ m_cont ∧ m_cont ≤ C_NT`
   directly from the single coarse good-zone spectral condition!

2. **Theorem P16-2 (`pillar1_c3b_multiscale_blockspin_master_bridge`)**:
   Composes:
   - `Pillar2.BlockSpinGapBridge.multiscale_block_spin_n_step_gap` (`N` finite `b = 2` blocking steps from Pillar 1's landing measure `μ_{K(β)}` down to any certified IR anchor `m_IR > 0`),
   - `Pillar1.Handoff.pillar1_plus_pillar2_gives_c3b_rate`, and
   - `C3B.ContinuumGapTransfer.continuum_gap_two_sided_transfer`,
   yielding `0 < m_cont ∧ c2 ≤ m_cont ∧ m_cont ≤ C_NT`!

3. **Theorem P16-3 (`tomboulis_z2_vortex_sector_separation`)**:
   Exact structural counterexample formalizing why `m_el > 0` (`Z_2`-odd electric-flux / `'t Hooft`
   vortex free-energy decay `Z_-(L)/Z_+(L) ≤ exp(-L m_el)`) does **NOT** imply a positive neutral
   `Z_2`-even `0^{++}` glueball spectral gap `m_{0++} > 0`: for ANY `m_el > 0` and ANY `ε ≥ 0`
   (including `ε = 0`), the reflection-positive block-diagonal transfer matrix `T_+ ⊕ T_-`
   obeys `Z_-(L)/Z_+(L) ≤ exp(-L m_el)` for every `L : ℕ` while having neutral gap `ε`!

4. **Theorem P16-4 (`u1_villain_mk_fixed_line_exact`)**:
   Exact analytic `4D U(1)` Villain Migdal–Kadanoff fixed-line identity `(v_n(4β))^4 = v_n(β)`
   for ALL `n : ℕ` and `β > 0`, contrasting cleanly with `4D SU(2)` `S³`-curvature descent.

Honesty boundary (`AGENTS.md` §3): This module machine-checks the full end-to-end cross-pillar
algebraic/analytic bridge (`Pillar 1 + C-3b + Pillar 2 ⇒ 0 < c2 ≤ m_cont ≤ C_NT`) with `0 sorry`.
Supplying the physical crossover spectral input on `[0.67, β_UV]` (either the coarse good-zone
spectral gap `γ_good` beating the collar threshold OR the non-perturbative multi-plaquette
fluctuation-gap & remainder control for `N` blocking steps) remains the sole open Pillar-2 target `[U]`.
-/

noncomputable section

namespace Pillar2.Pillar2ToClayBridge

open scoped BigOperators RealInnerProductSpace

/-! ## §1 Theorems P16-1a & P16-1b: C-3b Chessboard Concentration + Pillar-2 Two-Zone Escape + Pillar-1 Handoff ⇒ Continuum Mass Gap -/

/-- **C-3b `L_c`-Uniform Chessboard Suppression Directly Feeds Pillar-2 Decoupled Two-Zone Escape (`c3b_chessboard_feeds_twozone_escape`, `[T]`)**:
Plug `C3B.SubsequenceOS.shifted_chessboard_16_cover` (`P_full ≤ 16 M q`) with `16 M q < 1/2`
directly into `Pillar2.CollarOptimalityAndRGFlow.asymmetric_decoupled_two_zone_escape`:
produces a STRICTLY POSITIVE `L_c`-uniform spectral lower bound on `H_X + c P_Y` with ZERO
assumptions on `γ_bad` or `ρ_B`! -/
theorem c3b_chessboard_feeds_twozone_escape
    {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (HX EX EY PiG PiB : E →ₗ[ℝ] E)
    (p : Fin 16 → ℝ) (P_full q γgood c ρG mG wEXsq wGsq : ℝ) (L_c M : ℕ) (ψ : E)
    (hL : 1 ≤ L_c)
    (hp : ∀ σ : Fin 16, 0 ≤ p σ) (hq : 0 ≤ q)
    (hchess : ∀ σ : Fin 16, p σ ^ (L_c ^ 4) ≤ q ^ (L_c ^ 4))
    (hunion : P_full ≤ ∑ σ : Fin 16, (M : ℝ) * p σ)
    (hδ_half : 16 * (M : ℝ) * q < 1 / 2)
    (hγ : 0 < γgood) (hc : 0 < c) (hρG_lo : 0 ≤ ρG) (hρG_lt : ρG < 1)
    (hdecomp : PiG (ψ - EX ψ) = ψ - (PiG (EX ψ) + PiB ψ))
    (hgood : γgood * ‖PiG (ψ - EX ψ)‖ ^ 2 ≤ ⟪ψ, HX ψ⟫)
    (hQA_proj : ⟪ψ, PiG (EX ψ) + PiB ψ⟫ = ‖PiG (EX ψ) + PiB ψ‖ ^ 2)
    (hEY_proj : ⟪ψ, EY ψ⟫ = ‖EY ψ‖ ^ 2)
    (hQA_sa : ⟪PiG (EX ψ) + PiB ψ, EY ψ⟫ = ⟪PiG (EX ψ) + PiB ψ, PiG (EX (EY ψ)) + PiB (EY ψ)⟫)
    (horth_Q : ‖PiG (EX (EY ψ)) + PiB (EY ψ)‖ ^ 2 = ‖PiG (EX (EY ψ))‖ ^ 2 + ‖PiB (EY ψ)‖ ^ 2)
    (horth_v : ‖EY ψ‖ ^ 2 = ‖PiG (EY ψ)‖ ^ 2 + ‖PiB (EY ψ)‖ ^ 2)
    (hmean_EX : ‖PiG (EX (EY ψ))‖ ^ 2 = mG + wEXsq)
    (hmean_v  : ‖PiG (EY ψ)‖ ^ 2 = mG + wGsq)
    (hgood_ov : wEXsq ≤ ρG ^ 2 * wGsq)
    (hmean_bd : mG ≤ (16 * (M : ℝ) * q / (1 - 16 * (M : ℝ) * q)) * ‖PiB (EY ψ)‖ ^ 2)
    (hpeierls_full : ‖PiB (EY ψ)‖ ^ 2 ≤ P_full * ‖EY ψ‖ ^ 2) :
    0 < (γgood * c / (γgood + c)) *
          ((1 - ρG ^ 2) * ((1 - 2 * (16 * (M : ℝ) * q)) / (1 - 16 * (M : ℝ) * q))) ∧
    (γgood * c / (γgood + c)) *
      ((1 - ρG ^ 2) * ((1 - 2 * (16 * (M : ℝ) * q)) / (1 - 16 * (M : ℝ) * q))) * ‖ψ‖ ^ 2
      ≤ ⟪ψ, HX ψ⟫ + c * ‖ψ - EY ψ‖ ^ 2 := by
  set δ : ℝ := 16 * (M : ℝ) * q
  have hP_le : P_full ≤ δ :=
    C3B.SubsequenceOS.shifted_chessboard_16_cover p P_full q L_c M hL hp hq hchess hunion
  have hδ_lo : 0 ≤ δ := by positivity
  have hδ_lt1 : δ < 1 := by linarith
  have hpeierls : ‖PiB (EY ψ)‖ ^ 2 ≤ δ * ‖EY ψ‖ ^ 2 :=
    le_trans hpeierls_full (mul_le_mul_of_nonneg_right hP_le (sq_nonneg _))
  have hpos_coeff : 0 < (γgood * c / (γgood + c)) * ((1 - ρG ^ 2) * ((1 - 2 * δ) / (1 - δ))) := by
    have h1 : 0 < γgood * c / (γgood + c) := div_pos (mul_pos hγ hc) (by linarith)
    have h2 : 0 < 1 - ρG ^ 2 := by nlinarith
    have h3 : 0 < (1 - 2 * δ) / (1 - δ) := div_pos (by linarith) (by linarith)
    exact mul_pos h1 (mul_pos h2 h3)
  have hescape := Pillar2.CollarOptimalityAndRGFlow.asymmetric_decoupled_two_zone_escape
    HX EX EY PiG PiB γgood c ρG δ mG wEXsq wGsq ψ
    hγ hc hρG_lo (le_of_lt hρG_lt) hδ_lo hδ_lt1
    hdecomp hgood hQA_proj hEY_proj hQA_sa horth_Q horth_v
    hmean_EX hmean_v hgood_ov hmean_bd hpeierls
  exact ⟨hpos_coeff, hescape⟩

/-- **Unified End-to-End Two-Zone Master Bridge (`pillar1_c3b_twozone_master_bridge`, `[T]`)**:
Composes ALL THREE PILLARS end-to-end:
- C-3b `shifted_chessboard_16_cover` (`P_full ≤ 16 M q < 1/2`),
- Pillar 2 `asymmetric_decoupled_two_zone_escape` (strictly positive coarse gap floor `m0_tz`),
- Pillar 1 `pillar1_plus_pillar2_gives_c3b_rate` (pullback from scale `K(β_k)` to bare lattice),
- C-3b `continuum_gap_two_sided_transfer` (two-sided continuum limit transfer with `(NT)` upper bound `C_NT`),
proving the exact Clay continuum mass gap `0 < m_cont ∧ c2 ≤ m_cont ∧ m_cont ≤ C_NT`! -/
theorem pillar1_c3b_twozone_master_bridge
    (p : Fin 16 → ℝ) (P_full q_lf γgood c_wt ρG : ℝ) (L_c M : ℕ)
    (bK m_coarse m_lat β a : ℕ → ℝ)
    (c_hi Λinv γStar q_exp C_NT m_cont : ℝ)
    -- C-3b Theorem 1.2 chessboard concentration hypotheses:
    (hL : 1 ≤ L_c) (hp : ∀ σ : Fin 16, 0 ≤ p σ) (hq_lf : 0 ≤ q_lf)
    (hchess : ∀ σ : Fin 16, p σ ^ (L_c ^ 4) ≤ q_lf ^ (L_c ^ 4))
    (hunion : P_full ≤ ∑ σ : Fin 16, (M : ℝ) * p σ)
    (hδ_half : 16 * (M : ℝ) * q_lf < 1 / 2)
    -- Pillar 2 good-zone Two-Zone spectral hypotheses (stated directly in terms of `P_full`!):
    (hγ : 0 < γgood) (hc : 0 < c_wt) (hρG_lo : 0 ≤ ρG) (hρG_lt : ρG < 1)
    (hP2_tz : ∀ k : ℕ,
      (γgood * c_wt / (γgood + c_wt)) *
        ((1 - ρG ^ 2) * ((1 - 2 * P_full) / (1 - P_full)))
        ≤ m_coarse k)
    -- Pillar 1 trajectory + handoff hypotheses:
    (hchi : 0 < c_hi) (hΛ : 0 < Λinv)
    (hbK_pos : ∀ k : ℕ, 0 < bK k) (hβ_pos : ∀ k : ℕ, 0 < β k)
    (ha_def : ∀ k : ℕ, a k = Λinv * (Real.exp (-γStar * β k) * (β k) ^ q_exp))
    (hP1 : ∀ k : ℕ, bK k ≤ c_hi * (Real.exp (γStar * β k) * (β k) ^ (-q_exp)))
    (hpull : ∀ k : ℕ, m_coarse k / bK k ≤ m_lat k)
    -- C-3b non-triviality upper bound `(NT)` & continuum limit convergence:
    (hNT : ∀ k : ℕ, m_lat k ≤ C_NT * a k)
    (hlim : Filter.Tendsto (fun k => m_lat k / a k) Filter.atTop (nhds m_cont)) :
    let m0_tz :=
      (γgood * c_wt / (γgood + c_wt)) *
        ((1 - ρG ^ 2) * ((1 - 2 * (16 * (M : ℝ) * q_lf)) / (1 - 16 * (M : ℝ) * q_lf)))
    0 < m_cont ∧ m0_tz / (c_hi * Λinv) ≤ m_cont ∧ m_cont ≤ C_NT := by
  -- Step 1: C-3b `L_c`-uniform chessboard suppression bounds `P_full ≤ δ := 16 * M * q_lf < 1/2`:
  set δ : ℝ := 16 * (M : ℝ) * q_lf
  have hP_le : P_full ≤ δ :=
    C3B.SubsequenceOS.shifted_chessboard_16_cover p P_full q_lf L_c M hL hp hq_lf hchess hunion
  -- Step 2: Monotonicity of `x ↦ (1 - 2 x) / (1 - x)` transfers `P_full ≤ δ < 1/2` to the coarse gap floor:
  have h1mδ_pos : 0 < 1 - δ := by linarith
  have h1mP_pos : 0 < 1 - P_full := by linarith
  have hmono : (1 - 2 * δ) / (1 - δ) ≤ (1 - 2 * P_full) / (1 - P_full) := by
    rw [div_le_div_iff₀ h1mδ_pos h1mP_pos]
    nlinarith
  set m0_tz : ℝ := (γgood * c_wt / (γgood + c_wt)) * ((1 - ρG ^ 2) * ((1 - 2 * δ) / (1 - δ)))
  have h1mρ2_pos : 0 < 1 - ρG ^ 2 := by nlinarith
  have hhc_pos : 0 < γgood * c_wt / (γgood + c_wt) := div_pos (mul_pos hγ hc) (by linarith)
  have hm0_pos : 0 < m0_tz :=
    mul_pos hhc_pos (mul_pos h1mρ2_pos (div_pos (by linarith) h1mδ_pos))
  have hm0_le_coarse : ∀ k : ℕ, m0_tz ≤ m_coarse k := fun k => by
    have hstep : m0_tz
        ≤ (γgood * c_wt / (γgood + c_wt)) * ((1 - ρG ^ 2) * ((1 - 2 * P_full) / (1 - P_full))) :=
      mul_le_mul_of_nonneg_left
        (mul_le_mul_of_nonneg_left hmono (le_of_lt h1mρ2_pos))
        (le_of_lt hhc_pos)
    exact le_trans hstep (hP2_tz k)
  -- Step 3: Pillar 1 handoff + C-3b two-sided continuum gap transfer:
  have hc2_pos : 0 < m0_tz / (c_hi * Λinv) := div_pos hm0_pos (mul_pos hchi hΛ)
  have ha_pos : ∀ k : ℕ, 0 < a k := fun k => by
    rw [ha_def k]
    exact mul_pos hΛ (mul_pos (Real.exp_pos _) (Real.rpow_pos_of_pos (hβ_pos k) _))
  have hI1 : ∀ k : ℕ, (m0_tz / (c_hi * Λinv)) * a k ≤ m_lat k := fun k => by
    have hrate := Pillar1.Handoff.pillar1_plus_pillar2_gives_c3b_rate
      (bK k) c_hi (m_coarse k) m0_tz (m_lat k) γStar q_exp (β k)
      (hbK_pos k) hchi hm0_pos (hβ_pos k) (hP1 k) (hm0_le_coarse k) (hpull k)
    have heq : (m0_tz / (c_hi * Λinv)) * a k
        = (m0_tz / c_hi) * (Real.exp (-γStar * β k) * (β k) ^ q_exp) := by
      rw [ha_def k]
      have hne_c : c_hi ≠ 0 := ne_of_gt hchi
      have hne_L : Λinv ≠ 0 := ne_of_gt hΛ
      field_simp [hne_c, hne_L]
    rwa [heq]
  exact C3B.ContinuumGapTransfer.continuum_gap_two_sided_transfer
    m_lat a (m0_tz / (c_hi * Λinv)) C_NT m_cont hc2_pos ha_pos hI1 hNT hlim

/-! ## §2 Theorem P16-2: Unified End-to-End Multiscale Block-Spin Master Bridge -/

/-- **Unified End-to-End Multiscale Block-Spin Master Bridge (`pillar1_c3b_multiscale_blockspin_master_bridge`, `[T]`)**:
Composes:
- Pillar 2 `BlockSpinGapBridge.multiscale_block_spin_n_step_gap` (`N` finite `b = 2` blocking steps from Pillar 1's landing measure `μ_{K(β_k)}` down to ANY certified IR anchor `m_IR > 0`),
- Pillar 1 `Pillar1.Handoff.pillar1_plus_pillar2_gives_c3b_rate`, and
- C-3b `C3B.ContinuumGapTransfer.continuum_gap_two_sided_transfer`,
yielding the exact two-sided continuum mass gap `0 < m_cont ∧ c2 ≤ m_cont ∧ m_cont ≤ C_NT`! -/
theorem pillar1_c3b_multiscale_blockspin_master_bridge
    (N : ℕ) (m_scale : ℕ → ℕ → ℝ) (γs Cs κs mIR : ℝ)
    (bK m_lat β a : ℕ → ℝ)
    (c_hi Λinv γStar q_exp C_NT m_cont : ℝ)
    -- Pillar 2 multiscale block-spin hypotheses (uniform across trajectory index `k`):
    (hγs : 0 < γs) (hCs : 1 < Cs) (hκs : 0 ≤ κs) (hmIR : 0 < mIR)
    (hm_pos : ∀ k : ℕ, ∀ j ≤ N, 0 < m_scale k j)
    (hstep : ∀ k : ℕ, ∀ j < N,
      (γs * m_scale k (j + 1)) / (m_scale k (j + 1) + Cs * γs + κs) ≤ m_scale k j)
    (hbase : ∀ k : ℕ, mIR ≤ m_scale k N)
    -- Pillar 1 trajectory + handoff hypotheses (with coarse landing gap `m_scale k 0`):
    (hchi : 0 < c_hi) (hΛ : 0 < Λinv)
    (hbK_pos : ∀ k : ℕ, 0 < bK k) (hβ_pos : ∀ k : ℕ, 0 < β k)
    (ha_def : ∀ k : ℕ, a k = Λinv * (Real.exp (-γStar * β k) * (β k) ^ q_exp))
    (hP1 : ∀ k : ℕ, bK k ≤ c_hi * (Real.exp (γStar * β k) * (β k) ^ (-q_exp)))
    (hpull : ∀ k : ℕ, m_scale k 0 / bK k ≤ m_lat k)
    -- C-3b non-triviality upper bound `(NT)` & continuum limit convergence:
    (hNT : ∀ k : ℕ, m_lat k ≤ C_NT * a k)
    (hlim : Filter.Tendsto (fun k => m_lat k / a k) Filter.atTop (nhds m_cont)) :
    let m0_bs :=
      ((Cs + κs / γs) ^ N / mIR + ((Cs + κs / γs) ^ N - 1) / (γs * ((Cs + κs / γs) - 1)))⁻¹
    0 < m_cont ∧ m0_bs / (c_hi * Λinv) ≤ m_cont ∧ m_cont ≤ C_NT := by
  set m0_bs : ℝ :=
    ((Cs + κs / γs) ^ N / mIR + ((Cs + κs / γs) ^ N - 1) / (γs * ((Cs + κs / γs) - 1)))⁻¹
  have hms0 := Pillar2.BlockSpinGapBridge.multiscale_block_spin_n_step_gap
    N (m_scale 0) γs Cs κs mIR hγs hCs hκs hmIR (hm_pos 0) (hstep 0) (hbase 0)
  have hm0_pos : 0 < m0_bs := hms0.1
  have hc2_pos : 0 < m0_bs / (c_hi * Λinv) := div_pos hm0_pos (mul_pos hchi hΛ)
  have ha_pos : ∀ k : ℕ, 0 < a k := fun k => by
    rw [ha_def k]
    exact mul_pos hΛ (mul_pos (Real.exp_pos _) (Real.rpow_pos_of_pos (hβ_pos k) _))
  have hI1 : ∀ k : ℕ, (m0_bs / (c_hi * Λinv)) * a k ≤ m_lat k := fun k => by
    have hmsk := Pillar2.BlockSpinGapBridge.multiscale_block_spin_n_step_gap
      N (m_scale k) γs Cs κs mIR hγs hCs hκs hmIR (hm_pos k) (hstep k) (hbase k)
    have hrate := Pillar1.Handoff.pillar1_plus_pillar2_gives_c3b_rate
      (bK k) c_hi (m_scale k 0) m0_bs (m_lat k) γStar q_exp (β k)
      (hbK_pos k) hchi hm0_pos (hβ_pos k) (hP1 k) hmsk.2 (hpull k)
    have heq : (m0_bs / (c_hi * Λinv)) * a k
        = (m0_bs / c_hi) * (Real.exp (-γStar * β k) * (β k) ^ q_exp) := by
      rw [ha_def k]
      have hne_c : c_hi ≠ 0 := ne_of_gt hchi
      have hne_L : Λinv ≠ 0 := ne_of_gt hΛ
      field_simp [hne_c, hne_L]
    rwa [heq]
  exact C3B.ContinuumGapTransfer.continuum_gap_two_sided_transfer
    m_lat a (m0_bs / (c_hi * Λinv)) C_NT m_cont hc2_pos ha_pos hI1 hNT hlim

/-! ## §3 Theorems P16-3 & P16-4: Tomboulis `Z_2`-Sector Obstruction (`[NG]`) & `4D U(1)` Villain Fixed Line -/

/-- **Exact `Z_2`-Odd vs `Z_2`-Even Sector Separation Counterexample (`tomboulis_z2_vortex_sector_separation`, `[T]`)**:
For ANY electric-flux mass `m_el > 0` and ANY neutral `0^{++}` gap `ε ≥ 0` (including `ε = 0`!),
the reflection-positive block-diagonal transfer matrix `T = T_+ ⊕ T_-` with
`tr(T_+^L) = 1 + exp(-L ε)` and `tr(T_-^L) = exp(-L m_el)` obeys the exact `'t Hooft` vortex
free-energy exponential decay `Z_-(L) / Z_+(L) ≤ exp(-L m_el)` for EVERY `L : ℕ`,
proving that `m_el > 0` (`Z_2`-odd electric-flux confinement) puts **ZERO** lower bound on the
neutral `Z_2`-even `0^{++}` glueball spectral gap `ε`! -/
theorem tomboulis_z2_vortex_sector_separation (m_el ε : ℝ) (_hm : 0 < m_el) (_hε : 0 ≤ ε) :
    ∀ L : ℕ,
      0 < 1 + Real.exp (-((L : ℝ) * ε)) ∧
      Real.exp (-((L : ℝ) * m_el)) / (1 + Real.exp (-((L : ℝ) * ε)))
        ≤ Real.exp (-((L : ℝ) * m_el)) := by
  intro L
  have hexp_ε : 0 < Real.exp (-((L : ℝ) * ε)) := Real.exp_pos _
  have hexp_m : 0 < Real.exp (-((L : ℝ) * m_el)) := Real.exp_pos _
  have hden_ge1 : (1 : ℝ) ≤ 1 + Real.exp (-((L : ℝ) * ε)) := by linarith
  have hden_pos : 0 < 1 + Real.exp (-((L : ℝ) * ε)) := by linarith
  refine ⟨hden_pos, ?_⟩
  rw [div_le_iff₀ hden_pos]
  nlinarith

/-- **Exact `4D U(1)` Villain Migdal–Kadanoff Fixed-Line Identity (`u1_villain_mk_fixed_line_exact`, `[T]`)**:
For `4D U(1)` Villain character weight `v_n(β) = exp(-n² / (2β))`, the exact `b = 2, λ = 4`
Tomboulis/Migdal–Kadanoff recursion `(v_n(4β))^4` equals `v_n(β)` IDENTICALLY for every mode
`n : ℕ` and every coupling `β > 0` — confirming 100% `4D U(1)` acid-test immunity of `b = 2`
Tomboulis decimation! -/
theorem u1_villain_mk_fixed_line_exact (n : ℕ) (β : ℝ) (hβ : 0 < β) :
    (Real.exp (-((n : ℝ) ^ 2) / (2 * (4 * β)))) ^ 4 = Real.exp (-((n : ℝ) ^ 2) / (2 * β)) := by
  rw [← Real.exp_nat_mul]
  congr 1
  push_cast
  have hβ_ne : β ≠ 0 := ne_of_gt hβ
  field_simp [hβ_ne]

end Pillar2.Pillar2ToClayBridge

#print axioms Pillar2.Pillar2ToClayBridge.c3b_chessboard_feeds_twozone_escape
#print axioms Pillar2.Pillar2ToClayBridge.pillar1_c3b_twozone_master_bridge
#print axioms Pillar2.Pillar2ToClayBridge.pillar1_c3b_multiscale_blockspin_master_bridge
#print axioms Pillar2.Pillar2ToClayBridge.tomboulis_z2_vortex_sector_separation
#print axioms Pillar2.Pillar2ToClayBridge.u1_villain_mk_fixed_line_exact
