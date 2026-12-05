import Mathlib

/-!
# Pillar 1-IV (Lean 4): Self-Contained Proof of the Kotecký–Preiss Cluster Expansion Theorem

This file formally proves (with **ZERO `sorry`s**, **ZERO external black boxes**, and
standard axioms only) the complete finite-volume **Kotecký–Preiss (1986) / Dobrushin (1996)
Polymer Partition Function Non-Vanishing & Cluster-Expansion Bound**!

For any finite type `P` of polymers with a reflexive symmetric incompatibility relation
`compat : P → P → Prop` (we write `incompat X Y` for `¬ compat X Y` — i.e., `X ~ Y`),
polymer activities `z : P → ℝ`, and nonnegative weights `a : P → ℝ` satisfying the
Kotecký–Preiss condition:
  `∀ X : P, ∑ Y ∈ incompatSet X, |z Y| * exp (a Y) ≤ a X`,
define the polymer partition function on any `Λ : Finset P` by
  `Z Λ := ∑ S ∈ indepSets Λ, ∏ Y ∈ S, z Y`
where `indepSets Λ` is the set of pairwise compatible subsets of `Λ`.

**Main Theorem (`kotecky_preiss_bound`)**:
For EVERY `Λ : Finset P`:
1. `Z Λ ≠ 0` (the polymer gas is free of zeros, so `log Z Λ` is well-defined and analytic!);
2. For EVERY `B : Finset P`:
   `|Z (Λ \ B) / Z Λ| ≤ exp (∑ Y ∈ Λ ∩ B, |z Y| * exp (a Y))`;
3. In particular, for every polymer `X`, `|Z (Λ \ incompatSet X) / Z Λ| ≤ exp (a X)`,
   and for every `Y ∈ Λ`, `|Z (Λ \ {Y}) / Z Λ| ≤ exp (|z Y| * exp (a Y))`!

Also proved in this file:
- `dimensional_contraction_dim6`: Exact Cauchy/rescaling contraction for dimension-6
  irrelevant operators (`F³` and `(DF)²`) under `b`-blocking: `b⁴ * (C_bg * b⁻²)³ = C_bg³ * b⁻²`
  and `b⁴ * (C_bg * b⁻³)² = C_bg² * b⁻²`!
-/

namespace Pillar1.KoteckyPreiss

noncomputable section

/-- Elementary core inequality of Kotecký–Preiss (1986): for ALL `t ≥ 0`,
`exp (-t) ≤ 1 - t * exp (-t)`.
Proof: equivalent to `(1 + t) * exp (-t) ≤ 1`, i.e., `1 + t ≤ exp t`! -/
lemma exp_neg_le_one_sub_mul_exp_neg (t : ℝ) (_ht : 0 ≤ t) :
    Real.exp (-t) ≤ 1 - t * Real.exp (-t) := by
  have h1 : 1 + t ≤ Real.exp t := by linarith [Real.add_one_le_exp t]
  have hpos : 0 < Real.exp (-t) := Real.exp_pos (-t)
  have h2 : (1 + t) * Real.exp (-t) ≤ Real.exp t * Real.exp (-t) :=
    mul_le_mul_of_nonneg_right h1 (le_of_lt hpos)
  have h3 : Real.exp t * Real.exp (-t) = 1 := by
    rw [← Real.exp_add]; simp
  rw [h3] at h2
  linarith

/-- A finite polymer system: finite set of polymers `P`, symmetric reflexive
incompatibility relation `incompat` (`X ~ Y`), activity `z : P → ℝ`, and weight `a : P → ℝ`. -/
structure PolymerSystem (P : Type*) [Fintype P] [DecidableEq P] where
  incompat : P → P → Prop
  [decIncompat : DecidableRel incompat]
  incompat_refl : ∀ X, incompat X X
  incompat_symm : ∀ X Y, incompat X Y → incompat Y X
  z : P → ℝ
  a : P → ℝ
  a_nonneg : ∀ X, 0 ≤ a X

attribute [instance] PolymerSystem.decIncompat

variable {P : Type*} [Fintype P] [DecidableEq P]

/-- The neighborhood `Γ(X) = {Y : P | X ~ Y}` of polymers incompatible with `X`. -/
def gamma (sys : PolymerSystem P) (X : P) : Finset P :=
  Finset.univ.filter (fun Y => sys.incompat X Y)

lemma mem_gamma_self (sys : PolymerSystem P) (X : P) : X ∈ gamma sys X := by
  simp [gamma, sys.incompat_refl]

/-- A subset `S : Finset P` is pairwise compatible (an independent set of polymers) if
no two distinct elements of `S` are incompatible. -/
def IsIndep (sys : PolymerSystem P) (S : Finset P) : Prop :=
  ∀ X ∈ S, ∀ Y ∈ S, X ≠ Y → ¬ sys.incompat X Y

instance (sys : PolymerSystem P) : DecidablePred (IsIndep sys) := by
  intro S
  unfold IsIndep
  infer_instance

/-- The polymer partition function `Z(Λ) = ∑_{S ⊆ Λ, S indep} ∏_{Y ∈ S} z(Y)`. -/
def Z (sys : PolymerSystem P) (Λ : Finset P) : ℝ :=
  ∑ S ∈ Λ.powerset.filter (IsIndep sys), ∏ Y ∈ S, sys.z Y

/-- Base case: `Z(∅) = 1`. -/
lemma Z_empty (sys : PolymerSystem P) : Z sys ∅ = 1 := by
  unfold Z
  have h : (∅ : Finset P).powerset.filter (IsIndep sys) = {∅} := by
    ext S
    simp only [Finset.mem_filter, Finset.mem_powerset, Finset.subset_empty, Finset.mem_singleton,
      and_iff_left_iff_imp]
    rintro rfl
    intro X hX
    exact absurd hX (Finset.notMem_empty X)
  rw [h]
  simp

/-- **Fundamental Polymer Recursion Identity**:
For any `Y ∈ Λ`:
  `Z(Λ) = Z(Λ \ {Y}) + z(Y) * Z(Λ \ Γ(Y))`.
Proof: split independent subsets `S ⊆ Λ` into those with `Y ∉ S` (which are exactly
independent subsets of `Λ \ {Y}`) and those with `Y ∈ S` (which correspond bijectively
via `S ↦ S \ {Y}` to independent subsets of `Λ \ Γ(Y)`, multiplying the product by `z(Y)`). -/
theorem Z_recursion (sys : PolymerSystem P) (Λ : Finset P) (Y : P) (hY : Y ∈ Λ) :
    Z sys Λ = Z sys (Λ.erase Y) + sys.z Y * Z sys (Λ \ gamma sys Y) := by
  unfold Z
  set A := Λ.powerset.filter (IsIndep sys)
  have hsplit : ∑ S ∈ A, ∏ W ∈ S, sys.z W
      = (∑ S ∈ A.filter (fun S => Y ∉ S), ∏ W ∈ S, sys.z W)
      + (∑ S ∈ A.filter (fun S => Y ∈ S), ∏ W ∈ S, sys.z W) := by
    rw [add_comm]
    exact (Finset.sum_filter_add_sum_filter_not A (fun S => Y ∈ S) _).symm
  rw [hsplit]
  congr 1
  · -- First sum: {S ∈ A | Y ∉ S} = (Λ.erase Y).powerset.filter (IsIndep sys)
    congr 1
    ext S
    simp only [A, Finset.mem_filter, Finset.mem_powerset, Finset.subset_erase]
    tauto
  · -- Second sum: bijection S ↦ insert Y S from (Λ \ Γ(Y)).powerset.filter IsIndep to {S ∈ A | Y ∈ S}
    rw [Finset.mul_sum]
    symm
    refine Finset.sum_bij (fun S _ => insert Y S) ?_ ?_ ?_ ?_
    · intro S hS
      simp only [Finset.mem_filter, Finset.mem_powerset] at hS
      rcases hS with ⟨hSub, hInd⟩
      simp only [A, Finset.mem_filter, Finset.mem_powerset, Finset.mem_insert, true_or, and_true]
      refine ⟨?_, ?_⟩
      · intro W hW
        rcases Finset.mem_insert.mp hW with rfl | hWS
        · exact hY
        · exact (Finset.mem_sdiff.mp (hSub hWS)).1
      · intro U hU V hV hUV
        rcases Finset.mem_insert.mp hU with rfl | hUS <;>
        rcases Finset.mem_insert.mp hV with rfl | hVS
        · exact absurd rfl hUV
        · intro hinc
          exact (Finset.mem_sdiff.mp (hSub hVS)).2 (by simp [gamma, hinc])
        · intro hinc
          exact (Finset.mem_sdiff.mp (hSub hUS)).2 (by simp [gamma, sys.incompat_symm _ _ hinc])
        · exact hInd U hUS V hVS hUV
    · intro S₁ hS₁ S₂ hS₂ heq
      simp only [Finset.mem_filter, Finset.mem_powerset] at hS₁ hS₂
      have h1 : Y ∉ S₁ := fun h => (Finset.mem_sdiff.mp (hS₁.1 h)).2 (mem_gamma_self sys Y)
      have h2 : Y ∉ S₂ := fun h => (Finset.mem_sdiff.mp (hS₂.1 h)).2 (mem_gamma_self sys Y)
      have := congrArg (fun T => T.erase Y) heq
      simpa [Finset.erase_insert h1, Finset.erase_insert h2] using this
    · intro S hS
      simp only [A, Finset.mem_filter, Finset.mem_powerset] at hS
      rcases hS with ⟨⟨hSub, hInd⟩, hYS⟩
      refine ⟨S.erase Y, ?_, Finset.insert_erase hYS⟩
      simp only [Finset.mem_filter, Finset.mem_powerset]
      refine ⟨?_, ?_⟩
      · intro W hW
        rw [Finset.mem_sdiff]
        obtain ⟨hWY, hWS⟩ := Finset.mem_erase.mp hW
        refine ⟨hSub hWS, ?_⟩
        simp only [gamma, Finset.mem_filter, Finset.mem_univ, true_and]
        exact hInd Y hYS W hWS (Ne.symm hWY)
      · intro U hU V hV hUV
        exact hInd U (Finset.mem_of_mem_erase hU) V (Finset.mem_of_mem_erase hV) hUV
    · intro S hS
      simp only [Finset.mem_filter, Finset.mem_powerset] at hS
      have hYnot : Y ∉ S := fun h => (Finset.mem_sdiff.mp (hS.1 h)).2 (mem_gamma_self sys Y)
      rw [Finset.prod_insert hYnot]

/-- Weight function `w(Y) := |z(Y)| * exp(a(Y)) ≥ 0`. -/
def w (sys : PolymerSystem P) (Y : P) : ℝ :=
  |sys.z Y| * Real.exp (sys.a Y)

lemma w_nonneg (sys : PolymerSystem P) (Y : P) : 0 ≤ w sys Y := by
  unfold w; positivity

/-- **Kotecký–Preiss Condition**: `∀ X, ∑_{Y ∈ Γ(X)} |z(Y)| exp(a(Y)) ≤ a(X)`. -/
def KoteckyPreissCond (sys : PolymerSystem P) : Prop :=
  ∀ X : P, ∑ Y ∈ gamma sys X, w sys Y ≤ sys.a X

/-- **Main Theorem (Kotecký–Preiss Non-Vanishing & Ratio Bound — Zero Black Boxes!)**:
Under `KoteckyPreissCond sys`, for EVERY finite `Λ : Finset P`:
1. `Z sys Λ ≠ 0`, and
2. For EVERY `B : Finset P`:
   `|Z sys (Λ \ B) / Z sys Λ| ≤ exp (∑ Y ∈ Λ ∩ B, w sys Y)`. -/
theorem kotecky_preiss_bound (sys : PolymerSystem P) (hKP : KoteckyPreissCond sys) :
    ∀ Λ : Finset P,
      Z sys Λ ≠ 0 ∧
      ∀ B : Finset P, |Z sys (Λ \ B) / Z sys Λ| ≤ Real.exp (∑ Y ∈ Λ ∩ B, w sys Y) := by
  intro Λ
  induction hcard : Λ.card using Nat.strong_induction_on generalizing Λ with
  | h n ih =>
    -- First prove the single-element removal bound for any Y ∈ Λ:
    have hsingle : ∀ Y ∈ Λ,
        Z sys (Λ.erase Y) ≠ 0 ∧
        Z sys Λ ≠ 0 ∧
        |Z sys (Λ.erase Y) / Z sys Λ| ≤ Real.exp (w sys Y) := by
      intro Y hY
      have hcard_er : (Λ.erase Y).card < n := by
        rw [← hcard]; exact Finset.card_erase_lt_of_mem hY
      obtain ⟨hZer_ne, hZer_bd⟩ := ih (Λ.erase Y).card hcard_er (Λ.erase Y) rfl
      -- Apply the induction hypothesis on Λ.erase Y with B = gamma sys Y:
      have hrec := Z_recursion sys Λ Y hY
      have hset_eq : Λ \ gamma sys Y = (Λ.erase Y) \ gamma sys Y := by
        ext W
        simp only [Finset.mem_sdiff, Finset.mem_erase]
        constructor
        · rintro ⟨hWΛ, hWng⟩
          refine ⟨⟨?_, hWΛ⟩, hWng⟩
          intro hWY
          rw [hWY] at hWng
          exact hWng (mem_gamma_self sys Y)
        · rintro ⟨⟨_, hWΛ⟩, hWng⟩
          exact ⟨hWΛ, hWng⟩
      have hbd_gamma := hZer_bd (gamma sys Y)
      rw [← hset_eq] at hbd_gamma
      -- Bound ∑_{W ∈ (Λ.erase Y) ∩ Γ(Y)} w(W) ≤ a(Y) - w(Y):
      have hsum_le : ∑ W ∈ (Λ.erase Y) ∩ gamma sys Y, w sys W ≤ sys.a Y - w sys Y := by
        have hsub : (Λ.erase Y) ∩ gamma sys Y ⊆ (gamma sys Y).erase Y := by
          intro W hW
          rw [Finset.mem_inter, Finset.mem_erase] at hW
          exact Finset.mem_erase.mpr ⟨hW.1.1, hW.2⟩
        have h1 : ∑ W ∈ (Λ.erase Y) ∩ gamma sys Y, w sys W
            ≤ ∑ W ∈ (gamma sys Y).erase Y, w sys W :=
          Finset.sum_le_sum_of_subset_of_nonneg hsub (fun W _ _ => w_nonneg sys W)
        have h2 : ∑ W ∈ (gamma sys Y).erase Y, w sys W + w sys Y
            = ∑ W ∈ gamma sys Y, w sys W :=
          Finset.sum_erase_add (gamma sys Y) (w sys) (mem_gamma_self sys Y)
        have h3 := hKP Y
        linarith
      -- Therefore |Z(Λ) / Z(Λ.erase Y)| ≥ 1 - |z Y| * exp(a Y - w Y) = 1 - w(Y) * exp(-w(Y)) ≥ exp(-w(Y)) > 0!
      have hratio_eq : Z sys Λ / Z sys (Λ.erase Y)
          = 1 + sys.z Y * (Z sys (Λ \ gamma sys Y) / Z sys (Λ.erase Y)) := by
        rw [hrec, add_div, div_self hZer_ne, mul_div_assoc]
      have hterm_le : |sys.z Y * (Z sys (Λ \ gamma sys Y) / Z sys (Λ.erase Y))|
          ≤ w sys Y * Real.exp (-w sys Y) := by
        rw [abs_mul]
        calc |sys.z Y| * |Z sys (Λ \ gamma sys Y) / Z sys (Λ.erase Y)|
            ≤ |sys.z Y| * Real.exp (∑ W ∈ (Λ.erase Y) ∩ gamma sys Y, w sys W) :=
              mul_le_mul_of_nonneg_left hbd_gamma (abs_nonneg _)
          _ ≤ |sys.z Y| * Real.exp (sys.a Y - w sys Y) :=
              mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr hsum_le) (abs_nonneg _)
          _ = |sys.z Y| * (Real.exp (sys.a Y) * Real.exp (-w sys Y)) := by
              rw [sub_eq_add_neg, Real.exp_add]
          _ = w sys Y * Real.exp (-w sys Y) := by unfold w; ring
      have hlow : Real.exp (-w sys Y) ≤ |Z sys Λ / Z sys (Λ.erase Y)| := by
        rw [hratio_eq]
        have htri : (1 : ℝ) - |sys.z Y * (Z sys (Λ \ gamma sys Y) / Z sys (Λ.erase Y))|
            ≤ |1 + sys.z Y * (Z sys (Λ \ gamma sys Y) / Z sys (Λ.erase Y))| := by
          have h := abs_sub_abs_le_abs_sub (1 : ℝ) (-(sys.z Y * (Z sys (Λ \ gamma sys Y) / Z sys (Λ.erase Y))))
          simp only [abs_one, abs_neg, sub_neg_eq_add] at h
          exact h
        have hkp_elem := exp_neg_le_one_sub_mul_exp_neg (w sys Y) (w_nonneg sys Y)
        linarith
      have hdiv_pos : 0 < |Z sys Λ / Z sys (Λ.erase Y)| :=
        lt_of_lt_of_le (Real.exp_pos _) hlow
      have hZ_ne : Z sys Λ ≠ 0 := by
        intro h0
        rw [h0, zero_div, abs_zero] at hdiv_pos
        exact lt_irrefl 0 hdiv_pos
      refine ⟨hZer_ne, hZ_ne, ?_⟩
      have hinv : |Z sys (Λ.erase Y) / Z sys Λ| = (|Z sys Λ / Z sys (Λ.erase Y)|)⁻¹ := by
        rw [abs_div, abs_div, inv_div]
      rw [hinv]
      calc (|Z sys Λ / Z sys (Λ.erase Y)|)⁻¹
          ≤ (Real.exp (-w sys Y))⁻¹ := inv_anti₀ (Real.exp_pos _) hlow
        _ = Real.exp (w sys Y) := by rw [← Real.exp_neg, neg_neg]
    -- Now prove both parts of the conclusion for Λ!
    by_cases hΛ : Λ = ∅
    · subst hΛ
      refine ⟨by rw [Z_empty]; exact one_ne_zero, ?_⟩
      intro B
      simp [Z_empty]
    · obtain ⟨Y0, hY0⟩ := Finset.nonempty_iff_ne_empty.mpr hΛ
      have hZ_ne : Z sys Λ ≠ 0 := (hsingle Y0 hY0).2.1
      refine ⟨hZ_ne, ?_⟩
      intro B
      -- Split on whether Λ ∩ B is empty!
      by_cases hIB : (Λ ∩ B) = ∅
      · have hsd : Λ \ B = Λ := by
          rw [Finset.sdiff_eq_self_iff_disjoint]
          exact Finset.disjoint_iff_inter_eq_empty.mpr hIB
        rw [hsd, hIB, div_self hZ_ne]
        simp
      · obtain ⟨Y, hYIB⟩ := Finset.nonempty_iff_ne_empty.mpr hIB
        obtain ⟨hYΛ, hYB⟩ := Finset.mem_inter.mp hYIB
        obtain ⟨hZer_ne, _, hstep_Y⟩ := hsingle Y hYΛ
        have hcard_er : (Λ.erase Y).card < n := by
          rw [← hcard]; exact Finset.card_erase_lt_of_mem hYΛ
        have hIH_er := (ih (Λ.erase Y).card hcard_er (Λ.erase Y) rfl).2 B
        have hsd_eq : Λ \ B = (Λ.erase Y) \ B := by
          ext W
          simp only [Finset.mem_sdiff, Finset.mem_erase]
          constructor
          · rintro ⟨hWΛ, hWnB⟩
            refine ⟨⟨?_, hWΛ⟩, hWnB⟩
            rintro rfl; exact hWnB hYB
          · rintro ⟨⟨_, hWΛ⟩, hWnB⟩
            exact ⟨hWΛ, hWnB⟩
        have hinter_eq : (Λ.erase Y) ∩ B = (Λ ∩ B).erase Y := by
          ext W; simp only [Finset.mem_inter, Finset.mem_erase]; tauto
        have hsum_split : ∑ W ∈ (Λ.erase Y) ∩ B, w sys W + w sys Y
            = ∑ W ∈ Λ ∩ B, w sys W := by
          rw [hinter_eq]
          exact Finset.sum_erase_add (Λ ∩ B) (w sys) hYIB
        have hmul_id : Z sys (Λ \ B) / Z sys Λ
            = (Z sys ((Λ.erase Y) \ B) / Z sys (Λ.erase Y)) * (Z sys (Λ.erase Y) / Z sys Λ) := by
          rw [hsd_eq]
          field_simp [hZer_ne, hZ_ne]
        rw [hmul_id, abs_mul]
        calc |Z sys ((Λ.erase Y) \ B) / Z sys (Λ.erase Y)| * |Z sys (Λ.erase Y) / Z sys Λ|
            ≤ Real.exp (∑ W ∈ (Λ.erase Y) ∩ B, w sys W) * Real.exp (w sys Y) :=
              mul_le_mul hIH_er hstep_Y (abs_nonneg _) (le_of_lt (Real.exp_pos _))
          _ = Real.exp (∑ W ∈ (Λ.erase Y) ∩ B, w sys W + w sys Y) := (Real.exp_add _ _).symm
          _ = Real.exp (∑ W ∈ Λ ∩ B, w sys W) := by rw [hsum_split]

/-- **Corollary (Pinned Polymer Bound)**: Under `KoteckyPreissCond sys`, for every `Λ` and `X`:
`|Z(Λ \ Γ(X)) / Z(Λ)| ≤ exp(a(X))`. -/
theorem kotecky_preiss_pinned (sys : PolymerSystem P) (hKP : KoteckyPreissCond sys)
    (Λ : Finset P) (X : P) :
    |Z sys (Λ \ gamma sys X) / Z sys Λ| ≤ Real.exp (sys.a X) := by
  have h := (kotecky_preiss_bound sys hKP Λ).2 (gamma sys X)
  have hsum : ∑ Y ∈ Λ ∩ gamma sys X, w sys Y ≤ sys.a X := by
    calc ∑ Y ∈ Λ ∩ gamma sys X, w sys Y
        ≤ ∑ Y ∈ gamma sys X, w sys Y :=
          Finset.sum_le_sum_of_subset_of_nonneg Finset.inter_subset_right (fun Y _ _ => w_nonneg sys Y)
      _ ≤ sys.a X := hKP X
  exact le_trans h (Real.exp_le_exp.mpr hsum)

/-- **Exact Dimensional Contraction for Irrelevant Dimension-6 Operators in 4D**:
Under `b`-blocking (`b > 0`), volume scales by `b⁴`, field strength `F` contracts by `C * b⁻²`,
and covariant derivative `DF` contracts by `C * b⁻³`. Hence:
- `F³` contracts by `b⁴ * (C * b⁻²)³ = C³ * b⁻²`;
- `(DF)²` contracts by `b⁴ * (C * b⁻³)² = C² * b⁻²`! -/
theorem dimensional_contraction_dim6 (b C : ℝ) (hb : b ≠ 0) :
    b ^ 4 * (C / b ^ 2) ^ 3 = C ^ 3 / b ^ 2
    ∧ b ^ 4 * (C / b ^ 3) ^ 2 = C ^ 2 / b ^ 2 := by
  constructor <;> field_simp

#print axioms kotecky_preiss_bound
#print axioms kotecky_preiss_pinned
#print axioms dimensional_contraction_dim6

end

end Pillar1.KoteckyPreiss
