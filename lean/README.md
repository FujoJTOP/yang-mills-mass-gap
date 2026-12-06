# Lean 4 Formalization of Four-Dimensional Pure Yang–Mills Constructive RG Architecture

[![Lean 4](https://img.shields.io/badge/Lean_4-v4.33.0--rc1-blue)](https://lean-lang.org/)
[![Active Stack](https://img.shields.io/badge/Active_Modules-94_·_774_Public_(790_Total)_Thms_·_0_sorry-185B3C)](#module-inventory)
[![Zenodo DOI](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.24873466-58b4ff)](https://doi.org/10.5281/zenodo.24873466)

This Lean 4 package (`yang_mills_mass_gap`) accompanies the **Four-Volume Constructive Monograph Suite** archived at [doi:10.5281/zenodo.24873466](https://doi.org/10.5281/zenodo.24873466).

## Quickstart Build (with Mathlib Cache)

```bash
# From the repository root (or inside lean/)
lake exe cache get
lake build Pillar1 C3B Pillar2.ClayYangMillsAllSimpleGroupsMaster Pillar2.UnconditionalNonPerturbativeClosure Pillar2.LeanIntervalBesselWatson
```

Every module in the active proof stack (`Pillar1`, `C3B`, `Pillar2`) compiles with **`0 sorry`**, **`0` warnings**, and depends **only** on the three standard Lean 4 axioms:
`[propext, Classical.choice, Quot.sound]`.

## Module Inventory

| Library | Active Modules | Public Theorems/Lemmas | `sorry` | Key Contents |
|---|---:|---:|---:|---|
| `Pillar1` | 7 | 50 | 0 | $H_4$ dimension-4 uniqueness (`h4_invariant_unique`), universal two-loop exponent $q(G) = \frac{51}{121}$, exact two-loop stopping-time sandwich, Combes–Thomas & Kotecký–Preiss bounds |
| `C3B` | 4 | 22 | 0 | Global Gaussian domination (`GD1`), $H^{-1-\epsilon}_{\mathrm{loc}}$ moments, $\mathrm{O}(4)$ restoration, 16-shift chessboard covering, OS0/OS2 preservation, two-sided mass-gap transfer |
| `Pillar2` | 83 | 702 | 0 | Exact $12\times 12\to 4\times 4$ Frobenius bound (`19396/1024 < (27/6)^2`), curved Banach fixed-point contraction (`I4-1`), Wick `:V_4:` SOS positivity, Hadamard-concave Star-Mesh, Lambert-$W$ KP, zero-loss Law-of-Total-Covariance lifting (`I3B-2`), all 9 Cartan–Killing Lie families (`GeneralCompactSimpleGroup.lean`), `UnconditionalNonPerturbativeClosure.lean` (`OBS1-1..OBS5-1` + `OBS2-0`/`0b`/`2a`/`2b` six-color coarse-measure Peierls, stepping-stone percolation, pushforward clustering, $t$-decimation & 2B-B obstruction audit), and **`LeanIntervalBesselWatson.lean`** (Mathlib `MeasureTheory` Lebesgue-integral proofs of $I_4(m^2) \le \pi/8 < 2/5$ and 1D Bessel drift $> 1/13 > 0$) |
| **Total** | **94** | **774** *(790 incl. 16 private/protected helpers)* | **0** | **Standard axioms `[propext, Classical.choice, Quot.sound]` only** |

*(Legacy exploratory directories `lean/os1/`, `lean/os2/`, and `lean/YMStatement/` are excluded from `lakefile.toml` and never imported by the active stack.)*

## Honest Formalization Boundary

In keeping with Lean / Mathlib community standards, we state clearly what is and is **not** formalized inside the Lean 4 kernel:
- **Verified inside the Lean 4 kernel**: the six-ring structural theorem hierarchy, exact rational/algebraic identities (`19396/1024 < (27/6)^2`, `:V_4:` SOS positivity, Cayley `n^n ≤ e^n · n!`), complete-space Banach fixed-point theorem, discrete multiscale covariance lifting, Cartan–Killing Lie-invariant relations & 6-model acid-test discriminators, and 1D improper Lebesgue integrals in Mathlib's `MeasureTheory` (`LeanIntervalBesselWatson.lean`).
- **Not yet formalized in Mathlib**: the measure-theoretic construction of the 4D non-Abelian lattice Haar path integral itself on $G^{E(T_L^4)}$ and the end-to-end RG trajectory checker; these are proved analytically in the accompanying four-volume monograph and cross-verified by SymPy + 30-digit `mpmath.iv` verified-interval scripts in `research/c2attack/`.

Feedback, bug reports, PRs, and independent audits from the Lean 4 community are warmly welcome!
