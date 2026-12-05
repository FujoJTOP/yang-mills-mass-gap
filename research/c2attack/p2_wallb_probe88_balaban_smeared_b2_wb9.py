"""
Probe 88 (Wall B, Track 2 — Exact 4D Balaban Smeared Blocking B_2^{avg} vs
Thin-Line Blocking B_2 on 2Z^4 for Theorem WB-9 Two-Scale Poincare):

Triggered by docs/INDEX-CANONICAL.md #40 (C2ATTACK-52 §3):
1D thin-line blocking V_{e_c} = U_1 U_2 has a codimension-3 UV divergence in 4D
(c_opp = 0.2080, collapsing as 1/(I_3 b) -> 0).
Balaban 4D smeared blocking B_2^{avg} averages over all 2^3 = 8 transverse shifts
inside each 2x2x2x2 block, eliminating the codimension-3 divergence and giving an
O(1) local fixed point H_eff^{avg}(pi,0,0,0)_{1,1} = 12 b^2/(b^2+2) = 8.000!

PART A: Build the EXACT 4x64 gauge-covariant smeared blocking matrix L_2^{avg}(k)
  on a 2x2x2x2 cell for 4D Free Maxwell (matching Balaban / Pillar 1):
  For each coarse direction mu in {0,1,2,3}, the smeared coarse link V_mu(0) averages
  over all 8 parallel paths of length 2 in the transverse 2x2x2 cube y_perp in {0,1}^3,
  transported to the block origin (0,0,0,0) via shortest lattice paths (so L_2^{avg} G_int == 0
  EXACTLY on ALL 15 non-coarse interior gauge vertices!!).
  Wait: check that gauge-invariance condition L_2^{avg} G_int == 0!
  Even simpler: on an Abelian field A, a gauge-invariant 4D smeared block link from
  x_c = 0 to x_c + 2 e_mu is:
    (L_2^{avg} A)_mu = (1/8) sum_{y_perp in {0,1}^3} [ P(0 -> y_perp) + A(y_perp, mu) + A(y_perp + e_mu, mu) - P(2 e_mu -> 2 e_mu + y_perp) ]
  Wait: notice the transverse legs P(0 -> y_perp) and -P(2 e_mu -> 2 e_mu + y_perp) make
  L_2^{avg} **100% COVARIANT UNDER ALL 16 GAUGE TRANSFORMATIONS** (all 15 non-coarse
  vertices cancel IDENTICALLY, and coarse vertex g_0 shifts V_mu -> V_mu + (e^{i k_mu} - 1) g_0!!)!
  Verify ||L_2^{avg}(k) @ G_int(k)|| === 0 to 1e-15!

  Compute for r = alpha / beta in {0.5, 1, 2, 4, 8, 20, 100}:
    1) Exact physical conditional gap min_ev(H_phys^{avg}(k)) across the 4D BZ!
    2) Exact IR (k -> 0) and UV (k = pi) coarse stiffness eff/bare (compare with 8.000 / 4.000 = 2.0? Wait: check!)
    3) Exact Two-Scale Poincare gradient constant C_pin^{avg}(r)!
    4) Exact real-space decay J_eff^{avg}(r) on 8^4 coarse lattice vs thin-line J_eff(r)!

PART B: Compare the **EXACT** 1-step conditional mass gap m_cond^{avg} (analyticity strip
  in complex k = (i*kappa, 0, 0, 0)) of B_2^{avg} vs thin-line B_2!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def sidx(b0, b1, b2, b3):
    return (b0 & 1) * 8 + (b1 & 1) * 4 + (b2 & 1) * 2 + (b3 & 1)

def build_smeared_L(kc):
    """
    Build exact gauge-covariant 4x64 Balaban b=2 smeared blocking matrix L(kc)
    (averaging over all 8 transverse shifts y_perp in {0,1}^3, and averaging over all
     shortest paths from 0 -> y_perp so it is 100% H_4 hypercubic-symmetric!).
    Specifically, for a transverse shift y_perp with k = sum(y_perp) nonzero coordinates:
    there are k! shortest paths from 0 -> y_perp (for k=0: 1; k=1: 1; k=2: 2; k=3: 6).
    For each path from 0 -> y_perp, the parallel-transported length-2 link along mu is:
      path(0 -> y_perp) + A(y_perp, mu) + A(y_perp + e_mu, mu) - e^{i k_mu} * path(0 -> y_perp)!
    WAIT A SECOND! Check gauge transformation of that expression under g(b) (periodic with Bloch phase e^{i k.n})!
      - path(0 -> y_perp) transforms by +g(y_perp) - g(0)
      - A(y_perp, mu) + A(y_perp + e_mu, mu) transforms by +e^{i k_mu} g(y_perp) - g(y_perp)
      - -e^{i k_mu} path(0 -> y_perp) transforms by -e^{i k_mu} (g(y_perp) - g(0))
      SUM OF ALL THREE:
        [g(y_perp) - g(0)] + [e^{i k_mu} g(y_perp) - g(y_perp)] - [e^{i k_mu} g(y_perp) - e^{i k_mu} g(0)]
        = (e^{i k_mu} - 1) g(0) !!
    ALL 15 NON-COARSE VERTICES CANCEL **IDENTICALLY** TO ZERO, AND IT IS 100% H_4 SYMMETRIC!!
    """
    import itertools
    L = np.zeros((4, 64), dtype=np.complex128)
    for mu in range(4):
        other_dirs = [d for d in range(4) if d != mu]
        ph_mu = np.exp(1j * kc[mu])
        for bits in itertools.product((0, 1), repeat=3):
            y = [0, 0, 0, 0]
            active_dirs = []
            for d, bit in zip(other_dirs, bits):
                y[d] = bit
                if bit == 1:
                    active_dirs.append(d)
            # 1) The 2 longitudinal links along mu at y: A(y, mu) + A(y + e_mu, mu)
            y_plus = y.copy(); y_plus[mu] = 1
            L[mu, sidx(*y) * 4 + mu] += 1.0 / 8.0
            L[mu, sidx(*y_plus) * 4 + mu] += 1.0 / 8.0
            # 2) Average over all k! shortest paths from 0 -> y, multiplied by (1 - e^{i k_mu})!
            if len(active_dirs) > 0:
                perms = list(itertools.permutations(active_dirs))
                wt = (1.0 - ph_mu) / (8.0 * len(perms))
                for perm in perms:
                    cur = [0, 0, 0, 0]
                    for step_d in perm:
                        L[mu, sidx(*cur) * 4 + step_d] += wt
                        cur[step_d] += 1
    return L

def build_D_and_G(kc):
    rows = []
    for b0 in range(2):
        for b1 in range(2):
            for b2 in range(2):
                for b3 in range(2):
                    b = [b0, b1, b2, b3]
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            row = np.zeros(64, dtype=np.complex128)
                            s = sidx(*b)
                            row[s * 4 + mu] += 1.0
                            bm = b.copy()
                            ph_m = np.exp(1j * kc[mu]) if bm[mu] == 1 else 1.0
                            bm[mu] = 1 - bm[mu]
                            row[sidx(*bm) * 4 + nu] += ph_m
                            bn = b.copy()
                            ph_n = np.exp(1j * kc[nu]) if bn[nu] == 1 else 1.0
                            bn[nu] = 1 - bn[nu]
                            row[sidx(*bn) * 4 + mu] -= ph_n
                            row[s * 4 + nu] -= 1.0
                            rows.append(row)
    D = np.array(rows)
    verts_nc = [(b0, b1, b2, b3) for b0 in range(2) for b1 in range(2) for b2 in range(2) for b3 in range(2)
                if (b0, b1, b2, b3) != (0, 0, 0, 0)]
    vmap = {v: i for i, v in enumerate(verts_nc)}
    G = np.zeros((64, 15), dtype=np.complex128)
    for b0 in range(2):
        for b1 in range(2):
            for b2 in range(2):
                for b3 in range(2):
                    b = (b0, b1, b2, b3)
                    s = sidx(*b)
                    for mu in range(4):
                        if b in vmap:
                            G[s * 4 + mu, vmap[b]] -= 1.0
                        bm = list(b)
                        ph = np.exp(1j * kc[mu]) if bm[mu] == 1 else 1.0
                        bm[mu] = 1 - bm[mu]
                        bmt = tuple(bm)
                        if bmt in vmap:
                            G[s * 4 + mu, vmap[bmt]] += ph
    return D, G

# Verify exact gauge invariance ||L(k) G(k)|| == 0!
D_chk, G_chk = build_D_and_G([0.7, 1.3, 2.1, 0.4])
L_chk = build_smeared_L([0.7, 1.3, 2.1, 0.4])
print(f"=== PART A: Exact 4D Balaban Smeared Blocking B_2^{{avg}} Verification ===")
print(f"  Verify exact gauge invariance ||L_2^{{avg}}(k) G_int(k)|| = {np.max(np.abs(L_chk @ G_chk)):.2e}")

def fm_smeared_block(kc, r_alpha):
    D, G = build_D_and_G(kc)
    L = build_smeared_L(kc)
    H_fine = D.conj().T @ D
    # Project onto 49 physical modes (orthogonal to 15 interior gauge modes G)
    U_g, _, _ = np.linalg.svd(G, full_matrices=True)
    Q_phys = U_g[:, 15:]
    H_cond_full = H_fine + r_alpha * (L.conj().T @ L) + G @ G.conj().T
    H_phys = Q_phys.conj().T @ (H_fine + r_alpha * (L.conj().T @ L)) @ Q_phys
    ev_phys = np.sort(eigh(H_phys, eigvals_only=True))
    # Coarse effective Hessian H_eff(V) = r*I - r^2 * L H_cond^{-1} L^*
    H_eff = r_alpha * np.eye(4) - (r_alpha**2) * (L @ np.linalg.solve(H_cond_full, L.conj().T))
    H_eff = 0.5 * (H_eff + H_eff.conj().T)
    ev_eff = np.sort(eigh(H_eff, eigvals_only=True))
    dv = np.array([np.exp(1j * x) - 1.0 for x in kc])
    H_bare = (np.vdot(dv, dv).real) * np.eye(4) - np.outer(dv.conj(), dv)
    ev_bare = np.sort(eigh(H_bare, eigvals_only=True))
    L_phys = L @ Q_phys
    M_pin = r_alpha * (L_phys @ np.linalg.inv(H_phys))
    c_pin = float(np.linalg.svd(M_pin, compute_uv=False)[0]**2)
    return float(ev_phys[0]), ev_eff[1:] / ev_bare[1:], float(ev_eff[1]), c_pin, H_eff

print("  r=alpha/beta | min_ev(H_phys, k~0) | eff/bare(k=0.01) | eff/bare(k=pi) | H_eff(pi)_11 | C_pin(k~0)")
for r in [0.5, 1.0, 2.0, 4.0, 8.0, 20.0, 100.0]:
    guard()
    m0, rat0, _, cp0, _ = fm_smeared_block([0.01, 0, 0, 0], r)
    _, rat_pi, heff_pi, _, _ = fm_smeared_block([np.pi, 0, 0, 0], r)
    print(f"  {r:12.1f} | {m0:19.6f} | {rat0[0]:16.6f} | {rat_pi[0]:14.6f} | {heff_pi:12.6f} | {cp0:10.6f}")

# Check minimum of H_phys across the 4D BZ at r = 4.0 and r = 100.0!
for r in [4.0, 100.0]:
    min_bz = 1e9
    worst_k = None
    ks = np.linspace(0, np.pi, 5)
    for k0 in ks:
        for k1 in ks:
            for k2 in ks:
                for k3 in ks:
                    m_val, _, _, _, _ = fm_smeared_block([k0, k1, k2, k3], r)
                    if m_val < min_bz:
                        min_bz = m_val; worst_k = (k0, k1, k2, k3)
    print(f"  Global 4D BZ min_ev(H_phys^{{avg}}) at r={r:5.1f}: {min_bz:.6f} at k={np.round(worst_k, 2)}")

# Compute real-space decay J_eff^{avg}(r) on 8^4 coarse lattice at r = 4.0 and r = 100.0!
print("\n=== PART B: Exact Real-Space Coarse Effective Hessian J_eff^{avg}(r) at r=4.0 (Balaban) vs Thin-Line ===")
N_fft = 8
ks8 = 2.0 * np.pi * np.arange(N_fft) / N_fft
H_eff_k = np.zeros((N_fft, N_fft, N_fft, N_fft, 4, 4), dtype=np.complex128)
for i0 in range(N_fft):
    guard()
    for i1 in range(N_fft):
        for i2 in range(N_fft):
            for i3 in range(N_fft):
                kc = [ks8[i0], ks8[i1], ks8[i2], ks8[i3]]
                _, _, _, _, He = fm_smeared_block(kc, 4.0)
                H_eff_k[i0, i1, i2, i3] = He
J_eff = np.fft.ifftn(H_eff_k, axes=(0, 1, 2, 3)).real
print(f"  Balaban smeared (r=4.0) vs Bare (6.0 / -1.0) vs Thin-line (2.12 / -0.208):")
print(f"    r=(0,0,0,0) [self]:     J_eff^{{avg}} = {J_eff[0,0,0,0,0,0]:+.6f}  (bare=+6.000, thin=+2.123)")
print(f"    r=(0,1,0,0) [1-plaq]:   J_eff^{{avg}} = {J_eff[0,1,0,0,0,0]:+.6f}  (bare=-1.000, thin=-0.208)")
print(f"    r=(0,2,0,0) [2-dist]:   J_eff^{{avg}} = {J_eff[0,2,0,0,0,0]:+.6f}")
print(f"    r=(0,1,1,0) [diag 2]:   J_eff^{{avg}} = {J_eff[0,1,1,0,0,0]:+.6f}")
print(f"    r=(1,0,0,0) [longit]:   J_eff^{{avg}} = {J_eff[1,0,0,0,0,0]:+.6f}")

by_d = {}
for i0 in range(N_fft):
    for i1 in range(N_fft):
        for i2 in range(N_fft):
            for i3 in range(N_fft):
                r = [min(i, N_fft - i) for i in (i0, i1, i2, i3)]
                d = sum(r)
                val = float(np.max(np.abs(J_eff[i0, i1, i2, i3])))
                by_d[d] = max(by_d.get(d, 0.0), val)
print("  Max |J_eff^{avg}(r)| by L1 coarse distance d (r=4.0):")
for d in sorted(by_d.keys())[:7]:
    print(f"    d={d}: max|J_eff^{{avg}}| = {by_d[d]:.6e}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
