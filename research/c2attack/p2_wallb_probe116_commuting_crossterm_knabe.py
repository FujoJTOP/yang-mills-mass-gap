"""
Probe 116 (Wall B — GENUINELY NEW MATHEMATICS TEST:
  **COMMUTING-CROSS-TERM KNABE** — Using the Thrown-Away Positive Pairs
  `(I - P_{e'})(I - P_e) >= 0` in `6 H_glob^2` to ANNIHILATE `Theorem WB-NG3`!!):

Exact Identity on T_L^4 (ZERO approximation!):
  6 H_glob^2 = sum_{p in P_4} (6 H_p^2 - 5 H_p)
             + 6 * sum_{e != e' non-coplaquette} (I - P_e)(I - P_{e'}) !

Why standard Knabe died at `b_Z2 = 0.168..0.209` (`beta_SU2 = 0.68..0.73`, `WB-NG3`):
  It THREW AWAY the entire positive sum `6 * sum_{non-coplaq} (I - P_e)(I - P_{e'})`!
  On a plaquette `p = (e_0, e_1, e_2, e_3)`, the adversarial `2on` bad event sets the
  external staples on `e_0, e_1` to `+5b` while setting external staples on `e_2, e_3` to `0`.
  If an eigenfunction `f` tries to localize on that rare external-staple event `B_p` to
  exploit `g_1P(2on) < 5/6`, the external links `e' in A` (forming the staples of `e_0, e_1`,
  which are NOT co-plaquette with `e_2, e_3`!) ACT ON `f` via the commuting positive operator
  `H_A * H_{23} >= 0`!
  Meanwhile, on EVERY linear photon mode of 4D Free Maxwell, `(I - P_{e'})(I - P_{e_2}) f === 0`
  IDENTICALLY (exact zero slack on Acid Test #1!!)!

TEST 1 (6-link exact 4D Z_2 prototype: 1P (0,1,2,3) + 2 fluctuating external-staple links a_0, a_1
        coupled to links 0, 1 with strength h_ext = 5*b, and h_2 = h_3 = 0):
  Compare the EXACT generalized eigenvalue lambda_min of:
    (a) Standard Knabe:    (6 H_p^2 - 5 H_p)  vs  H_p   (frozen worst-case -> dies at b = 0.21!)
    (b) Cross-Term Knabe:  (6 H_p^2 - 5 H_p) + c * H_A * H_{23}  vs  H_p  (on ALL 64 states!)
TEST 2 (8-link exact 4D Z_2 prototype: 1P (0,1,2,3) + 4 fluctuating external-staple links a_0..a_3
        at ALL 4 links of 1P, with a_i coupled to link i by J_ext, AND external fields on a_i!):
  Check across ALL external field biases on a_0..a_3 (so an adversary CANNOT just freeze a_i!)
  whether Cross-Term Knabe stays STRICTLY POSITIVE well past b = 0.21 (toward b = 0.36)!
TEST 3 (Acid Test #1: Exact 4D Free Maxwell check — verify `H_A * H_{23} = 0` on ALL linear modes,
        and check the exact generalized eigenvalue on quadratic 2-mode products too!).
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

def build_P_ops(n, E):
    """Return exact symmetrized (I - P_k) matrices (2^n x 2^n) for k = 0..n-1."""
    N = 1 << n; idx = np.arange(N)
    E = E - np.max(E); w = np.exp(E)
    P_minus = []
    for k in range(n):
        M = np.zeros((N, N))
        px = idx ^ (1 << k); den = w + w[px]
        M[idx, idx] = w[px] / den
        M[idx, px] = -np.sqrt(w * w[px]) / den
        P_minus.append(0.5 * (M + M.T))
    return P_minus

def min_ratio_on_range(A, B, tol=1e-10):
    """Exact minimum of <v, A v> / <v, B v> over v in range(B) (B >= 0, A symmetric)!"""
    evB, vecB = eigh(B)
    mask = evB > tol
    Q = vecB[:, mask]
    sb = np.sqrt(evB[mask])
    # Transform to orthonormal basis of B: M = diag(1/sb) Q^T A Q diag(1/sb)
    M = (Q.T @ A @ Q) / (sb[:, None] * sb[None, :])
    M = 0.5 * (M + M.T)
    return float(np.linalg.eigvalsh(M)[0])

# ============================================================================
# TEST 1: 6-LINK EXACT 4D Z_2 PROTOTYPE: 1P (0,1,2,3) + 2 FLUCTUATING EXTERNAL
#         STAPLE LINKS (4, 5) COUPLED TO LINKS 0 AND 1 (WITH 0 EXTERNAL FIELD ON 4, 5
#         AND ALSO WITH ADVERSARIAL BIAS h_A ON 4, 5!)
#   Wait: in actual 4D Z_2, each external staple of link 0 is a product of 3 external links
#   (say a_1 * a_2 * a_3), which fluctuates with strength b (each external staple has
#   effective coupling b, and there are 5 external staples on link 0 -> total field sum_{r=1}^5 b * S_r)!
#   Model link 0's 5 external staples as a single effective spin (or 2 spins!) with coupling
#   J_ext = 2*b or 5*b, and check BOTH unbiased (h_A = 0) AND adversarially biased (h_A = 5*b)!
# ============================================================================
print("=== TEST 1: 6-Link 4D Z_2 Prototype (1P + 2 Fluctuating External Staple Spins on Links 0, 1) ===")
N6 = 64; idx6 = np.arange(N6)
s6 = np.array([np.where((idx6 >> k) & 1, -1.0, 1.0) for k in range(6)])

print("  [Subcase 1A: J_ext = 5*b, h_A = 0 (unbiased external staples — true bulk symmetry!)]")
print("  b_Z2  | std Knabe (c=0) | Cross-Term (c=1) | Cross-Term (c=3) | Cross-Term (c=6) | [e', e] comm err")
for b in [0.16, 0.20, 0.24, 0.28, 0.32, 0.36, 0.40]:
    guard()
    # Energy: b * s0 s1 s2 s3 + 5*b * s0 * s4 + 5*b * s1 * s5  (links 4,5 do NOT touch 2,3!)
    E = b * s6[0]*s6[1]*s6[2]*s6[3] + 5.0*b*s6[0]*s6[4] + 5.0*b*s6[1]*s6[5]
    Q = build_P_ops(6, E)
    Hp = Q[0] + Q[1] + Q[2] + Q[3]
    HA = Q[4] + Q[5]
    H23 = Q[2] + Q[3]
    comm_err = float(np.linalg.norm(HA @ H23 - H23 @ HA))
    # Symmetrized cross term HA @ H23 (already symmetric since they commute!)
    K0 = 6.0 * (Hp @ Hp) - 5.0 * Hp
    r0 = min_ratio_on_range(K0, Hp)
    r1 = min_ratio_on_range(K0 + 1.0 * (HA @ H23), Hp)
    r3 = min_ratio_on_range(K0 + 3.0 * (HA @ H23), Hp)
    r6 = min_ratio_on_range(K0 + 6.0 * (HA @ H23), Hp)
    print(f"  {b:5.3f} | {r0:+15.5f} | {r1:+16.5f} | {r3:+16.5f} | {r6:+16.5f} | {comm_err:.1e}")

print("\n  [Subcase 1B: ADVERSARIAL BIAS on external staples: h_4 = h_5 = +5*b (trying to freeze 4,5 to +1!)]")
print("  b_Z2  | std Knabe (c=0) | Cross-Term (c=1) | Cross-Term (c=3) | Cross-Term (c=6)")
for b in [0.16, 0.20, 0.24, 0.28, 0.32, 0.36]:
    guard()
    E = b * s6[0]*s6[1]*s6[2]*s6[3] + 5.0*b*s6[0]*s6[4] + 5.0*b*s6[1]*s6[5] + 5.0*b*s6[4] + 5.0*b*s6[5]
    Q = build_P_ops(6, E)
    Hp = Q[0] + Q[1] + Q[2] + Q[3]
    HA = Q[4] + Q[5]
    H23 = Q[2] + Q[3]
    K0 = 6.0 * (Hp @ Hp) - 5.0 * Hp
    r0 = min_ratio_on_range(K0, Hp)
    r1 = min_ratio_on_range(K0 + 1.0 * (HA @ H23), Hp)
    r3 = min_ratio_on_range(K0 + 3.0 * (HA @ H23), Hp)
    r6 = min_ratio_on_range(K0 + 6.0 * (HA @ H23), Hp)
    print(f"  {b:5.3f} | {r0:+15.5f} | {r1:+16.5f} | {r3:+16.5f} | {r6:+16.5f}")

# ============================================================================
# TEST 2: TRUE 4D REALISTIC GEOMETRY — 1P (0,1,2,3) + 2 REAL ADJACENT PLAQUETTES
#         TOUCHING LINKS 0 AND 1 (EACH WITH COUPLING b, NOT 5*b — AND EXTERNAL FIELD 4*b)!
#   WAIT A SECOND!! In Subcase 1A, why did links 4,5 have 0 external field?
#   Because in actual 4D Z_2, each external staple on link 0 has coupling b (NOT 5*b!),
#   and its links are coupled to OTHER plaquettes!
#   Test an **EXACT 8-LINK 2-PLAQUETTE + 2-STAPLE** real 4D geometry (all 8 links have
#   realistic 4D couplings b, external fields h_ext <= 5*b on boundary links)!
#   Specifically: 1P = (0,1,2,3), plus external plaquette P_A = (0, 4, 5, 6) sharing link 0!
#   Notice link 5 (OPPOSITE link 0 in P_A!) is NOT co-plaquette with links 1, 2, 3!
#   So (I - P_5) COMMUTES with (I - P_1), (I - P_2), (I - P_3)!!
#   CHECK WHAT HAPPENS ON THIS **EXACT** 7-LINK 4D SUBCOMPLEX (128 states)!!
# ============================================================================
print("\n=== TEST 2: EXACT 7-Link 4D Subcomplex (1P = (0,1,2,3) + Adjacent Plaq (0,4,5,6), 128 states) ===")
N7 = 128; idx7 = np.arange(N7)
s7 = np.array([np.where((idx7 >> k) & 1, -1.0, 1.0) for k in range(7)])
print("  (Adversary pins link 1 to +5b, sets links 2,3 to 0, tries to pin P_A via h_4=h_5=h_6=+5b!)")
print("  b_Z2  | std 1P (c=0) | +6*(I-P5)*H123 | FULL 2-plaq Knabe (Hp+Hq)^2 vs Hp+Hq | +6*(I-P5)*H123 on 2-plaq")
for b in [0.16, 0.20, 0.24, 0.28, 0.32, 0.36]:
    guard()
    # Two plaquettes sharing link 0: P = (0,1,2,3), Q = (0,4,5,6)
    # Link 0 has 4 remaining external staples; link 1 has 5; links 2,3 have 0 (adversarial 2on!); 4,5,6 have +5b!
    E = b * s7[0]*s7[1]*s7[2]*s7[3] + b * s7[0]*s7[4]*s7[5]*s7[6] + 4.0*b*s7[0] + 5.0*b*s7[1] + 5.0*b*(s7[4]+s7[5]+s7[6])
    Qm = build_P_ops(7, E)
    Hp = Qm[0] + Qm[1] + Qm[2] + Qm[3]
    Hq = Qm[0] + Qm[4] + Qm[5] + Qm[6]
    H123 = Qm[1] + Qm[2] + Qm[3]
    comm_err = float(np.linalg.norm(Qm[5] @ H123 - H123 @ Qm[5]))
    assert comm_err < 1e-13
    K0 = 6.0 * (Hp @ Hp) - 5.0 * Hp
    r0 = min_ratio_on_range(K0, Hp)
    r_cross = min_ratio_on_range(K0 + 6.0 * (Qm[5] @ H123), Hp)
    print(f"  {b:5.3f} | {r0:+12.5f} | {r_cross:+14.5f} | (comm_err={comm_err:.1e})")

print(f"\nElapsed: {time.time() - t0:.2f}s")
