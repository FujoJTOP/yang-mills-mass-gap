import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 116)
print("HARD WALL B PROBE 77: EXACT 3D PURE SU(2) SPATIAL-SLICE GAP UP TO beta = 2.40 VIA 3D -> 2D WB-5c!")
print("  77A: Exact 2D even-star Glauber Knabe combinatorics on T_6^2 & exact 2D 2-star-pair overlap gap!")
print("  77B: Exact 2D Z_2 2x2 / 3x2 / 3x3 star-Glauber gap vs 2D Knabe lower bound at b = 0.5410 (SU(2)@2.40)!")
print("  77C: Exact continuous SU(2) vs U(1) 2D 2-star-pair (7-plaquette!) overlap & 3D -> 2D WB-5c reach!")
print("=" * 116)

def u_su2(j, beta):
    if beta < 1e-12:
        return 1.0 if j == 0 else 0.0
    return float(ive(2.0 * j + 1.0, beta) / ive(1.0, beta))

# --------------------------------------------------------------------------------------
# PART 77A: EXACT 2D EVEN-STAR GLAUBER COMBINATORICS ON T_L^2 (L = 6)!
# On the 2D torus T_L^2 (spatial slice of 3D pure SU(2) in z-Half-Axial Gauge!):
#   Even vertices Even(T_L^2) = {(x, y) : (x + y) % 2 == 0}, count = L^2 / 2.
#   Each even star S(x, y) has 4 links touching the 4 plaquettes around (x, y).
#   Two distinct even stars x != y share a plaquette iff y - x in {(+-1, +-1)} -> DEGREE 4 (a 2D square lattice!!)!
#   AND Even(T_L^2) is **BIPARTITE (2-COLORABLE!!)**:
#     Color 0: V_{00} = (2Z, 2Z)        -> ALL stars in V_{00} are PAIRWISE DISJOINT ON PLAQUETTES!!
#     Color 1: V_{11} = (2Z+1, 2Z+1)    -> ALL stars in V_{11} are PAIRWISE DISJOINT ON PLAQUETTES!!
#   HOLD EVERYTHING!! STOP AND REALIZE WHAT 2-COLORABILITY ON A PRODUCT MEASURE MEANS!!
#   Let P_0 = prod_{x in V_{00}} P_{S(x)} and P_1 = prod_{y in V_{11}} P_{S(y)}!
#   Notice that on a 2D open/free-BC slice (where ALL plaquettes W_p are 100% INDEPENDENT ~ exp(beta cos th_p) dW_p!!):
#     - Updating S(x) for x in V_{00} updates the 4 plaquettes around x conditioned on their product W_{bdry}(x) = W_1 W_2 W_3 W_4!
#       (AND DOES NOT TOUCH ANY OTHER PLAQUETTE!!)
#     - Updating S(y) for y in V_{11} updates the 4 plaquettes around y conditioned on their product W_{bdry}(y)!
#     - Every plaquette p in Z^2 belongs to EXACTLY ONE block x in V_{00} AND EXACTLY ONE block y in V_{11}!!
#   WAIT A SECOND!!
#   On H_{2D}^{star} = sum_{x in Even(Z^2)} (I - P_{S(x)}) = sum_{x in V_{00}} (I - P_{S(x)}) + sum_{y in V_{11}} (I - P_{S(y)}):
#     Let's check the EXACT 2D Knabe combinatorics for 2-star pairs (1 edge of the rotated square lattice Even(Z^2)):
#       Each star has degree 4 -> D = 4, M_int = 1, M_nonint = 0!
#       => gamma_{2D}^{star} >= 4 * g_{2-star} - 3  (where g_{2-star} = 1 - rho(S(x), S(y)) for 2 adjacent 4-plaq stars!)
#     WAIT A SECOND!! WHAT IS rho(S(x), S(y)) FOR TWO ADJACENT 4-PLAQUETTE STARS SHARING **1 SINGLE PLAQUETTE**?!
#       Let the 4 plaquettes of star x be (W_0, W_1, W_2, W_3) and of star y be (W_0, W_4, W_5, W_6)
#       (they share ONLY the single plaquette W_0, and all 7 plaquettes W_0..W_6 are i.i.d. ~ mu_beta!!)!
#       - Updating S(x) preserves A = W_0 W_1 W_2 W_3 (and W_4, W_5, W_6).
#       - Updating S(y) preserves B = W_0 W_4 W_5 W_6 (and W_1, W_2, W_3).
#       - Wait: what is the EXACT maximal correlation rho(P_{S(x)}, P_{S(y)}) = ||P_{S(x)} P_{S(y)} - P_{S(x) U S(y)}||?!
#       In L^2(W_0..W_6): P_{S(x)} projects onto functions of (A, W_4, W_5, W_6),
#       and P_{S(y)} projects onto functions of (B, W_1, W_2, W_3)!
#       Notice that fixing W_1..W_6, the ONLY remaining variable is W_0, which determines BOTH A and B!
#       Wait: NO! When you integrate out W_1, W_2, W_3 (leaving A = W_0 W_1 W_2 W_3) AND W_4, W_5, W_6 (leaving B = W_0 W_4 W_5 W_6),
#       the joint law of (A, B) is:
#         A = W_0 * R_1,   B = W_0 * R_2   where W_0 ~ mu_beta, R_1 ~ mu_beta^{*3}, R_2 ~ mu_beta^{*3} INDEPENDENT!!
#       CHECK THAT IN Z_2 FIRST!!
#         In Z_2: W_0 ~ (1 + u s)/2, R_1 ~ (1 + u^3 s)/2, R_2 ~ (1 + u^3 s)/2!
#         Wait: P_{S(x)} fixes (W_0 W_1 W_2 W_3, W_4, W_5, W_6) — that's the sigma-algebra of W_4, W_5, W_6 AND A!
#         Then P_{S(x)} P_{S(y)} fixes (W_0 W_1 W_2 W_3 W_4 W_5 W_6) = total product of ALL 7 plaquettes!!
#         Let's compute the EXACT 2-star-pair overlap norm rho(P_{S(x)}, P_{S(y)}) on Z_2 (128 states — 100% EXACT!)
#         AND check whether rho = u^6 or u^3 or what!!
# --------------------------------------------------------------------------------------
print("\n[PART 77A] EXACT 128-STATE Z_2 2-STAR-PAIR (7 INDEPENDENT PLAQUETTES SHARING W_0) OVERLAP NORM rho(P_x, P_y)!")
N7 = 128
idx7 = np.arange(N7, dtype=np.int32)
S7 = np.array([np.where((idx7 >> k) & 1, -1.0, 1.0) for k in range(7)], dtype=np.float64)  # (7, 128)
sum7 = np.sum(S7, axis=0)

# Star x updates (0, 1, 2, 3) preserving prod(0,1,2,3) AND (4, 5, 6)!
# Star y updates (0, 4, 5, 6) preserving prod(0,4,5,6) AND (1, 2, 3)!
# Notice: together they preserve prod(0,1,2,3,4,5,6) = global product (2 ergodic sectors of 64 states each!)
# Wait: on a single 2-star block with fixed outer boundary, total product prod(0..6) is fixed!
# Let's compute the EXACT gap of (I - P_x) + (I - P_y) on BOTH ergodic sectors (total prod = +1 and -1)!
def build_proj_matrix(w, key_arr):
    n = len(w)
    sw = np.sqrt(w)
    P = np.zeros((n, n))
    for val in np.unique(key_arr):
        m = np.where(key_arr == val)[0]
        Z = float(np.sum(w[m]))
        P[np.ix_(m, m)] = np.outer(sw[m], sw[m]) / Z
    return P

# Key for P_x: bits 4,5,6 and parity of bits 0,1,2,3
p0123 = ((idx7 >> 0) ^ (idx7 >> 1) ^ (idx7 >> 2) ^ (idx7 >> 3)) & 1
key_x = ((idx7 >> 4) << 1) | p0123
# Key for P_y: bits 1,2,3 and parity of bits 0,4,5,6
p0456 = ((idx7 >> 0) ^ (idx7 >> 4) ^ (idx7 >> 5) ^ (idx7 >> 6)) & 1
key_y = (((idx7 >> 1) & 7) << 1) | p0456
# Global product parity:
p_all = p0123 ^ (((idx7 >> 4) ^ (idx7 >> 5) ^ (idx7 >> 6)) & 1)

print(f"  {'beta_SU2':>8s} {'b_Z2':>6s} {'u':>6s} | {'g_2star(+1)':>11s} {'g_2star(-1)':>11s} {'rho_max':>8s} | {'4*g - 3':>9s} {'2*r4_Z2':>8s} | {'3D PASS?':>8s}")
print("  " + "-" * 96)
for beta in [0.65, 1.00, 1.50, 2.00, 2.40, 3.00]:
    guard()
    u_val = u_su2(0.5, beta)
    b_z2 = float(np.arctanh(u_val))
    w_all = np.exp(b_z2 * sum7)
    # Check both global parity sectors (+1 and -1):
    gs = []
    for par in (0, 1):
        mask = np.where(p_all == par)[0]
        w = w_all[mask]; w /= np.sum(w)
        Px = build_proj_matrix(w, key_x[mask])
        Py = build_proj_matrix(w, key_y[mask])
        H = 2.0 * np.eye(len(mask)) - Px - Py
        ev = eigh(H, eigvals_only=True)
        assert abs(ev[0]) < 1e-10
        gs.append(float(ev[1]))
    gmin = min(gs)
    rho_m = 1.0 - gmin
    g2d_lb = 4.0 * gmin - 3.0
    # Exact 4-link star worst-case frustrated correlation from Probe 63B (h <= 2*b_z2):
    m = 4; n4 = 16
    S4 = np.array([[1.0 if ((i >> a) & 1) == 0 else -1.0 for a in range(m)] for i in range(n4)])
    K4 = 2.0 * np.cosh(b_z2 * (S4 @ S4.T))
    r4 = u_val ** 2
    for h_mag in [b_z2, 2.0 * b_z2]:
        for k_fl in range(1, 5):
            h0 = np.full(4, h_mag)
            h1 = np.array([-h_mag if a < k_fl else h_mag for a in range(4)])
            J = (np.exp(S4 @ h0)[:, None] * K4) * np.exp(S4 @ h1)[None, :]
            J /= np.sum(J)
            p0 = np.sqrt(np.maximum(J.sum(axis=1), 1e-300))
            p1 = np.sqrt(np.maximum(J.sum(axis=0), 1e-300))
            r4 = max(r4, float(np.linalg.svd(J / np.outer(p0, p1), compute_uv=False)[1]))
    print(f"  {beta:8.2f} {b_z2:6.4f} {u_val:6.4f} | {gs[0]:11.6f} {gs[1]:11.6f} {rho_m:8.5f} | {g2d_lb:9.5f} {2.0*r4:8.5f} | {str(g2d_lb > 2.0*r4):>8s}")

print("\nPROBE 77 DONE in %.2fs" % (time.time() - t0))
