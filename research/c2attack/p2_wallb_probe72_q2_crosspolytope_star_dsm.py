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
print("HARD WALL B PROBE 72: EXACT 4D Q_2 = [0,2]^4 INTERIOR 8-SPIN CROSS-POLYTOPE (K_{2,2,2,2}, 24 PLAQUETTES!)")
print("                      DOBRUSHIN-SHLOSMAN BLOCK CONTRACTION ON 4D PROCA, FREE MAXWELL, AND 4D Z_2!")
print("=" * 116)

# --------------------------------------------------------------------------------------
# GEOMETRY OF Q_2 = [0, 2]^4 INTERIOR (EXACT 4D!):
# Center vertex: v_0 = (1, 1, 1, 1).
# 8 interior links: a in {0..7}, corresponding to 8 directions:
#   0: +e0, 1: -e0, 2: +e1, 3: -e1, 4: +e2, 5: -e2, 6: +e3, 7: -e3.
# Two links a, b form an interior plaquette iff they are NOT opposite (a // 2 != b // 2)!
# Count: 8 * 6 / 2 = 24 interior plaquettes!
# Each interior plaquette (a, b) consists of:
#   - 2 interior links (U_a, U_b) meeting at v_0
#   - 2 boundary links on partial(Q_2): (v_0 + dir_a, dir_b) and (v_0 + dir_b, dir_a)
#   Notice how MANY interior plaquettes share a given boundary link e_bdy = (v_0 + dir_a, dir_b)!
#   ONLY **ONE** interior plaquette of Q_2!!
#   WAIT A SECOND!! CHECK THAT!!
#   Boundary link (v_0 + e0, +e1) goes from (2, 1, 1, 1) to (2, 2, 1, 1).
#   Which interior plaquette of Q_2 contains it? ONLY the plaquette (+e0, +e1) = (a=0, b=2)!!
#   There are 24 * 2 = 48 DISTINCT boundary links around the 24 interior plaquettes!!
#   Each of the 48 boundary links touches EXACTLY ONE interior plaquette of Q_2!
#   Wait: on the FULL 4D lattice Z^4, when we shift Q_2 to EVERY vertex v in Z^4 (overlapping 8-link vertex stars S(v)!):
#     - Updating S(v) = the 8 links incident to vertex v updates ALL 8 links at v simultaneously (conditioned on the 48 boundary links)!
#     - How many OTHER vertices v' have an interior link that acts as a boundary link of S(v)?!
#       Each of the 48 boundary links e_bdy = (v + dir_a, dir_b) has endpoints:
#         w_1 = v + dir_a (distance 1 from v, 8 such neighbors) and w_2 = v + dir_a + dir_b (distance sqrt(2), 24 such neighbors)!
#     - In a **2-COLOR (EVEN-ODD) CHECKERBOARD** of vertices in Z^4:
#       Every link e in Z^4 connects ONE EVEN vertex to ONE ODD vertex!
#       Therefore, the 8-link stars {S(v) : v in Even(Z^4)} **PARTITION ALL LINKS OF Z^4**!!
#       AND the 48 boundary links of S(v) (for v in Even) ALL belong to **ODD** vertices? NO! Every link has 1 even endpoint and 1 odd endpoint!
#       So every boundary link (v + dir_a, dir_b) connects (v + dir_a) [ODD] to (v + dir_a + dir_b) [EVEN] —
#       so it belongs to the neighboring EVEN star S(v + dir_a + dir_b) (24 neighboring even stars, 2 links each = 48 boundary links)!!
#   HOLD EVERYTHING!! STOP AND CHECK THIS 2-LINE DOBRUSHIN CRITERION FOR THE PARTITION {S(v) : v in Even(Z^4)}!!
#     Let d(U, U~) = sum_{v in Even} d_{star}(U_{S(v)}, U~_{S(v)}) be the sum of **GAUGE-INVARIANT** star distances
#     (modding out gauge at the center vertex v of each even star S(v)!!)!
#     Wait: if we perturb ONE link inside ONE neighboring even star S(v'), it touches AT MOST 2 interior plaquettes of S(v)
#     (Wait: a single link e in Z^4 belongs to 6 plaquettes in 4D: 0 inside its own star? No: a link e = (v', w) belongs to 6 plaquettes;
#      each of those 6 plaquettes has 2 OTHER vertices, one of which is another EVEN vertex v != v'!
#      So changing ONE link e = (v', w) affects **6** OTHER even stars S(v), touching **1** interior plaquette in each of those 6 stars!)
#     WAIT A SECOND!! CHECK THAT!!
#     Let e = ((0,0,0,0), (1,0,0,0)) be an x-link belonging to even star S(0,0,0,0).
#     The 6 plaquettes containing e are in directions +-y, +-z, +-t.
#     Take the (+y) plaquette: vertices (0,0,0,0), (1,0,0,0), (1,1,0,0), (0,1,0,0).
#     The vertex (1,1,0,0) is EVEN! And the link e = ((0,0,0,0),(1,0,0,0)) is ONE of the 48 boundary links of S(1,1,0,0)!
#     So changing ONE link e of S(v') enters **6** neighboring even stars S(v) (one interior plaquette in each of the 6 stars!!)!
#     THEREFORE, the **EXACT 4D EVEN-STAR DOBRUSHIN CONSTANT** is:
#       C_{star} = 6 * sup_{B, (a,b)} W_1( mu_{S(v)}(. | B), mu_{S(v)}(. | B^{(a,b)}) ) / d(B_{ab}, B~_{ab})!!
#     WAIT A SECOND!! CHECK **4D FREE MAXWELL** AND **4D PROCA** FOR THIS EXACT 8-SPIN STAR SYSTEM RIGHT NOW!!
# --------------------------------------------------------------------------------------

pairs_24 = [(a, b) for a in range(8) for b in range(a + 1, 8) if (a // 2) != (b // 2)]
assert len(pairs_24) == 24

# PART 72A: EXACT 4D PROCA & FREE MAXWELL CHECK OF 8-SPIN EVEN-STAR DOBRUSHIN CONSTANT!
# In 4D Proca (mass m >= 0) on the 8 interior links A_0..A_7 (with gauge-fixing / mass m^2):
#   Action of the 8 interior links A_0..A_7 given boundary corners B_{ab}:
#     S(A) = (1/2) sum_{(a,b) in pairs_24} (A_a - A_b - B_{ab})^2 + (m^2 / 2) sum_{a=0}^7 A_a^2
#   Wait: check the sign of A_a and A_b!
#   If A_a points OUTWARD from v_0 along dir_a, then plaquette (a, b) has holonomy A_a + B_{a->b} - B_{b->a} - A_b = (A_a - A_b) + B_{ab}!
#   So the exact 8x8 Hessian H_8 of S(A) is:
#     H_8[a, a] = 6 + m^2
#     H_8[a, b] = -1  if (a, b) in pairs_24  (i.e. a // 2 != b // 2)
#     H_8[a, b] =  0  if a // 2 == b // 2 (opposite links!)
#   Check eigenvalues of H_8 at m = 0:
#     - Constant vector (1,1,1,1,1,1,1,1) = PURE GAUGE AT v_0!! -> eigenvalue = 6 - 6 = 0!!
#     - Opposite-pair vectors (+1,-1, 0,0, 0,0, 0,0) (4 vectors) -> eigenvalue = 6 - 0 = 6!!
#     - Transverse inter-axis vectors (+1,+1, -1,-1, 0,0, 0,0) (3 vectors) -> eigenvalue = 6 + 2 = 8!!
#   NOW PERTURB ONE BOUNDARY CORNER B_{0, 2} -> B_{0, 2} + eps!
#   That shifts the linear forcing vector by f = eps * (-e_0 + e_2) (orthogonal to pure gauge (1,...,1)!!)!
#   Solve H_8 * dA = f -> what is the EXACT displacement dA?!
#   Check! (-e_0 + e_2) = (1/2)[(-e_0 + e_1) + (e_2 - e_3)] + (1/2)[(-e_0 - e_1) + (e_2 + e_3)]
#     First part has eig (6 + m^2), second part has eig (8 + m^2)!
#   Compute the EXACT sum of |dA_a| (and gauge-invariant quotient l1 norm min_c sum |dA_a - c|) times 6 (the 6 stars affected by 1 link)!!
print("\n[PART 72A] EXACT 4D PROCA & FREE MAXWELL CHECK OF 8-LINK EVEN-STAR (Q_2 INTERIOR) DOBRUSHIN CONSTANT:")
H8_base = np.zeros((8, 8))
for a in range(8):
    H8_base[a, a] = 6.0
for (a, b) in pairs_24:
    H8_base[a, b] = -1.0
    H8_base[b, a] = -1.0
f02 = np.zeros(8); f02[0] = -1.0; f02[2] = +1.0

print(f"  {'m':>5s} | {'||dA||_1':>9s} {'6*||dA||_1':>10s} | {'||dA||_2':>9s} {'||dA||_quot':>11s} | {'sum|d(A_a-A_b)|/4':>17s}")
print("  " + "-" * 74)
for m in [0.00, 0.20, 0.50, 0.95, 1.50, 2.50]:
    H8 = H8_base + (m**2) * np.eye(8)
    # Use pseudoinverse at m = 0 (since f02 is orthogonal to constant pure-gauge mode!)
    if m == 0.0:
        dA = np.linalg.pinv(H8) @ f02
    else:
        dA = np.linalg.solve(H8, f02)
    l1 = float(np.sum(np.abs(dA)))
    l2 = float(np.linalg.norm(dA))
    # Quotient l1 distance = sum |dA_a - median(dA)|
    l1_q = float(np.sum(np.abs(dA - np.median(dA))))
    # Plaquette-change norm: sum_{(a,b) in 24} |dA_a - dA_b|
    p_chg = sum(abs(dA[a] - dA[b]) for (a, b) in pairs_24)
    print(f"  {m:5.2f} | {l1:9.5f} {6.0*l1:10.5f} | {l2:9.5f} {l1_q:11.5f} | {p_chg/4.0:17.5f}")

# --------------------------------------------------------------------------------------
# PART 72B: EXACT 128-STATE 4D Z_2 Q_2 INTERIOR (8-SPIN CROSS-POLYTOPE K_{2,2,2,2})!
# Fix gauge s_0 = +1 -> 7 spins s_1..s_7 in {+-1} -> ONLY 128 STATES!
# Compute:
#   1) Exact 7-spin spectral gap gamma_{Q2_int}(b) at aligned B=+1 AND frustrated B=-1!
#   2) Exact Dobrushin sensitivity 6 * W_1(mu(B), mu(B^{flip})) (in quotient Hamming distance = min(H(s,s'), 8-H(s,s'))!)
#      at b = 0.20, 0.30, 0.4407 (4D Z_2 critical point!), 0.5410 (SU(2)@2.40)!
# --------------------------------------------------------------------------------------
print("\n[PART 72B] EXACT 128-STATE 4D Z_2 Q_2 INTERIOR (8-SPIN CROSS-POLYTOPE) DOBRUSHIN & GAP CHECK:")
N7 = 128
idx7 = np.arange(N7, dtype=np.int32)
# s_0 = +1, s_1..s_7 from bits 0..6
S8 = np.ones((8, N7), dtype=np.float64)
for a in range(1, 8):
    S8[a] = np.where((idx7 >> (a - 1)) & 1, -1.0, 1.0)

# Pair products for the 24 plaquettes: shape (24, 128)
P24 = np.array([S8[a] * S8[b] for (a, b) in pairs_24])

def eval_q2_z2_star(b, B_vec):
    # Energy = b * sum_{k=0}^{23} B_vec[k] * P24[k]
    E = b * (B_vec @ P24)
    E -= np.max(E)
    w = np.exp(E); w /= np.sum(w)
    # Flip 1 boundary plaquette k = 0 (pair (0, 2)): B_flip[0] = -B_vec[0]
    B_fl = B_vec.copy(); B_fl[0] = -B_fl[0]
    Ef = b * (B_fl @ P24)
    Ef -= np.max(Ef)
    wf = np.exp(Ef); wf /= np.sum(wf)
    # Exact TV distance between w and wf:
    tv = 0.5 * float(np.sum(np.abs(w - wf)))
    # Lower bound on quotient W_1 from marginal spin-pair correlations |E[s_a s_b] - E_f[s_a s_b]| / 2:
    # Actually compute EXACT quotient Hamming W_1 upper bound via TV * diam (crude) AND exact 1-link sum |E[s_a] - E_f[s_a]|/2!
    # Wait: even better, compute EXACT marginal link-change sum_{a=1}^7 |E[s_a] - E_f[s_a]| / 2 (since s_0=+1 fixed!)
    m_diff = float(np.sum(np.abs((S8 @ w) - (S8 @ wf)))) / 2.0
    # Also exact Glauber gap of the 7 spins (single-spin flips):
    sw = np.sqrt(w)
    H_g = np.zeros((N7, N7))
    for a in range(7):
        fl = idx7 ^ (1 << a)
        a_e = w[fl] / (w + w[fl])
        b_e = (sw * sw[fl]) / (w + w[fl])
        H_g[idx7, idx7] += a_e
        H_g[idx7, fl] -= b_e
    ev = eigh(H_g, eigvals_only=True)
    return float(ev[1]), tv, m_diff

print(f"  {'b_Z2':>6s} {'u':>6s} | {'B=+1 gap':>9s} {'6*m_diff':>9s} {'6*TV':>8s} | {'B=-1 gap':>9s} {'6*m_diff(-1)':>12s} {'6*TV(-1)':>9s}")
print("  " + "-" * 86)
for b in [0.15, 0.20, 0.25, 0.30, 0.35, 0.4407, 0.5410]:
    guard()
    g_p, tv_p, md_p = eval_q2_z2_star(b, np.ones(24))
    g_m, tv_m, md_m = eval_q2_z2_star(b, -np.ones(24))
    print(f"  {b:6.4f} {math.tanh(b):6.4f} | {g_p:9.5f} {6*md_p:9.5f} {6*tv_p:8.5f} | {g_m:9.5f} {6*md_m:12.5f} {6*tv_m:9.5f}")

print("\nPROBE 72 DONE in %.2fs" % (time.time() - t0))
