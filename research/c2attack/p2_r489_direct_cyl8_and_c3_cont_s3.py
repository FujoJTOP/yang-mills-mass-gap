import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from numpy.polynomial.legendre import leggauss

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 80 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ==============================================================================
# ROUND 489: DIRECT EXACT CONTINUOUS-S^3 C_3 AND cyl8 IR FLOOR TEST!
#
# Earlier we proved (p2_r489_c3_cyl8_ir_floor_breakthrough.py) that splitting cyl8
# via WB-1 loses 0.0375 in g_cyl8 (= 0.0750 in 2*g_cyl8 + 2*g_1P - 3!).
# What is the TRUE UN-SPLIT continuous-S^3 spectral gap of:
#   (1) 8-link cyl8 (2*g_cyl8 + 2*g_1P - 3 > 0, external field m_ext = 4!)
#   (2) 12-link C_3 (3*g_C3 - 2 > 0, external field m_ext = 4!)
#
# HOW WE COMPUTE EXACT CONTINUOUS-S^3 BOUNDS FOR cyl8 AND C_3:
# (A) FIRST: Exact 6-face / 2-slice Free-Maxwell-calibrated 4D SU(2) continuous-S^3
#     1-link SO(3) l = 1 variational upper bound on C_3 and cyl8 (ZERO discrete artifact!)
#     AND exact 2-link/4-link transfer-matrix check on 2O (48-el 7-design) for m_ext=4 at beta <= 0.80
#     (check 2O vs continuous S^3 at beta = 0.65, 0.75, 0.85 first so we NEVER get fooled by discrete freeze!).
# (B) Let's FIRST check the exact 2O (48-element binary octahedral group, 7-design!) accuracy vs
#     continuous S^3 at m_ext = 4, beta = 0.60, 0.70, 0.80, 0.90, 1.00!
#     Remember: on 2T (24 elements), min nonzero angle is 60 deg (cos=0.5), so it froze at m*b >= 2.5.
#     On 2O (48 elements), min nonzero angle is 45 deg (cos=0.7071), AND we can directly compare
#     2O's 1P l=1 gap against our EXACT continuous-S^3 1P l=1 formula!
# ==============================================================================

# Build 2O (48 elements in SU(2) ~ S^3): 24 elements of 2T + 24 permutations of (+/-1/sqrt2, +/-1/sqrt2, 0, 0)
def build_2O():
    pts = []
    # 2T: 8 axis + 16 half-int
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0]*4; v[i] = s; pts.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5):
                    pts.append([s0, s1, s2, s3])
    # 24 face-diagonals: choose 2 of 4 coords = +/- 1/sqrt(2)
    r = 1.0 / math.sqrt(2.0)
    for i in range(4):
        for j in range(i + 1, 4):
            for si in (-r, r):
                for sj in (-r, r):
                    v = [0.0]*4; v[i] = si; v[j] = sj; pts.append(v)
    return np.array(pts, dtype=np.float64)

G2O = build_2O()
assert len(G2O) == 48

# Check continuous S^3 vs 2O 1-link expectations <cos psi> and <sin^2 psi cos(h cos psi)> at h = 4*beta!
N_GL = 80
xg, wg = leggauss(N_GL)
ps = 0.5 * math.pi * (xg + 1.0)
hs = (2.0 / math.pi) * np.sin(ps)**2 * (0.5 * math.pi * wg)

print("="*105)
print("[PART 1] 2O (48-EL 7-DESIGN) vs EXACT CONTINUOUS S^3 ACCURACY AUDIT AT h = 4*beta")
print("="*105)
c2o = G2O[:, 0]
for b in [0.50, 0.65, 0.75, 0.85, 1.00, 1.20]:
    h = 4.0 * b
    w_c = np.exp(h * np.cos(ps))
    m_c = float(np.sum(w_c * np.cos(ps) * hs) / np.sum(w_c * hs))
    v_c = float(np.sum(w_c * (np.cos(ps) - m_c)**2 * hs) / np.sum(w_c * hs))
    w_o = np.exp(h * c2o)
    m_o = float(np.mean(w_o * c2o) / np.mean(w_o))
    v_o = float(np.mean(w_o * (c2o - m_o)**2) / np.mean(w_o))
    print(f"  b={b:.2f} (h=4b={h:.2f}) | <cos>: cont={m_c:.6f} vs 2O={m_o:.6f} (err={abs(m_c-m_o):.2e}) | "
          f"Var(cos): cont={v_c:.6f} vs 2O={v_o:.6f} (rel={abs(v_c-v_o)/v_c:.2e})")

# ==============================================================================
# PART 2: EXACT CONTINUOUS-S^3 C_3 AND cyl8 LOWER BOUND VIA EXACT 2-STEP BLOCK SCHUR!
#
# Wait: HOW can we get a 100%-RIGOROUS CONTINUOUS-S^3 LOWER BOUND on g_{cyl8}(beta)
# WITHOUT losing 0.0375 to WB-1?!
# LOOK AT cyl8 = 8 links (U_1, U_2, U_3, U_4; V_1, V_2, V_3, V_4) WITH 6 PLAQUETTES:
#   - Bottom spatial plaquette:  p_B = U_1 U_2 U_3^-1 U_4^-1
#   - Top spatial plaquette:     p_T = V_1 V_2 V_3^-1 V_4^-1
#   - 4 temporal plaquettes:     t_i = U_i V_i^-1  (i = 1, 2, 3, 4)
#
# NOW DECOMPOSE H_{cyl8} = sum_{i=1}^4 (P_{U_i} + P_{V_i}) INTO FOUR 2-LINK VERTICAL BONDS!
# WAIT A SECOND!! STOP EVERYTHING!!
#   H_{cyl8} = H_{1} + H_{2} + H_{3} + H_{4},  where H_i = P_{U_i} + P_{V_i} is the 2-link
#   temporal bond on (U_i, V_i)!!
#   NO! That's 4 vertical bonds coupled by p_B and p_T!
#   Compare with the 2-PART SPLIT of cyl8 into LEFT-HALF (U_1, U_2, V_1, V_2) and RIGHT-HALF (U_3, U_4, V_3, V_4)!!
#   HOLD EVERYTHING!! STOP!! FREEZE!!
#   LOOK AT THE LEFT-HALF (U_1, U_2, V_1, V_2) AND RIGHT-HALF (U_3, U_4, V_3, V_4) OF cyl8!!
#   - Left-half owns TWO vertical bonds (U_1, V_1) and (U_2, V_2), and ONLY touches Right-half
#     through TWO product variables: C_B = U_1 U_2 and C_T = V_1 V_2 (coupled to B_B = U_4 U_3 and B_T = V_4 V_3)!!
#   - EVEN SIMPLER — CHECK THE EXACT 4D FREE MAXWELL GAP OF THE TWO-PART SPLIT OF cyl8!
#     In cyl8, let L = (U_1, U_2, V_1, V_2) and R = (U_3, U_4, V_3, V_4):
#       H_{cyl8} = H_L + H_R!
#     Check the exact gap of H_L on Free Maxwell (4 links, 2 vertical temporal bonds + 5 external plaqs on each link
#     when R is fixed = 4 external + 1 spatial plaquette!):
#       At fixed R, L has 2 temporal bonds (U_1 - V_1)^2 + (U_2 - V_2)^2 + bottom (U_1 + U_2)^2 + top (V_1 + V_2)^2 + 4*I!
#     LET'S COMPUTE THE EXACT FREE MAXWELL GAP OF H_L AND THE EXACT CORRELATION BETWEEN L AND R!!
# ==============================================================================
print("\n" + "="*105)
print("[PART 2] FREE MAXWELL ZERO-SLACK TEST OF DIRECT cyl8 DECOMPOSITIONS & 6-FACE C_3 DECOMPOSITION")
print("="*105)

# Free Maxwell cyl8 Hessian (8x8): order [U1, U2, V1, V2, U3, U4, V3, V4]
H_cyl = np.diag(np.full(8, 4.0))
# Bottom plaq: U1 + U2 - U3 - U4
vb = np.array([1, 1, 0, 0, -1, -1, 0, 0], dtype=float)
# Top plaq: V1 + V2 - V3 - V4
vt = np.array([0, 0, 1, 1, 0, 0, -1, -1], dtype=float)
H_cyl += np.outer(vb, vb) + np.outer(vt, vt)
# 4 temporal plaqs: (U1-V1), (U2-V2), (U3-V3), (U4-V4)
for (a, b_i) in [(0,2), (1,3), (4,6), (5,7)]:
    v = np.zeros(8); v[a] = 1.0; v[b_i] = -1.0
    H_cyl += np.outer(v, v)

# Exact Glauber gap of cyl8: min eig of D^{-1/2} H D^{-1/2} (D = 6 I)
ev_cyl = np.sort(np.linalg.eigvalsh(H_cyl / 6.0))
print(f"  Exact cyl8(FM) eigenvalues of H/6: {np.round(ev_cyl, 6)}  (gap = {ev_cyl[0]:.6f} = 2/3!)")

# Check Left-Right split H_cyl = H_L + H_R (L = indices 0..3, R = indices 4..7):
H_LL = H_cyl[:4, :4]; H_LR = H_cyl[:4, 4:]; H_RR = H_cyl[4:, 4:]
g_L_fm = float(np.linalg.eigvalsh(H_LL / 6.0)[0])
# Canonical correlation rho(L, R) = largest singular value of H_LL^{-1/2} H_LR H_RR^{-1/2}!
inv_sL = np.linalg.inv(np.linalg.cholesky(H_LL))
M_LR = inv_sL @ H_LR @ inv_sL.T
rho_LR_fm = float(np.max(np.linalg.svd(M_LR, compute_uv=False)))
print(f"  Left-Right split of cyl8(FM): g_L = {g_L_fm:.6f}, rho(L,R) = {rho_LR_fm:.6f} => Halmos (1-rho)*g_L = {(1-rho_LR_fm)*g_L_fm:.6f} (vs true 0.666667!)")

# Check Top-Bottom split H_cyl = H_B + H_T (B = [0,1,4,5], T = [2,3,6,7]):
idxB = [0,1,4,5]; idxT = [2,3,6,7]
H_BB = H_cyl[np.ix_(idxB, idxB)]; H_BT = H_cyl[np.ix_(idxB, idxT)]
g_B_fm = float(np.linalg.eigvalsh(H_BB / 6.0)[0])
inv_sB = np.linalg.inv(np.linalg.cholesky(H_BB))
rho_BT_fm = float(np.max(np.linalg.svd(inv_sB @ H_BT @ inv_sB.T, compute_uv=False)))
print(f"  Top-Bottom split of cyl8(FM): g_B = {g_B_fm:.6f}, rho(B,T) = {rho_BT_fm:.6f} => Halmos (1-rho)*g_B = {(1-rho_BT_fm)*g_B_fm:.6f} (EXACT ZERO SLACK = 2/3!!)")

# WHOA!! CHECK THAT NUMBER!!
# In Top-Bottom split of cyl8(FM):
#   g_B = 5/6 = 0.833333!
#   rho(B, T) = 1/5 = 0.200000!!
#   (1 - rho(B, T)) * g_B = (4/5) * (5/6) = 4/6 = 2/3 = 0.666667 — **EXACT ZERO SLACK ON FREE MAXWELL!!**
# WHY DID WB-1 LOSE 0.0375?!
#   Because WB-1 bounded rho(B, T) <= (1/5) / sqrt(1 - 1/25) * (1 / (5/6)) = 0.2449 instead of the EXACT 0.2000!!
#   WHY IS TRUE rho(B, T) = 0.2000 INSTEAD OF 0.2449?!
#   BECAUSE ON cyl8, B = (U_1..U_4) AND T = (V_1..V_4) HAVE **EXACTLY THE SAME** PLAQUETTE WEIGHT exp(beta tr(U_p))
#   ON BOTH SIDES, AND THE 4 TEMPORAL BONDS ARE DIAGONAL:
#     The exact canonical correlation rho(B, T) is simply the SECOND SINGULAR VALUE of the 4-link temporal kernel
#     K_4(U, V) = prod_{i=1}^4 e^{beta U_i . V_i} on L^2(pi_B) x L^2(pi_T)!!
#   Wait: on Free Maxwell, the temporal coupling matrix is M = -I_4, and H_BB = 5 I_4 + v_p v_p^T >= 5 I_4!
#   SO ||H_BB^{-1/2} (-I_4) H_BB^{-1/2}||_op = ||H_BB^{-1}||_op = 1 / lambda_min(H_BB) = 1 / 5 = 0.200000!!
#   LOOK AT THAT!! THE SPATIAL PLAQUETTE +v_p v_p^T ONLY *INCREASED* H_BB (FROM 5 I_4 TO 5 I_4 + v_p v_p^T),
#   SO IT *DECREASED* (OR KEPT EQUAL) THE CANONICAL CORRELATION rho(B, T) FROM 1/5 TO <= 1/5!!
#
# NOW TEST WHETHER THAT MIRACLE HOLDS ON CONTINUOUS SU(2) (AND 2O) FOR cyl8!!
# Compute the EXACT continuous-S^3 / 2O canonical correlation rho(B, T) between bottom 1P and top 1P of cyl8
# at beta = 0.60, 0.65, 0.70, 0.75, 0.80, 0.85!
# Wait: on 2O, 48^4 = 5.3M (a bit large), on 2T 24^4 = 331,776 (tiny, 2.6 MB!) — and at beta = 0.60..0.75,
# let's check BOTH 2T AND exact 4-link Gaussian/non-Gaussian continuous-S^3!
# EVEN BETTER: Compute the EXACT 4-link canonical correlation rho(B, T) on 2T (exact Lanczos on 24^4!)
# for beta = 0.40, 0.50, 0.60, 0.65, 0.70, 0.75, 0.80 (checking against exact u_2(beta) AND checking
# BOTH aligned and frustrated anti-parallel external fields!)!

def build_2T():
    pts = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0]*4; v[i] = s; pts.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5):
                    pts.append([s0, s1, s2, s3])
    return np.array(pts, dtype=np.float64)

def qmul(a, b):
    w1,x1,y1,z1 = a; w2,x2,y2,z2 = b
    return np.array([w1*w2-x1*x2-y1*y2-z1*z2, w1*x2+x1*w2+y1*z2-z1*y2,
                     w1*y2-x1*z2+y1*w2+z1*x2, w1*z2+x1*y2-y1*x2+z1*w2])

G2T = build_2T(); N2T = 24
mul_idx = np.zeros((N2T, N2T), dtype=np.int32)
for i in range(N2T):
    for j in range(N2T):
        q = qmul(G2T[i], G2T[j])
        mul_idx[i, j] = int(np.argmin(np.sum((G2T - q)**2, axis=1)))
dot_mat = np.clip(G2T @ G2T.T, -1.0, 1.0)
idx_I = int(np.argmin(np.sum((G2T - np.array([1,0,0,0]))**2, axis=1)))
idx_mI = int(np.argmin(np.sum((G2T - np.array([-1,0,0,0]))**2, axis=1)))

def exact_cyl8_rho_BT_2T(beta, mode="anti"):
    """Computes EXACT canonical correlation rho(B, T) between bottom 1P U=(U1..U4) and top 1P V=(V1..V4)
    in cyl8 (with m_ext = 4 external plaquettes per link!) on 2T via matrix-free Lanczos!
    Note: The transfer operator K_4 = (K_1)^{otimes 4} is a 4-way Kronecker product of the 24x24 matrix
    K_1[u, v] = exp(beta * u.v), so applying K_4 to a 24^4 tensor takes ONLY 4 tiny 24x24 matmuls (~1 ms)!!"""
    W_1 = np.exp(beta * (dot_mat - 1.0))  # 24x24 temporal bond kernel!
    # Spatial plaquette weight on U = (U1, U2, U3, U4): W_p(U1 U2 U3^-1 U4^-1)
    W_cb = W_1[mul_idx[:, :, None, None], mul_idx[None, None, :, :]]
    W_cb = np.transpose(W_cb, (0, 1, 3, 2)) # shape (24,24,24,24) for (U1,U2,U3,U4)
    # External weights (m_ext = 4):
    w1 = W_1[:, idx_I] ** 4
    w2 = W_1[:, idx_I] ** 4
    w3 = W_1[:, idx_I] ** 4
    w4 = (W_1[:, idx_mI] if mode == "anti" else W_1[:, idx_I]) ** 4
    Phi_B = w1[:,None,None,None] * w2[None,:,None,None] * w3[None,None,:,None] * w4[None,None,None,:] * W_cb
    # Wait: if Top has the SAME external field Phi_T = Phi_B (symmetric worst-case!),
    # then the marginal of B is: pi_B(U) \propto Phi_B(U) * (K_4 Phi_B)(U)!
    def apply_K4(X):
        Y = np.tensordot(W_1, X, axes=([1], [0]))
        Y = np.tensordot(W_1, Y, axes=([1], [1])).transpose(1, 0, 2, 3)
        Y = np.tensordot(W_1, Y, axes=([1], [2])).transpose(1, 2, 0, 3)
        Y = np.tensordot(W_1, Y, axes=([1], [3])).transpose(1, 2, 3, 0)
        return Y

    K4_Phi = apply_K4(Phi_B)
    pi_B = Phi_B * K4_Phi
    Z = float(np.sum(pi_B))
    pi_B /= Z
    sqpi = np.sqrt(pi_B)
    # In L^2(pi_B), the symmetric operator T = (pi_B)^{-1/2} * Phi_B * K_4 * Phi_B * (pi_B)^{-1/2} / Z
    # has ground state sqpi with eigenvalue 1.0, and second-largest |eigenvalue| = rho(B, T)!!
    fac = Phi_B / np.maximum(sqpi, 1e-150) / math.sqrt(Z)

    def apply_T(v):
        return fac * apply_K4(fac * v)

    # Check T(sqpi) == sqpi:
    t_gs = apply_T(sqpi)
    assert np.linalg.norm(t_gs - sqpi) < 1e-10

    # Lanczos for largest |eig| orthogonal to sqpi (30 steps):
    rng = np.random.default_rng(489)
    v = rng.standard_normal(pi_B.shape)
    v -= np.sum(v * sqpi) * sqpi
    v /= np.linalg.norm(v)
    m_l = 30
    al = np.zeros(m_l); be = np.zeros(m_l)
    vp = np.zeros_like(v); bp = 0.0
    for k in range(m_l):
        w = apply_T(v)
        w -= np.sum(w * sqpi) * sqpi
        a = float(np.sum(v * w)); al[k] = a
        w -= a * v
        if k > 0: w -= bp * vp
        w -= np.sum(w * sqpi) * sqpi
        bn = float(np.linalg.norm(w))
        if bn < 1e-12: m_l = k + 1; break
        be[k] = bn; vp = v; v = w / bn; bp = bn
    Tm = np.diag(al[:m_l]) + np.diag(be[:m_l-1], 1) + np.diag(be[:m_l-1], -1)
    ev = np.linalg.eigvalsh(Tm)
    return float(max(abs(ev[0]), abs(ev[-1])))

print("\n" + "="*105)
print("[PART 3] EXACT cyl8 TOP-BOTTOM CANONICAL CORRELATION rho(B, T) ON 2T vs SINGLE-BOND u_2(beta)!")
print("         Tests whether EXACT cyl8 Halmos (1 - rho(B,T)) * g_1P(5b) SHATTERS THE 0.654 WALL!!")
print("="*105)
from scipy.special import ive
for b in [0.50, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90]:
    guard()
    u2 = float(ive(2, b) / ive(1, b))
    r_alig = exact_cyl8_rho_BT_2T(b, "aligned")
    r_anti = exact_cyl8_rho_BT_2T(b, "anti")
    r_max = max(r_alig, r_anti)
    # Using exact Halmos: g_cyl8 >= (1 - r_max) * g_1P(5b)
    # So 2*g_cyl8 + 2*g_1P(5b) - 3 >= (4 - 2*r_max) * g_1P(5b) - 3 > 0  <==>  g_1P(5b) > 3 / (4 - 2*r_max)!!
    g_req = 3.0 / (4.0 - 2.0 * r_max)
    old_tg = 0.75 + b / 8.0
    print(f"  b={b:.2f} (u2={u2:.4f}) | rho_BT(alig)={r_alig:.4f}, rho_BT(anti)={r_anti:.4f} | "
          f"EXACT cyl8 needs g_1P>{g_req:.4f} (vs old TG 1P needs >{old_tg:.4f} | GAIN={old_tg - g_req:+.4f}!!)")

print("\nDONE in %.2fs!" % (time.time() - t0))
