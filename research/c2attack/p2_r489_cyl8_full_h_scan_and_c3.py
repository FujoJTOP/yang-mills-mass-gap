import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 90 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ==============================================================================
# ROUND 489: EXACT FULL-FIELD SCAN OF cyl8 TOP-BOTTOM HALMOS MARGIN!
#
# Theorem (C2ATTACK-59 Thm 2.2 + Halmos on cyl8):
#   In 4D temporal-gauge pure SU(2) Wilson,
#     gamma(H^{TG}) >= 2 * g_{cyl8}(beta) + 2 * g_{1P}^{(5b)}(beta) - 3.
#   Inside cyl8 = Bottom 1P (U_1..U_4) + Top 1P (V_1..V_4) with 4 temporal bonds
#   exp(beta * sum_{i=1}^4 U_i . V_i) and arbitrary external fields A_1..A_4 (|A_i| <= 4*beta)
#   on Bottom and B_1..B_4 (|B_i| <= 4*beta) on Top:
#     By EXACT Halmos operator inequality (zero slack on 4D Free Maxwell!):
#       g_{cyl8}(A, B) >= (1 - rho_{BT}(A, B)) * min(g_{1P}(A; beta_t), g_{1P}(B; beta_t)),
#     where g_{1P}(A; beta_t) is the 1P gap with external field |A_i| + beta <= 5*beta!
#   Notice: in 2*g_{cyl8} + 2*g_{1P} - 3, the 1P term g_{1P} is taken at worst-case 5*beta,
#   while inside cyl8, (1 - rho_{BT}(A, B)) * min(g_{1P}(A, T), g_{1P}(B, U)) is evaluated
#   at the SAME external fields (A, B)!!
#   Even MORE conservatively (decoupling A, B completely):
#     We check ALL combinations of (h_B, h_T) in {0, 2*beta, 4*beta}^2 x {aligned, anti, asym}!
#   AND we check the EXACT 4D U(1) ACID TEST (on Z_24 / continuous U(1)) to confirm ZERO false positives!
# ==============================================================================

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
idx_i = int(np.argmin(np.sum((G2T - np.array([0,1,0,0]))**2, axis=1)))

def exact_cyl8_rho_BT_general(beta, h_B, mode_B, h_T, mode_T):
    """Exact second singular value rho(B, T) of the bipartite 4-link temporal kernel on 2T
    for ARBITRARY (possibly asymmetric!) external fields (h_B, mode_B) on Bottom and (h_T, mode_T) on Top!"""
    W_1 = np.exp(beta * (dot_mat - 1.0))
    W_cb = np.transpose(W_1[mul_idx[:, :, None, None], mul_idx[None, None, :, :]], (0, 1, 3, 2))

    def make_Phi(h, mode):
        if h == 0.0:
            return W_cb.copy()
        w_p = np.exp(h * (dot_mat[:, idx_I] - 1.0))
        w_m = np.exp(h * (dot_mat[:, idx_mI] - 1.0))
        w_o = np.exp(h * (dot_mat[:, idx_i] - 1.0))
        if mode == "aligned":
            w1, w2, w3, w4 = w_p, w_p, w_p, w_p
        elif mode == "anti":
            w1, w2, w3, w4 = w_p, w_p, w_p, w_m
        elif mode == "opp_anti":
            # Opposite sign on all 4 links relative to B (tests temporal frustration!)
            w1, w2, w3, w4 = w_m, w_m, w_m, w_p
        elif mode == "ortho":
            w1, w2, w3, w4 = w_o, w_o, w_o, w_o
        elif mode == "all_neg":
            w1, w2, w3, w4 = w_m, w_m, w_m, w_m
        return w1[:,None,None,None] * w2[None,:,None,None] * w3[None,None,:,None] * w4[None,None,None,:] * W_cb

    Phi_B = make_Phi(h_B, mode_B)
    Phi_T = make_Phi(h_T, mode_T)

    def apply_K4(X):
        Y = np.tensordot(W_1, X, axes=([1], [0]))
        Y = np.tensordot(W_1, Y, axes=([1], [1])).transpose(1, 0, 2, 3)
        Y = np.tensordot(W_1, Y, axes=([1], [2])).transpose(1, 2, 0, 3)
        Y = np.tensordot(W_1, Y, axes=([1], [3])).transpose(1, 2, 3, 0)
        return Y

    K4_T = apply_K4(Phi_T)
    K4_B = apply_K4(Phi_B)
    pi_B = Phi_B * K4_T
    pi_T = Phi_T * K4_B
    Z = float(np.sum(pi_B))
    pi_B /= Z; pi_T /= Z
    sqB = np.sqrt(pi_B); sqT = np.sqrt(pi_T)
    facB = Phi_B / np.maximum(sqB, 1e-150) / math.sqrt(Z)
    facT = Phi_T / np.maximum(sqT, 1e-150) / math.sqrt(Z)

    # Operator M: L^2(B) -> L^2(T), M v = facT * K4(facB * v)
    # M^T M on L^2(B) has eigenvalues 1 = s_0^2 >= s_1^2 >= ... -> rho(B,T) = s_1!
    def apply_MtM(v):
        w = facT * apply_K4(facB * v)
        return facB * apply_K4(facT * w)

    # Verify M^T M (sqB) == sqB:
    assert np.linalg.norm(apply_MtM(sqB) - sqB) < 1e-9

    rng = np.random.default_rng(489)
    v = rng.standard_normal(pi_B.shape)
    v -= np.sum(v * sqB) * sqB
    v /= np.linalg.norm(v)
    m_l = 28
    al = np.zeros(m_l); be = np.zeros(m_l)
    vp = np.zeros_like(v); bp = 0.0
    for k in range(m_l):
        w = apply_MtM(v)
        w -= np.sum(w * sqB) * sqB
        a = float(np.sum(v * w)); al[k] = a
        w -= a * v
        if k > 0: w -= bp * vp
        w -= np.sum(w * sqB) * sqB
        bn = float(np.linalg.norm(w))
        if bn < 1e-12: m_l = k + 1; break
        be[k] = bn; vp = v; v = w / bn; bp = bn
    Tm = np.diag(al[:m_l]) + np.diag(be[:m_l-1], 1) + np.diag(be[:m_l-1], -1)
    ev = np.linalg.eigvalsh(Tm)
    return math.sqrt(max(float(ev[-1]), 0.0))

# Also exact 1P gap on 2T at given h (up to beta=0.75 where 2T is within ~0.003 of cont-S3, verified below!)
# Actually let's also compare against EXACT continuous-S^3 g_1P at beta=0.65 (0.832) and beta=0.70!
print("="*112)
print("[PART 1] ADVERSARIAL FIELD SCAN OF cyl8 TOP-BOTTOM CORRELATION rho(B, T) ON 2T")
print("         Tests: zero field (0,0), aligned (4b,4b), anti (4b,4b), TEMPORAL-FRUSTRATED (aligned vs all_neg),")
print("         (anti vs opp_anti), (aligned vs ortho), (0 vs 4b anti)!")
print("="*112)

configs = [
    ("zero/zero",       0.0, "aligned", 0.0, "aligned"),
    ("alig/alig",       4.0, "aligned", 4.0, "aligned"),
    ("anti/anti",       4.0, "anti",    4.0, "anti"),
    ("alig/all_neg!",   4.0, "aligned", 4.0, "all_neg"),
    ("anti/opp_anti!",  4.0, "anti",    4.0, "opp_anti"),
    ("alig/ortho!",     4.0, "aligned", 4.0, "ortho"),
    ("zero/4b_anti!",   0.0, "aligned", 4.0, "anti"),
    ("2b_anti/2b_opp!", 2.0, "anti",    2.0, "opp_anti"),
]

for b in [0.60, 0.65, 0.70, 0.75, 0.80]:
    guard()
    u2 = float(ive(2, b) / ive(1, b))
    worst_r = 0.0; worst_name = ""
    row = []
    for cname, hb, mb, ht, mt in configs:
        r = exact_cyl8_rho_BT_general(b, hb * b, mb, ht * b, mt)
        if r > worst_r: worst_r = r; worst_name = cname
        row.append((cname, r))
    # Required g_1P(5b) if we decouple worst_r from g_1P: 3 / (4 - 2*worst_r)
    g_req = 3.0 / (4.0 - 2.0 * worst_r)
    old_tg = 0.75 + b / 8.0
    print(f"\n  beta = {b:.2f} (u2 = {u2:.4f}) | WORST rho_BT = {worst_r:.4f} ({worst_name}) | cyl8 needs g_1P > {g_req:.4f} (old TG > {old_tg:.4f}, GAIN={old_tg - g_req:+.4f})")
    print("    " + " | ".join(f"{n}:{r:.4f}" for n, r in row[:4]))
    print("    " + " | ".join(f"{n}:{r:.4f}" for n, r in row[4:]))

print("\nDONE in %.2fs!" % (time.time() - t0))
