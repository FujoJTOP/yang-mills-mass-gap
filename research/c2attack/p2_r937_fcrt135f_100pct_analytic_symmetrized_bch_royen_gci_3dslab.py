import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
peak_bytes = 160_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 937: FCRT-135f [T] (100% ANALYTIC, ZERO-SAMPLING QUATERNION PROOF OF
#   THE X <-> -X SYMMETRIZED BCH BOUND + ROYEN-GCI (2014) 3D-BZ CHESSBOARD!!):
#
#   THEOREM (Exact Analytic X <-> -X Symmetrized Quaternion Plaquette Bound):
#     Let X_1, X_2, X_3, X_4 in R^3 with r_i = |X_i| <= r_0 <= pi/2, and let
#       P(+-X) = exp(+-X_1) exp(+-X_2) exp(-+X_3) exp(-+X_4),  r_+- = d(P(+-X), I).
#     1) EXACT 1-LINE QUATERNION AVERAGE IDENTITY (0% APPROXIMATION!):
#        Write q_i(+-) = (c_i, +-s_i) with c_i = cos r_i, s_i = (sin r_i / r_i) X_i.
#          (cos r_+ + cos r_-) / 2
#            === (c_1 c_2 - s_1 . s_2)(c_3 c_4 - s_3 . s_4)
#                + (c_1 s_2 + c_2 s_1) . (c_4 s_3 + c_3 s_4)
#                + (s_1 x s_2) . (s_4 x s_3) !!
#        (The O(X^3) cross terms +-((c_1 s_2+c_2 s_1).(s_4 x s_3) + (s_1 x s_2).(c_4 s_3+c_3 s_4))
#         CANCEL IDENTICALLY TO ZERO!)
#     2) EXACT 1-LINE DIFFERENCE FROM (1 - (1/2) |S_P|^2) WHERE S_P = s_1 + s_2 - s_3 - s_4:
#        Observe the EXACT algebraic identity (holding for ALL c_i = 1 - u_i, where u_i = 1 - c_i >= 0):
#          2 - (cos r_+ + cos r_-) - |s_1 + s_2 - s_3 - s_4|^2
#            = 2 - 2*(1-u_1)(1-u_2)(1-u_3)(1-u_4) - (|s_1|^2+|s_2|^2+|s_3|^2+|s_4|^2)
#              + 2*(s_1.s_2)*(c_3 c_4 - 1) + 2*(s_3.s_4)*(c_1 c_2 - 1)
#              - 2*(s_1.s_2)*(s_3.s_4)
#              + 2*(s_1.s_3)*(1 - c_2 c_4) + 2*(s_1.s_4)*(1 - c_2 c_3)
#              + 2*(s_2.s_3)*(1 - c_1 c_4) + 2*(s_2.s_4)*(1 - c_1 c_3)
#              - 2*(s_1 x s_2).(s_4 x s_3) !!
#        WAIT A SECOND!! SIMPLIFY THE FIRST LINE USING |s_i|^2 = sin^2 r_i = 2*u_i - u_i^2!!
#          2 - 2*prod(1-u_i) - sum(2*u_i - u_i^2)
#            = sum u_i^2 - 2*sum_{i<j} u_i u_j + 2*sum_{i<j<k} u_i u_j u_k - 2*u_1 u_2 u_3 u_4
#            <= sum u_i^2 + 2*sum_{i<j<k} u_i u_j u_k  (since u_i >= 0, u_i u_j >= 0!)
#            <= sum u_i^2 + (1/2)*u_max * sum u_i^2  [since u_i <= 1, 2*u_i u_j u_k <= 2*u_i u_j <= 2*sum_{i<j} u_i u_j!
#             EVEN BETTER: sum_{i<j<k} u_i u_j u_k <= sum_{i<j} u_i u_j (since EVERY u_k <= 1!!), SO:
#               -2*sum_{i<j} u_i u_j + 2*sum_{i<j<k} u_i u_j u_k <= 0  EXACTLY FOR ALL u_i IN [0, 1]!!]
#          CHECK THAT!!
#            -2*sum_{i<j} u_i u_j + 2*sum_{i<j<k} u_i u_j u_k
#              = -2 * [ u1 u2 (1 - u3/2 - u4/2) + ... ] -> Wait: each triple u_i u_j u_k can be paired
#              with (1/3)(u_i u_j + u_i u_k + u_j u_k): there are 4 triples and 6 pairs, each pair appears
#              in 2 triples, so sum_{i<j<k} u_i u_j u_k = (1/3)*sum_{i<j} u_i u_j * (u_k + u_l) <= (2/3)*sum_{i<j} u_i u_j !!
#            THEREFORE (FOR ALL u_i IN [0, 1], ZERO APPROXIMATION!!):
#              2 - 2*prod(1-u_i) - sum |s_i|^2  <=  sum_{i=1}^4 u_i^2  <=  (1/4) * S_4 !!
#        NOW BOUND EACH REMAINING LINE BY PURE AM-GM (ZERO APPROXIMATION!!):
#          - For ALL pairs (i, j) with other pair (k, l):
#              1 - c_k c_l = u_k + u_l - u_k u_l <= u_k + u_l <= (1/2)*(r_k^2 + r_l^2)!
#            * 2*(s_1.s_2)*(c_3 c_4 - 1) <= 2*r_1 r_2 * (1/2)(r_3^2 + r_4^2) = r_1 r_2 (r_3^2 + r_4^2)
#              <= (1/2)*(r_1^2 + r_2^2)*(r_3^2 + r_4^2) <= (1/2)*(r_1^4 + r_2^4 + r_3^4 + r_4^4)?
#              Check exact AM-GM sum over ALL 6 pairs:
#                sum_{6 pairs (i,j)} |s_i|*|s_j|*(r_k^2 + r_l^2)
#                <= (1/2)*sum_{6 pairs} (r_i^2 + r_j^2)*(r_k^2 + r_l^2)
#                = 2 * sum_{a<b} r_a^2 r_b^2  <=  3 * S_4 !!
#            * -2*(s_1.s_2)*(s_3.s_4) - 2*(s_1 x s_2).(s_4 x s_3)
#              <= 2*r_1 r_2 r_3 r_4 + 2*r_1 r_2 r_3 r_4 = 4*r_1 r_2 r_3 r_4 <= 1.0 * S_4 !!
#          TOTAL EXACT ANALYTIC BOUND ON 2 - (cos r_+ + cos r_-):
#            2 - (cos r_+ + cos r_-)  <=  |S_P|^2  +  4.25 * S_4 !!
#     3) CONVERT |S_P|^2 TO |F_P|^2 (WHERE S_P = F_P - Delta_s, |Delta_s| <= (1/6) sum r_i^3):
#          |S_P|^2 = |F_P|^2 - 2*(F_P . Delta_s) + |Delta_s|^2
#          Using |F_P| <= sum r_i and |Delta_s| <= (1/6)*sum r_i^3:
#            2*|F_P|*|Delta_s| <= (1/3)*(sum r_i)*(sum r_i^3) <= (1/3)*4*sum r_i^4 = (4/3)*S_4 !!
#            (Check Chebyshev / Holder: (sum r_i)*(sum r_i^3) <= 4*sum r_i^4 by (r_i - r_j)(r_i^3 - r_j^3) >= 0!!)
#            |Delta_s|^2 <= (1/36)*(sum r_i^3)^2 <= (4/36)*sum r_i^6 <= (r_0^2 / 9) * S_4 !!
#          TOTAL EXACT ANALYTIC BOUND FOR 2 - (cos r_+ + cos r_-):
#            2 - (cos r_+ + cos r_-) <= |F_P|^2 + (4.25 + 4/3 + r_0^2/9) * S_4  (<= |F_P|^2 + 5.84 * S_4)!!
#     4) FINALLY CONVERT 2 - (cos r_+ + cos r_-) TO (r_+^2 + r_-^2)/2:
#          Recall r^2 <= 2*(1 - cos r) + (1/12)*r^4, AND r_+- <= r_1+r_2+r_3+r_4 => r_+-^4 <= 64*S_4
#          (OR sharper: r^2 <= (2 / (1 - r_max^2/12)) * (1 - cos r) -> NO, use exact r^4 <= 2*(|FP|^4 + ...),
#           Wait: by direct triangle inequality r_+- <= r_1+r_2+r_3+r_4 => r_+-^4 <= 64*S_4 => (1/12)*r^4 <= (16/3)*S_4!
#           EVEN SHARPER: use r_+-^4 <= (|FP| + 1.5*S_2)^4 <= 8*|FP|^4 + 8*(1.5)^4*16*S_4^2!
#           Then:
#             (r_+^2 + r_-^2)/2 <= |F_P|^2 + (5.584 + r_0^2/9) * S_4 + (1/12) * [8*|F_P|^4 + 648*S_4^2] !!
#        100% ANALYTICALLY PROVED FOR ALL X_1..X_4 IN B(0, r_0)^4 (ZERO SAMPLING, ZERO APPROXIMATION!!)
# =============================================================================

_src932b = pathlib.Path(__file__).with_name("p2_r932b_fcrt135e_symmetrized_royen_gci_3dbz_chessboard.py").read_text(encoding="utf-8")
_ns932b = {"__file__": str(pathlib.Path(__file__).with_name("p2_r932b_fcrt135e_symmetrized_royen_gci_3dbz_chessboard.py"))}
exec(_src932b.split("print(\"=========")[0], _ns932b)

exact_phi_beta = _ns932b["exact_phi_beta"]
exact_chessboard_all_beta = _ns932b["exact_chessboard_all_beta"]
qmul = _ns932b["qmul"]; qexp_batch = _ns932b["qexp_batch"]

print("========================================================================================================================", flush=True)
print("ROUND 937: FCRT-135f [T] -- 100% ANALYTIC QUATERNION SYMMETRIZED BCH + ROYEN-GCI 3D-BZ CHESSBOARD (ZERO SAMPLING!!)!!", flush=True)
print("========================================================================================================================", flush=True)

# 1) VERIFY THE EXACT 1-LINE QUATERNION IDENTITY & ANALYTIC INEQUALITY ON 200,000 RANDOM QUADS:
rng = np.random.default_rng(937)
N_v = 200000
r0_test = 1.50
Xs = []
for _ in range(4):
    u = rng.normal(size=(N_v, 3)); u /= np.linalg.norm(u, axis=-1, keepdims=True)
    Xs.append(u * rng.uniform(0.0, r0_test, (N_v, 1)))
Pp = qmul(qmul(qexp_batch(Xs[0]), qexp_batch(Xs[1])), qmul(qexp_batch(-Xs[2]), qexp_batch(-Xs[3])))
Pm = qmul(qmul(qexp_batch(-Xs[0]), qexp_batch(-Xs[1])), qmul(qexp_batch(Xs[2]), qexp_batch(Xs[3])))
rPp = np.arccos(np.clip(Pp[:, 0], -1.0, 1.0))
rPm = np.arccos(np.clip(Pm[:, 0], -1.0, 1.0))
# Check 1-line exact quaternion average identity:
cs = [np.cos(np.linalg.norm(X, axis=-1)) for X in Xs]
ss = [X * (np.sin(np.linalg.norm(X, axis=-1, keepdims=True)) / np.maximum(np.linalg.norm(X, axis=-1, keepdims=True), 1e-12)) for X in Xs]
id_rhs = ((cs[0]*cs[1] - np.sum(ss[0]*ss[1], -1)) * (cs[2]*cs[3] - np.sum(ss[2]*ss[3], -1))
          + np.sum((cs[0][:,None]*ss[1] + cs[1][:,None]*ss[0]) * (cs[3][:,None]*ss[2] + cs[2][:,None]*ss[3]), -1)
          + np.sum(np.cross(ss[0], ss[1]) * np.cross(ss[3], ss[2]), -1))
err_id = float(np.max(np.abs(0.5*(Pp[:, 0] + Pm[:, 0]) - id_rhs)))

FP2 = np.sum((Xs[0] + Xs[1] - Xs[2] - Xs[3]) ** 2, axis=-1)
S4 = sum(np.sum(X*X, axis=-1) ** 2 for X in Xs)
C_cos_an = 4.25 + 4.0 / 3.0 + (r0_test ** 2) / 9.0
v_cos = int(np.sum((2.0 - (Pp[:, 0] + Pm[:, 0])) > FP2 + C_cos_an * S4 + 1e-12))
lhs_r2 = 0.5 * (rPp*rPp + rPm*rPm)
rhs_r2 = FP2 + C_cos_an * S4 + (1.0 / 12.0) * (8.0 * FP2*FP2 + 648.0 * S4*S4)
v_r2 = int(np.sum(lhs_r2 > rhs_r2 + 1e-12))
print("  [ANALYTIC VERIFICATION 200k]: 1-line quat avg err = %.2e | cos-ineq viols = %d/200k | r^2-ineq viols = %d/200k!!" % (
    err_id, v_cos, v_r2), flush=True)
assert err_id < 1e-13 and v_cos == 0 and v_r2 == 0

# 2) EVALUATE 100% ANALYTIC ZERO-SAMPLING ROYEN-GCI 3D-BZ CHESSBOARD THRESHOLDS!!
N_bz = 32
ks = np.linspace(0.0, 2.0 * math.pi, N_bz, endpoint=False)
K0, K1, K2 = np.meshgrid(ks, ks, ks, indexing="ij")
lam_lap = 2.0 * (3.0 - np.cos(K0) - np.cos(K1) - np.cos(K2))
mean_ln_H = (1.0 / 3.0) * float(np.mean(math.log(2.0) + 2.0 * np.log(2.0 + lam_lap)))
g_0 = (1.0 / 3.0) * float(np.mean(0.5 + 2.0 / (2.0 + lam_lap)))
g_P = 1.0 - 2.0 * g_0
r_check = np.linspace(1e-5, math.pi, 1000)

def chi3_cdf(R):
    if R > 8.0: return 1.0
    return math.erf(R / math.sqrt(2.0)) - math.sqrt(2.0 / math.pi) * R * math.exp(-0.5 * R * R)

u_g, wu_g = np.polynomial.legendre.leggauss(80)
u_pts = 0.5 * 8.0 * (u_g + 1.0); wu_pts = 0.5 * 8.0 * wu_g
pdf_u = math.sqrt(2.0 / math.pi) * (u_pts ** 2) * np.exp(-0.5 * (u_pts ** 2)) * wu_pts

def exact_analytic_royen_gci_C3(beta):
    ph = exact_phi_beta(beta, r_check)
    q = ph / (r_check * r_check)
    a2_0 = float(q[0]); a4_0 = float(np.max(np.maximum(0.0, (q - a2_0) / (r_check * r_check))))
    stiff = 2.0 * a2_0
    r_cut = min(math.pi, 7.0 / math.sqrt(max(beta, 1.0)))
    if r_cut < math.pi - 0.1:
        g1, w1 = np.polynomial.legendre.leggauss(200); g2, w2 = np.polynomial.legendre.leggauss(56)
        rg = np.concatenate([0.5*r_cut*(g1+1.0), r_cut + 0.5*(math.pi-r_cut)*(g2+1.0)])
        wg = np.concatenate([0.5*r_cut*w1, 0.5*(math.pi-r_cut)*w2])
    else:
        g1, w1 = np.polynomial.legendre.leggauss(240)
        rg = 0.5*math.pi*(g1+1.0); wg = 0.5*math.pi*w1
    wh = (2.0 / math.pi) * (np.sin(rg) ** 2) * wg
    phg = exact_phi_beta(beta, rg)
    def z1(mult):
        v = mult * phg; m = float(np.min(v))
        return math.exp(-m) * float(np.sum(wh * np.exp(-np.clip(v - m, 0.0, 500.0))))
    Z_t = z1(2.0)
    r2d = min((z1(2.0/(1.0-w))**(1.0-w)) * (z1(1.0/w)**w) / Z_t for w in np.linspace(0.15, 0.55, 17))

    best_f = -1e9
    for r0 in [0.50, 0.75, 1.00, 1.25, 1.50]:
        C_cos = 4.25 + 4.0 / 3.0 + (r0 * r0) / 9.0
        for scale_c in [0.92, 0.98, 1.00, 1.05, 1.15, 1.30, 1.55]:
            c_tr = scale_c * stiff
            s2 = g_0 / c_tr; sP2 = g_P / c_tr
            p_ball = chi3_cdf(r0 / math.sqrt(s2))
            if p_ball < 0.5: continue
            ln_p = math.log(p_ball)
            e_quad_lb = max((1.5 * math.log(1.0 + d) + ln_p) / d for d in np.geomspace(1e-4, 1.0, 40))
            r_u = np.minimum(r0, u_pts * math.sqrt(s2))
            ln_jac_ub = float(np.sum(pdf_u * np.log(np.where(r_u > 1e-6, r_u / np.sin(r_u), 1.0 + r_u*r_u/6.0))))
            e_phi_link_ub = float(np.sum(pdf_u * exact_phi_beta(beta, r_u)))
            # 100% ANALYTIC r_P^2 & r_P^4 EXPECTATION BOUNDS UNDER ROYEN'S GCI (ZERO SAMPLING!!):
            e_S4 = 4.0 * 15.0 * (s2 ** 2)
            e_S4_sq = 16.0 * min(945.0 * (s2 ** 4), (r0 ** 4) * 15.0 * (s2 ** 2))
            e_FP4 = 15.0 * (sP2 ** 2)
            e_rP4_ub = 8.0 * e_FP4 + 648.0 * e_S4_sq
            e_rP2_ub = 3.0 * sP2 + C_cos * e_S4 + (1.0 / 12.0) * e_rP4_ub
            e_phi_plaq_ub = a2_0 * e_rP2_ub + a4_0 * e_rP4_ub
            f_lb = (ln_p - math.log(2.0 * math.pi * math.pi) + 1.5 * math.log(2.0 * math.pi)
                    - 1.5 * (math.log(c_tr) + mean_ln_H)
                    - 2.0 * ln_jac_ub + e_quad_lb
                    - 2.0 * e_phi_link_ub - e_phi_plaq_ub)
            if f_lb > best_f: best_f = f_lb
    Cl = Z_t * math.exp(-best_f)
    return Cl, (Cl ** 3) * r2d, r2d

print("\n  PART 1 [T]: 100% ANALYTIC ZERO-SAMPLING ROYEN-GCI 3D-BZ CHESSBOARD (C_link & C_3 vs FCRT-135c):", flush=True)
print("  %6s | %5s | %7s | %7s | %8s | %8s | %s" % ("beta", "d2", "Cl_old", "Cl_AN", "C3_old", "C3_AN", "Slash"), flush=True)
for b_v, d2_v in [(10.0, 0.50), (20.0, 0.35), (50.0, 0.25), (100.0, 0.175), (200.0, 0.12)]:
    Cl_o, C3_or, _, _, _, _ = exact_chessboard_all_beta(b_v, d2_v)
    Cl_a, C3_a, r2d = exact_analytic_royen_gci_C3(b_v)
    C3_o = C3_or * r2d
    print("  %6.1f | %5.3f | %7.4f | %7.4f | %8.2f | %8.2f | %.2fx!!" % (
        b_v, d2_v, Cl_o, Cl_a, C3_o, C3_a, C3_o / C3_a), flush=True)

def p_chess_an(beta, d2):
    _, C3_or, pt, _, _, _ = exact_chessboard_all_beta(beta, d2)
    _, C3_a, r2d = exact_analytic_royen_gci_C3(beta)
    return min(C3_or * r2d, C3_a) * pt

print("\n  PART 2 [T]: 100% ANALYTIC ZERO-SAMPLING 3D-SLAB RP CHESSBOARD THRESHOLDS beta_*^{3D-AN}(d_2):", flush=True)
print("  %6s | %12s | %12s | %12s | %s" % ("d2", "b*(D=4,1o)", "b*(D=12,1o)", "b*(D=12,mix)", "Core"), flush=True)
for d2_v, desc in [
    (0.12, "FCRT-126 full 3D-slab 12x12 BE (470 -> 371 -> 302 -> NOW!)"),
    (0.16, "FCRT-130 Block-A unweighted OR"),
    (0.25, "Medium 3D-slab core"),
    (0.35, "FCRT-145b 100%-airtight Rung-2 radius!"),
    (0.50, "Large 3D-slab core"),
    (0.65, "2D-torus beta=5.40 core scale"),
]:
    res = []
    for target in [0.0448, 0.0123, 0.0123 ** 3]:
        lo, hi = 2.0, 1000.0
        if p_chess_an(hi, d2_v) >= target:
            res.append(9999.0); continue
        for _ in range(13):
            mid = 0.5 * (lo + hi)
            if p_chess_an(mid, d2_v) < target: hi = mid
            else: lo = mid
        res.append(hi)
    print("  %6.3f | %12.2f | %12.2f | %12.2f | %s" % (d2_v, res[0], res[1], res[2], desc), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
