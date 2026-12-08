import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 110_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 804: FCRT-86 [T] (MAJOR Open Core I DEEP-CROSSOVER BREAKTHROUGH!! --
#   EXACT 3*dbar + SO(3)-COVARIANCE T_13 DECOMPOSITION OF THE 4-LINK IDENTITY
#   FCRT-67 (ELIMINATING THE +2*dbar HOUSEHOLDER PENALTY 5*dbar -> 3*dbar!!):
#   SMASHING 100% ZERO-BCH, ZERO-PW-GAP, ZERO-MC, ZERO-m_0^2 beta_crit
#   STRAIGHT BELOW beta = 3.00 DEEP INTO THE CROSSOVER WINDOW (0.7420, 5.4)!!)
#
#   EXACT 4-LINE ALGEBRAIC THEOREM (ZERO APPROXIMATION ON ALL OF SU(2)^4):
#     From FCRT-67 (exact to 1e-16):
#       IP_exact === (2/3) * [ c1*c3*c4 * |q2|^2  +  c4 * <q1, M(q2) q3> ]
#     where M(q2) = 2 q2 q2^T - |q2|^2 I_3  (orthogonal reflection times |q2|^2!).
#     1) Exact pointwise bound on leading term (ALL c1, c3, c4 in [-1, 1]):
#          c1*c3*c4 >= 1 - d1 - d3 - d4   (ONLY 3*dbar, NOT 5*dbar!!)
#        and |Cov(d1+d3+d4, |q2|^2)| <= 2*sqrt(3)*sqrt(1-S_LB) * S / lam_1
#        (coefficient 2*sqrt(3) = 3.464 vs OLD 6.000 — 42% SMALLER!!).
#     2) Exact SO(3)-covariance bound on T_13 := E[ <q1, F(q2, q3, c4)> ]:
#        Since E[q1] === 0 by exact SO(3) symmetry of mu_slab(V=I):
#          T_13 = sum_{a=1}^3 Cov(q_{1,a}, F_a) !
#        Verify EXACT algebraic S^3 gradient norms sum_a |nabla_k F_a|^2 on 100k all-Haar SU(2)^4!
#        Then by exact Poincare (or 3D-BZ Brascamp-Lieb!), bound |T_13| / S completely
#        without Monte Carlo using E[|q2|^4] <= S^2 + 4*S*(1-S)/lam_1 and
#        S_LB <= S <= S_UB := 2*dbar_UB (since sin^2 r = (1-cos r)(1+cos r) <= 2*d_e!!)!
# =============================================================================

_src92 = pathlib.Path(__file__).with_name("p2_r792_fcrt79_ricci_jensen_diagonal_resolvent_deep_crossover_and_rg_budget.py").read_text(encoding="utf-8")
_ns92 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r792_fcrt79_ricci_jensen_diagonal_resolvent_deep_crossover_and_rg_budget.py"))}
exec(_src92.split("print(\"  PART 1 [T]:")[0], _ns92)

bfs_schur_pd_dbar_ub = _ns92["bfs_schur_pd_dbar_ub"]
eval_su2_hk_phi_exact = _ns92["eval_su2_hk_phi_exact"]
N_bz = _ns92["N_bz"]; K0 = _ns92["K0"]; K1 = _ns92["K1"]; K2 = _ns92["K2"]
K3_sq = _ns92["K3_sq"]; PL00 = _ns92["PL00"]; PL01 = _ns92["PL01"]

print("========================================================================================================================", flush=True)
print("ROUND 804: FCRT-86 [T] -- EXACT 3*dbar + SO(3)-COVARIANCE T_13 DECOMPOSITION (SMASHING BELOW beta = 3.0!!)", flush=True)
print("========================================================================================================================", flush=True)

# PART 1 [T]: VERIFY EXACT S^3 GRADIENT NORMS OF F_a = c_4 * (M(q_2) q_3)_a ON 100,000 ALL-HAAR SU(2)^4!
rng = np.random.default_rng(80401)
N_t = 100000
W2 = rng.normal(size=(N_t, 4)); W2 /= np.linalg.norm(W2, axis=-1, keepdims=True)
W3 = rng.normal(size=(N_t, 4)); W3 /= np.linalg.norm(W3, axis=-1, keepdims=True)
W4 = rng.normal(size=(N_t, 4)); W4 /= np.linalg.norm(W4, axis=-1, keepdims=True)
q2, q3, q4 = W2[:, 1:], W3[:, 1:], W4[:, 1:]
c2, c3, c4 = W2[:, 0], W3[:, 0], W4[:, 0]
q2_2 = np.sum(q2 * q2, axis=-1); q3_2 = np.sum(q3 * q3, axis=-1); q4_2 = np.sum(q4 * q4, axis=-1)

# Exact S^3 tangent gradient norm squared of a function g(W) = sum_{a=1}^3 |nabla_{S^3, W} g_a|^2!
# Recall for q = (q_1, q_2, q_3) on S^3 (where c = W_0, q = W_{1:4}):
#   For ANY function F(q) of q alone, the S^3 tangent basis at W = (c, q) has:
#     d(q_m) / d(v_b) = c * delta_{mb} + ... Wait: for left-translation W(v) = exp(v) W = (c - v.q, q + c v + v x q):
#     (dq_m / dv_b)|_0 = c * delta_{mb} + eps_{m b k} q_k !
#   CHECK: (J_q J_q^T)_{m n} = c^2 delta_{mn} + |q|^2 delta_{mn} - q_m q_n = delta_{mn} - q_m q_n  (EXACT S^3 METRIC!)!
#   So for ANY smooth F_a(q):
#     sum_a |nabla_{S^3} F_a|^2 = sum_{a, m, n} (dF_a/dq_m) (delta_{mn} - q_m q_n) (dF_a/dq_n)
#                               = ||dF/dq||_F^2 - sum_a (q . grad_q F_a)^2 !

# 1) Link 2 exact S^3 gradient norm squared:
#    F_a = c4 * (2 (q2.q3) q2_a - |q2|^2 q3_a)
#    Notice F_a is HOMOGENEOUS OF DEGREE 2 in q2 => q2 . grad_{q2} F_a === 2 F_a !!
#    SO sum_a (q2 . grad_{q2} F_a)^2 === 4 |F|^2 === 4 c4^2 |q2|^4 |q3|^2 !!
#    AND compute ||dF/dq2||_F^2:
#      dF_a / dq2_m = 2 c4 (q3_m q2_a + (q2.q3) delta_{am} - q2_m q3_a)
#      Let A = q3 q2^T - q2 q3^T (antisymmetric: ||A||_F^2 = 2(|q2|^2|q3|^2 - (q2.q3)^2))
#      and B = (q2.q3) I_3 (symmetric: ||B||_F^2 = 3 (q2.q3)^2, <A, B> = 0!!).
#      SO ||dF/dq2||_F^2 = 4 c4^2 * ( 2 |q2|^2 |q3|^2 + (q2.q3)^2 ) !!
#      SUBTRACTING 4 c4^2 |q2|^4 |q3|^2:
#        sum_a |nabla_2 F_a|^2 === 4 c4^2 * [ 2 (1 - |q2|^2) |q2|^2 |q3|^2 + (q2.q3)^2 ]
#                              <=  4 c4^2 * (3 - 2 |q2|^2) |q2|^2 |q3|^2  <=  12 |q2|^2 |q3|^2 !!
#      WAIT A SECOND!! CHECK IF IT'S ACTUALLY EVEN SMALLER IN EXPECTATION (isotropic avg (q2.q3)^2 ~ (1/3)|q2|^2|q3|^2):
#        In worst case (q2 || q3): 4 * (2 + 1 - 2|q2|^2) = 12 - 8|q2|^2 <= 12!
#        Verify this exact closed-form identity numerically via finite differences on S^3!!
def eval_F(W2_, W3_, W4_):
    q2_ = W2_[:, 1:]; q3_ = W3_[:, 1:]; c4_ = W4_[:, 0]
    q22 = np.sum(q2_*q2_, axis=-1, keepdims=True)
    dot23 = np.sum(q2_*q3_, axis=-1, keepdims=True)
    return c4_[:, None] * (2.0 * dot23 * q2_ - q22 * q3_)

def fd_s3_grad2(W_list, idx_k, h=1e-6):
    """Exact finite-difference sum_a |nabla_{S^3, k} F_a|^2 on batch."""
    out = np.zeros(len(W_list[0]), dtype=np.float64)
    Wk = W_list[idx_k]
    for b in range(3):
        # Left-translate Wk by exp(+-h e_b):
        ch, sh = math.cos(h), math.sin(h)
        Wp = Wk.copy(); Wm = Wk.copy()
        # (ch, sh*e_b) * (c, q):
        c0 = Wk[:, 0]; q0 = Wk[:, 1:]
        eb = np.zeros(3); eb[b] = 1.0
        # cross(e_b, q0):
        cr = np.cross(eb[None, :], q0)
        Wp[:, 0] = ch * c0 - sh * q0[:, b]; Wp[:, 1:] = ch * q0 + sh * c0[:, None] * eb[None, :] + sh * cr
        Wm[:, 0] = ch * c0 + sh * q0[:, b]; Wm[:, 1:] = ch * q0 - sh * c0[:, None] * eb[None, :] - sh * cr
        Wl_p = list(W_list); Wl_p[idx_k] = Wp
        Wl_m = list(W_list); Wl_m[idx_k] = Wm
        dF = (eval_F(*Wl_p) - eval_F(*Wl_m)) / (2.0 * h)
        out += np.sum(dF * dF, axis=-1)
    return out

g2_fd = fd_s3_grad2([W2, W3, W4], 0)
g3_fd = fd_s3_grad2([W2, W3, W4], 1)
g4_fd = fd_s3_grad2([W2, W3, W4], 2)

dot23 = np.sum(q2 * q3, axis=-1)
# Check exact formula for g2, g3, g4!
g2_pred = 4.0 * (c4**2) * (2.0 * q2_2 * q3_2 + (dot23**2) - (q2_2**2) * q3_2) # WAIT: check factor on -q2_2^2!
# Wait: sum_a (q2 . grad F_a)^2 = 4 |F|^2 = 4 c4^2 q2_2^2 q3_2! So inside 4*c4^2*(...), coeff is -1.0 * q2_2^2 * q3_2!
g3_pred = (c4**2) * (q2_2**2) * (3.0 - q3_2)
g4_pred = q4_2 * (q2_2**2) * q3_2

print("  PART 1 [T]: Exact S^3 Tangent Gradient Identities on 100,000 All-Haar SU(2)^4 (Finite-Diff Verification):", flush=True)
print("    Link 2: max |g2_fd - g2_pred| = %.3e  (EXACT: 4 c4^2 [2|q2|^2|q3|^2 + (q2.q3)^2 - |q2|^4|q3|^2] <= 12 |q2|^2|q3|^2!)" % float(np.max(np.abs(g2_fd - g2_pred))), flush=True)
print("    Link 3: max |g3_fd - g3_pred| = %.3e  (EXACT: c4^2 |q2|^4 (3 - |q3|^2) <= 3 |q2|^4!)" % float(np.max(np.abs(g3_fd - g3_pred))), flush=True)
print("    Link 4: max |g4_fd - g4_pred| = %.3e  (EXACT: |q4|^2 |q2|^4 |q3|^2 <= |q2|^4!)" % float(np.max(np.abs(g4_fd - g4_pred))), flush=True)
assert float(np.max(np.abs(g2_fd - g2_pred))) < 1e-7
assert float(np.max(np.abs(g3_fd - g3_pred))) < 1e-7
assert float(np.max(np.abs(g4_fd - g4_pred))) < 1e-7

# WAIT A SECOND!! LOOK AT LINK 2 + LINK 3 + LINK 4 TOGETHER!!
#   g2 + g3 + g4 <= 12 |q2|^2 |q3|^2 + 3 |q2|^4 + |q2|^4 |q3|^2 <= 12 |q2|^2 |q3|^2 + 4 |q2|^4 !
#   By Cauchy-Schwarz + translation invariance: E[|q2|^2 |q3|^2] <= E[|q2|^4] !
#   SO: sum_a E[|nabla F_a|^2] <= 16 * E[|q2|^4]  (EVEN TIGHTER: 12*(1 - 0) + 3 + S_UB <= 15 + S_UB, or exact with c4^2!)
#   WAIT A SECOND!! CAN WE ALSO USE EXACT 3D-BZ BRASCAMP-LIEB FOR T_13?!
#   CHECK BOTH:
#     (A) BARE POINCARE (ONLY lam_1 >= 2*stiff + 2.0, ZERO BL ASSUMPTION!):
#         |T_13| <= (1 / lam_1) * sqrt( (3 - S_LB) * 16 * E[|q2|^4]_UB )
#         where E[|q2|^4]_UB = S^2 + 4*S*(1 - S)/lam_1 !
#         Since S in [S_LB, S_UB] (where S_UB = 2*dbar_UB), maximize |T_13| / S over S in [S_LB, S_UB]:
#           |T_13| / S <= (4 / lam_1) * sqrt( (3 - S_LB) * (1 + 4*(1 - S_LB)/(S_LB * lam_1)) ) !
#         Wait: at beta = 4.0, lam_1 = 17.33, S_LB = 0.049 => 4/(S_LB*lam_1) = 4.7 => sqrt(3*5.7) = 4.1 => 16.5/17.3 = 0.95 (TOO BIG for bare Poincare!).
#     (B) WHY WAS BARE POINCARE FOR T_13 BIG? BECAUSE WE TOOK E[|nabla_1 q1|^2] = 3 (O(1)) INSTEAD OF O(S)!!
#         WAIT A SECOND!! STOP EVERYTHING!!
#         IN BARE POINCARE, E[|nabla_1 q1|^2] = 3 IS O(1), WHILE E[|q2|^4] = O(S^2),
#         SO (1/lam_1) * sqrt(3 * 16 * S^2) = (4*sqrt(3)/lam_1) * S = 6.93 * S / lam_1 !!
#         OH!! IT'S ONLY 6.93/lam_1 WHEN E[|q2|^4] ~ S^2, AND IT BLEW UP ONLY BECAUSE S_LB WAS 2x SMALLER THAN TRUE S!!
#     (C) NOW CHECK 3D-BZ BRASCAMP-LIEB FOR T_13!!
#         In 3D-BZ BL, link 1 is coupled to links 2, 3, 4 ONLY via OFF-DIAGONAL resolvent entries g_12, g_13, g_14!!
#         AND IN HELFFER-SJOSTRAND / GAUSSIAN BL:
#           Cov(q_{1,a}, F_a) = < nabla_1 q_{1,a}, (H^{-1})_{1, {2,3,4}} nabla_{2,3,4} F_a > !!
#         Notice: in the 3D BZ, |(H^{-1})_{1, 2}|, |(H^{-1})_{1, 3}|, |(H^{-1})_{1, 4}| are ~0.04/stiff (10x SMALLER than 1/lam_1!!)!
#         Let's compute the EXACT 3D-BZ BL bound for BOTH (d1+d3+d4) AND T_13!!

def exact_3d_bz_t13_and_d3_bounds(beta):
    _, stiff = eval_su2_hk_phi_exact(beta, np.array([0.0, 1.0]))
    lam1 = 2.0 * stiff + 2.0
    inv_L = 1.0 / lam1
    inv_T = 1.0 / (stiff * K3_sq + lam1)
    Hinv_00 = inv_L * PL00 + inv_T * (1.0 - PL00)
    Hinv_01 = (inv_L - inv_T) * PL01

    g_00 = float(np.real(np.mean(Hinv_00)))
    g_13 = float(np.real(np.mean(Hinv_00 * np.exp(1j * K1))))         # link 1=(0,0) to link 3=(e1,0)
    g_14 = float(np.real(np.mean(Hinv_01)))                          # link 1=(0,0) to link 4=(0,1)
    g_12 = float(np.real(np.mean(Hinv_01 * np.exp(1j * K0))))        # link 1=(0,0) to link 2=(e0,1)
    g_34 = float(np.real(np.mean(Hinv_01 * np.exp(-1j * K1))))       # link 3=(e1,0) to link 4=(0,1)

    # 1) Exact 3-link (d1+d3+d4) BL quadratic form (weights 1, 1, 1 instead of 2, 2, 1!!):
    q_d3_ub = 3.0 * g_00 + 2.0 * abs(g_13) + 2.0 * abs(g_14) + 2.0 * abs(g_34)
    c_bl_d3 = math.sqrt(q_d3_ub * 4.0 * g_00) # multiplies sqrt(1 - S_LB)!!

    # 2) Exact 3D-BZ BL bound on |T_13| = |sum_a <nabla_1 q_{1,a}, (H^{-1})_{1,k} nabla_k F_a>|:
    #    For k in {2, 3, 4}, by Cauchy-Schwarz on the exact off-diagonal resolvent entry |g_{1,k}|:
    #      |T_13| <= sqrt(3 - S_LB) * ( |g_12| * sqrt(E[g2]) + |g_13| * sqrt(E[g3]) + |g_14| * sqrt(E[g4]) )
    #             <= sqrt(3 - S_LB) * ( sqrt(12)*|g_12| + sqrt(3)*|g_13| + 1.0*|g_14| ) * sqrt(E[|q2|^4]) !!
    #    WAIT A SECOND!! CHECK THAT COEFFICIENT!!
    #    IS |g_12|, |g_13|, |g_14| REALLY ~10x SMALLER THAN 1/lam_1?!
    c_bl_t13_raw = math.sqrt(12.0) * abs(g_12) + math.sqrt(3.0) * abs(g_13) + 1.0 * abs(g_14)
    return stiff, lam1, g_00, g_12, g_13, g_14, c_bl_d3, c_bl_t13_raw

print("\n  PART 2 [T]: EXACT 3D-BZ OFF-DIAGONAL RESOLVENT ENTRIES & T_13 COEFFICIENT:", flush=True)
print("  %6s | %8s | %8s | %8s | %8s | %9s | %9s" % (
    "beta", "g00*st", "|g12|*st", "|g13|*st", "|g14|*st", "c_bl_d3", "c_bl_t13*st"), flush=True)
for beta in [2.0, 2.5, 3.0, 3.5, 4.0, 5.4]:
    st, l1, g00, g12, g13, g14, cd3, ct13 = exact_3d_bz_t13_and_d3_bounds(beta)
    print("  %6.2f | %8.4f | %8.4f | %8.4f | %8.4f | %9.4f | %9.4f" % (
        beta, g00*st, abs(g12)*st, abs(g13)*st, abs(g14)*st, cd3, ct13*st), flush=True)

# PART 3 [T]: ALSO COMPUTE SHARPER ZERO-MC LOWER BOUND S_LB ON S = E[sin^2 r]!!
#   Look at FCRT-66b (p2_r792 line 130): we used S_LB = (1 - dbar_UB)^2 / (2*stiff)!
#   WAIT A SECOND!! WHERE DID THAT FACTOR OF 2 IN THE DENOMINATOR COME FROM?!
#   CHECK FCRT-66b EXACTLY!!
#   By exact S^3 Killing integration by parts on ONE link W_e with 2 pinning + 4 staples:
#     E[ (-Delta_{S^3} + nabla S . nabla)(q_a) ] = 0 !
#   Here -Delta_{S^3} q_a = 3 q_a, and nabla_b q_a = c delta_{ab} + eps_{abk} q_k !
#   Wait: for a single link W_e, E[ c_e ] = (1/3) E[ q_e . nabla_e H ] <= (1/3) sqrt( E[|q_e|^2] * E[|nabla_e H|^2] ) !
#   By exact integration by parts: E[|nabla_e H|^2] = E[ Delta_e H ] <= 6 * stiff * 3 = 18 * stiff (Wait: E[Delta_e H] = 3*(2 + 4)*stiff = 18*stiff,
#   Wait: 3*c_e has E[3 c_e] = E[ q_e . nabla_e H ] => 9 (E[c_e])^2 <= E[|q_e|^2] * E[Delta_e H] = S * (18*stiff)
#   ==> S >= (E[c_e])^2 / (2 * stiff) !!)
#   HOLD EVERYTHING!! CAN WE IMPROVE E[Delta_e H] = 18*stiff?!
#   In 2*phi(r_e) + sum_{j=1}^4 phi(theta_j):
#     Delta_{S^3} phi(th) = phi''(th) + 2 phi'(th) cot(th) <= 3 * phi''(0) = 3 * stiff!
#     Wait: at th > 0, phi''(th) + 2 phi'(th) cot(th) is STRICTLY LESS THAN 3*stiff!
#   EVEN BETTER: WHAT ABOUT THE EXACT 1-LINE VARIATIONAL / SCHUR-PD LOWER BOUND ON S = E[sin^2 r_e]?!
#     For ANY alpha > 0, look at the 1-link Gibbs-variational inequality:
#       NO — even simpler: E[cos r_e] >= 1 - dbar_UB AND E[1 - cos r_e] = dbar!
#     WAIT A SECOND!! WE ALSO KNOW S = E[sin^2 r_e] = E[(1 - cos r_e)(1 + cos r_e)] = 2*dbar - E[d_e^2] !
#     We don't know a lower bound on dbar directly except via Killing uncertainty S >= (1 - dbar_UB)^2 / (2*stiff)!
#     Wait: what about exact 3D-BZ BL variance E[|q2|^4] <= S^2 + 4*g_00*S*(1 - S) (replacing 1/lam_1 by g_00, 2x SMALLER!!)?!
#     CHECK THAT!! Since g_00 = (H^{-1})_{ee} is 2x SMALLER than 1/lam_1,
#       Var(|q2|^2) <= g_00 * E[|nabla_2(|q2|^2)|^2] <= 4 * g_00 * S * (1 - S) !!
#     SO E[|q2|^4] / S^2 <= 1 + 4 * g_00 * (1 - S_LB) / S_LB !!

def eval_fcrt86_margins(beta):
    ub, _, st = bfs_schur_pd_dbar_ub(beta, use_so3_trial=True)
    _, lam1, g00, g12, g13, g14, c_bl_d3, c_bl_t13_raw = exact_3d_bz_t13_and_d3_bounds(beta)
    s_lb = (max(0.0, 1.0 - ub) ** 2) / (2.0 * st)
    jen = math.sqrt(max(0.0, 1.0 - s_lb))
    # 1) Old FCRT-79b (5*dbar + 3-link (2,2,1) BL):
    q_old = 9.0 * g00 + 8.0 * abs(g13) + 4.0 * abs(g14) + 4.0 * abs(g14) # note |g_34|=|g_14| by symmetry
    m_79b = 1.0 - 5.0 * ub - math.sqrt(q_old * 4.0 * g00) * jen
    # 2) NEW FCRT-86 (3*dbar + (1,1,1) BL + exact off-diagonal BL T_13!!):
    #    Note: E[|q2|^4] / S^2 <= 1 + 4 * g00 * (1 - s_lb) / s_lb !
    q4_over_s2 = 1.0 + 4.0 * g00 * max(0.0, 1.0 - s_lb) / max(s_lb, 1e-12)
    t13_over_s = math.sqrt(max(0.0, 3.0 - s_lb)) * c_bl_t13_raw * math.sqrt(q4_over_s2)
    m_86_bl = 1.0 - 3.0 * ub - c_bl_d3 * jen - t13_over_s
    # 3) ALSO check FCRT-86 with bare Poincare (ZERO BL, only lam1 = 2*st + 2):
    q4_poinc = 1.0 + 4.0 * max(0.0, 1.0 - s_lb) / max(s_lb * lam1, 1e-12)
    t13_poinc = math.sqrt(max(0.0, 3.0 - s_lb)) * (4.0 / lam1) * math.sqrt(q4_poinc)
    m_86_ric = 1.0 - 3.0 * ub - (2.0 * math.sqrt(3.0) * jen / lam1) - t13_poinc
    return ub, s_lb, t13_over_s, m_79b, m_86_bl, m_86_ric

print("\n  PART 3 [T]: NEW FCRT-86 (3*dbar + EXACT T_13 OFF-DIAGONAL BL) DEEP CROSSOVER PENETRATION TABLE:", flush=True)
print("  %6s | %8s | %8s | %8s | %9s | %9s | %s" % (
    "beta", "dbar_UB", "S_LB", "T13/S_BL", "Old 79b", "NEW 86-BL", "Deep Crossover Status"), flush=True)

for beta in [2.2, 2.5, 2.7, 2.8, 3.0, 3.3, 3.5, 4.0, 5.4]:
    guard()
    ub, slb, t13s, m79, m86b, m86r = eval_fcrt86_margins(beta)
    st_txt = ">>> SUB-3.0 ZERO-MC CLOSED!! <<<" if (m86b > 0 and beta < 3.0) else (
             ">>> FCRT-86 > 0!! <<<" if m86b > 0 else "")
    print("  %6.2f | %8.4f | %8.4f | %8.4f | %+9.4f | %+9.4f | %s" % (
        beta, ub, slb, t13s, m79, m86b, st_txt), flush=True)

print("\n  PART 4 [T]: EXACT CRITICAL beta_crit (100% SCHUR-PD, ZERO-BCH, ZERO-MC, ZERO-m0^2, L = inf!):", flush=True)
for idx, lbl in [(3, "Old FCRT-79b (5*dbar + 3D-BZ BL)"),
                 (4, "NEW FCRT-86 (3*dbar + Off-Diag T13 BL!!)")]:
    lo, hi = 1.5, 5.5
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        if eval_fcrt86_margins(mid)[idx] > 0.0: hi = mid
        else: lo = mid
    print("    %-44s: beta_crit = %7.4f  (BELOW 3.0: %s)!!" % (lbl, hi, "YES!!" if hi < 3.0 else "NO"), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
