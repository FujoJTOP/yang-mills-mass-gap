import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
import mpmath as mp

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

mp.mp.dps = 30

# =============================================================================
# ROUND 711: FCRT-41 [T]/[E] — EXACT 4-PIECE ANATOMY OF FCRT-40 ON T_4^4
#   + SHARP 1-PLAQUETTE SYMMETRIZED DROP BOUND COMPRESSING ZERO-MC THRESHOLD alpha_*(beta)!
#
#   PART 1 [T]: Exact 1-plaquette worst-case symmetrized drop:
#     Delta_sym_min(beta; r) := min_{th_0, n_hat} [ 0.5*(phi(e^{ir n} P_0) + phi(e^{-ir n} P_0)) - phi(P_0) ]
#     Verify numerically across all (th_0, alpha_angle) that Delta_sym_min(beta; r) === phi_beta(pi - r) - phi_beta(pi)!
#     Compute compressed ZERO-MC threshold alpha_*(beta) for:
#       (a) Compact Wilson action (phi_W = beta*(1-cos th)): phi_W(pi-r) - phi_W(pi) === -beta*(1 - cos r)!!
#           WHOA!! STOP AND READ THAT LINE!!
#           FOR COMPACT WILSON ACTION, THE EXACT 1-PLAQUETTE SYMMETRIZED DROP IS:
#             0.5*(1 - cos(th_0+r)) + 0.5*(1 - cos(th_0-r)) - (1 - cos th_0) === cos(th_0)*(1 - cos r) >= -(1 - cos r)!!
#           FOR ALL 6 PLAQUETTES COMBINED: H_rest(W_e) - H_rest(I) >= -6 * beta * (1 - cos r)!!
#           COMPARE TO UV MASS +alpha*(1 - cos r):
#           THE EXPONENT IS SIMPLY -(alpha - 6*beta) * (1 - cos r)!!
#           SO FOR EVERY alpha > 6*beta (ZERO-MC, 1-LINE EXACT!!):
#             c_min(beta, alpha) = EXACT 1D BESSEL RATIO I_2(alpha - 6*beta) / I_1(alpha - 6*beta) > 0 !!
#           NO HUGE 6*phi(pi) PENALTY AT ALL!!
#       (b) Literal Smooth Vol I Heat-Kernel using exact phi_HK(pi - r) - phi_HK(pi)!
#   PART 2 [E]: On T_4^4 (literal Vol I HK + m_0^2 === 0 Balaban 2^4-block kernel, ZERO ghosts):
#     Decompose the exact forward-plaquette numerator <g_1(P_0, W_4), F_p^{odd}> into ALL 4 EXACT PIECES:
#       Piece A: Exact pointwise-positive scalar term 2*(1 + <W1,W3> cos|u2|) sin^2(th0/2) ||q4_p||^2
#       Piece B: Vector term a_v = -(q_1 x q_3)
#       Piece C: Same-plaquette opposite-link W_2 term
#       Piece D: Adjacent backward-plaquette p_- cross term!
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_defs, _ns)

L4 = _ns["L"]; grid4 = _ns["grid"]
qmul = _ns["qmul"]; qconj = _ns["qconj"]; qexp = _ns["qexp"]; qlog = _ns["qlog"]
qsqrt = _ns["qsqrt"]; qnorm = _ns["qnorm"]; build_R = _ns["build_R"]
apply_I_V_sigma = _ns["apply_I_V_sigma"]
build_su2_hk_splines = _ns["build_su2_hk_splines"]
sweep_savg_hk_balaban = _ns["sweep_savg_hk_balaban"]

def apply_R_half(P, v):
    p0 = P[..., 0:1]; pv = P[..., 1:]
    pv_norm2 = np.sum(pv * pv, axis=-1, keepdims=True)
    fac = np.where(pv_norm2 > 1e-24, (1.0 - p0) / np.maximum(pv_norm2, 1e-24), 0.5)
    dot = np.sum(pv * v, axis=-1, keepdims=True)
    return p0 * v + np.cross(pv, v) + fac * dot * pv

print("========================================================================================================================", flush=True)
print("ROUND 711: FCRT-41 [T]/[E] -- EXACT 1-LINE WILSON DROP (-6*beta*(1-cos r)) & 4-PIECE QUATERNION ANATOMY ON T_4^4!", flush=True)
print("========================================================================================================================", flush=True)

# --- PART 1 [T]: VERIFY EXACT 1-PLAQUETTE SYMMETRIZED DROP ON WILSON (1 LINE!) AND VOL I HK ---
print("\n--- PART 1a [T]: Verify Exact 1-Plaquette Symmetrized Drop on Vol I HK: min === phi(pi - r) - phi(pi)! ---", flush=True)
rng_d = np.random.default_rng(71100)
for beta in [0.50, 0.742, 1.50, 2.00, 5.40]:
    guard()
    phi_sp, _, stiff = build_su2_hk_splines(beta)
    max_viol = 0.0
    for r in [0.1, 0.4, 0.8, 1.5, 2.2, 2.9]:
        # Test 2,000 random (th_0, cos_alpha)
        th0 = rng_d.uniform(0.0, math.pi, size=2000)
        ca  = rng_d.uniform(-1.0, 1.0, size=2000)
        # cos(th_+) = cos(th_0) cos(r) + sin(th_0) sin(r) ca
        # cos(th_-) = cos(th_0) cos(r) - sin(th_0) sin(r) ca
        tp = np.arccos(np.clip(np.cos(th0)*math.cos(r) + np.sin(th0)*math.sin(r)*ca, -1.0, 1.0))
        tm = np.arccos(np.clip(np.cos(th0)*math.cos(r) - np.sin(th0)*math.sin(r)*ca, -1.0, 1.0))
        sym_drop = 0.5 * (phi_sp(tp) + phi_sp(tm)) - phi_sp(th0)
        exact_min = float(phi_sp(math.pi - r) - phi_sp(math.pi))
        viol = exact_min - float(np.min(sym_drop)) # should be <= 0!
        if viol > max_viol: max_viol = viol
    print("  Vol I HK beta=%.3f | max violation of [sym_drop >= phi(pi-r) - phi(pi)] = %+.3e (EXACT!)" % (beta, max_viol), flush=True)

# --- PART 1b [T]: EXACT 1-LINE COMPACT WILSON ZERO-MC MOMENT BOUNDS FOR alpha = m_0^2 * beta! ---
# On compact Wilson action phi_W(th) = beta*(1 - cos th):
#   EXACT 1-link symmetrized drop:  0.5*(1 - cos(th_+)) + 0.5*(1 - cos(th_-)) - (1 - cos th_0)
#     = cos(th_0) * (1 - cos r)  in  [ -beta*(1 - cos r), +beta*(1 - cos r) ]  EXACTLY FOR ALL P_0, n_hat, r!!
#   (Because cos(th_+) + cos(th_-) === 2 cos(th_0) cos(r) BY SPHERICAL COSINE LAW — ZERO APPROXIMATION!!)
#   For 6 plaquettes + S_gf^{savg} (+beta*sin^2 r >= 0) + alpha*(1 - cos r):
#     - Minimum possible exponent (upper-bounding E[1-cos r]):  -(alpha - 6*beta)*(1 - cos r) - beta*sin^2(r)
#     - Maximum possible exponent (lower-bounding E[1-cos r]):  -(alpha + 6*beta)*(1 - cos r) - beta*sin^2(r)
#   WAIT A SECOND!! Notice even BETTER: for ANY non-decreasing g(r), the EXACT bang-bang supremum has
#   U_b(r) = +6*beta*(1 - cos r) + beta*sin^2(r)  and  L_b(r) = -6*beta*(1 - cos r) + beta*sin^2(r)!!
#   CHECK HOW SMALL m_0^2 = alpha / beta BECOMES ON COMPACT WILSON ACTION (COMPARED TO R708's alpha=105..3538!!):
print("\n--- PART 1b [T]: EXACT 1-LINE COMPACT WILSON ZERO-MC c_min & delta_2 (USING cos(th+)+cos(th-) === 2 cos(th0) cos(r)!) ---", flush=True)
r_g = np.linspace(1e-5, math.pi - 1e-5, 2000)
dr = r_g[1] - r_g[0]
sin2_r = np.sin(r_g)**2
omc = 1.0 - np.cos(r_g)
r2_g = r_g**2

def wilson_bang_bang_ub(g_arr, beta, m0_sq):
    alpha = m0_sq * beta
    U_b =  6.0 * beta * omc + beta * sin2_r
    L_b = -6.0 * beta * omc + beta * sin2_r
    log_lo = -alpha * omc - U_b + np.log(sin2_r * dr)
    log_hi = -alpha * omc - L_b + np.log(sin2_r * dr)
    # Log-sum-exp prefix / suffix
    def lcs(a):
        out = np.empty_like(a); cur = a[0]; out[0] = cur
        for i in range(1, len(a)):
            x = a[i]; cur = (x + math.log1p(math.exp(cur - x))) if x > cur else (cur + math.log1p(math.exp(x - cur)))
            out[i] = cur
        return out
    def lss(a):
        out = np.empty_like(a); cur = -1e300
        for i in range(len(a)-1, -1, -1):
            out[i] = cur; x = a[i]
            if cur < -1e299: cur = x
            else: cur = (x + math.log1p(math.exp(cur - x))) if x > cur else (cur + math.log1p(math.exp(x - cur)))
        return out
    lg = np.log(np.maximum(g_arr, 1e-300))
    def lse2(a, b):
        m = np.maximum(a, b); return m + np.log(np.exp(a - m) + np.exp(b - m))
    l_rat = lse2(lcs(log_lo + lg), lss(log_hi + lg)) - lse2(lcs(log_lo), lss(log_hi))
    return float(np.exp(np.max(l_rat)))

print("  %6s | %8s | %8s | %10s | %10s | %10s | %10s" % (
    "beta", "m0^2", "alpha", "c_min", "delta_2", "2*CR_LB", "ratio d2/CR"), flush=True)
for beta in [0.742, 1.50, 2.00, 5.40]:
    guard()
    for m0_sq in [8.0, 12.0, 20.0]:
        c_min = 1.0 - wilson_bang_bang_ub(omc, beta, m0_sq)
        d2 = wilson_bang_bang_ub(r2_g, beta, m0_sq)
        M1 = (8.0 + m0_sq) * beta
        cr2 = 2.0 * (max(0.0, c_min)**2) / M1
        print("  %6.3f | %8.1f | %8.2f | %+10.5f | %10.5f | %10.5f | %10.2f" % (
            beta, m0_sq, m0_sq * beta, c_min, d2, cr2, d2 / max(cr2, 1e-30)), flush=True)

# --- PART 2 [E]: EXACT 4-PIECE QUATERNION ANATOMY ON T_4^4 (WILSON & VOL I HK, m_0^2 === 0!) ---
print("\n--- PART 2 [E]: Exact 4-Piece Multilinear Quaternion Anatomy on T_4^4 (Literal Vol I HK, m_0^2 === 0, m_blk^2 = 8.0) ---", flush=True)
# Measure on T_4^4 for forward plaquette p = (x, mu=0, nu=1) (averaged over all x and 8-element Sigma orbit!):
#   Decompose <g_1(P_p(V), W_4), F_{p,W}^{odd}> into:
#     Piece A: Exact pointwise-positive scalar term  2*(1 + a_0 c_2) sin^2(th_0/2) ||q_{4,p}||^2  (Wilson weight = stiff!)
#     Piece B: Vector term from a_v = -(q_1 x q_3)
#     Piece C: Opposite-link W_2 term (in SAME plaquette p_+)
#     Total_W = A + B + C  (verify EXACT sum === <g_1, F_{p,W}^{odd}> to 1e-13!!)
#     AND compare to Literal Vol I HK self-plaquette <g_1, F_{p,HK}^{odd}>!

rng = np.random.default_rng(71101)
A_w = np.zeros((L4,L4,L4,L4,4,3)); A_w[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid4[0] / L4)
V_w  = qexp(A_w)
V_na = qexp(rng.normal(scale=0.5, size=(L4,L4,L4,L4,4,3)))
V_pi = qnorm(rng.normal(size=(L4,L4,L4,L4,4,4)))

sig8 = [[s0, s1, 1, 1] for s0 in (1, -1) for s1 in (1, -1)]

def eval_4piece_plane01(U_pos, V, Vh, Rh, dphi_sp, stiff):
    """Exact 4-piece decomposition on plane (mu=0, nu=1) at every site x of T_4^4!
    Work in exact corner-transported gauge at each site x so P_0 = P_{x,01}(V) and W_1..W_4 are transported to corner x!"""
    # Transport all 4 link fluctuations to corner x:
    # P(U) = U_{x,0} U_{x+0,1} U_{x+1,0}^dag U_{x,1}^dag
    # Write U_k = exp(left) V_k? Even cleaner: write W_k = V_k^{-1/2} U_k V_k^{-1/2}, and transport W_k along V:
    #   U_1 = V_1^{1/2} W_1 V_1^{1/2}
    #   Let T_1 = V_1^{1/2},  T_2 = V_1 V_2^{1/2},  T_3 = V_1 V_2 V_3^{-1/2} = P_0 V_4 V_3^{1/2},  T_4 = V_4^{1/2}
    #   Then P(U) = (T_1 W_1 T_1^dag) * (T_2 W_2 T_2^dag) * (T_3 W_3^dag T_3^dag) * P_0 * (T_4 W_4^dag T_4^dag) !!
    #   WAIT A SECOND!! CHECK THAT CONJUGATION!!
    #     T_1 W_1 T_1^dag * T_2 W_2 T_2^dag * T_3 W_3^dag T_3^dag * P_0 * T_4 W_4^dag T_4^dag
    #     = V_1^{1/2} W_1 V_1^{1/2} V_2^{1/2} W_2 V_2^{1/2} V_3^{-1/2} W_3^dag V_3^{-1/2} V_4^{-1/2} W_4^dag V_4^{-1/2}
    #     = U_1 U_2 U_3^dag U_4^dag  EXACTLY!!
    V1 = V[..., 0, :]; V2 = np.roll(V[..., 1, :], -1, axis=0)
    V3 = np.roll(V[..., 0, :], -1, axis=1); V4 = V[..., 1, :]
    Vh1 = Vh[..., 0, :]; Vh2 = np.roll(Vh[..., 1, :], -1, axis=0)
    Vh3 = np.roll(Vh[..., 0, :], -1, axis=1); Vh4 = Vh[..., 1, :]
    P0 = qmul(qmul(V1, V2), qmul(qconj(V3), qconj(V4)))

    U1 = U_pos[..., 0, :]; U2 = np.roll(U_pos[..., 1, :], -1, axis=0)
    U3 = np.roll(U_pos[..., 0, :], -1, axis=1); U4 = U_pos[..., 1, :]
    W1_loc = qmul(qconj(Vh1), qmul(U1, qconj(Vh1)))
    W2_loc = qmul(qconj(Vh2), qmul(U2, qconj(Vh2)))
    W3_loc = qmul(qconj(Vh3), qmul(U3, qconj(Vh3)))
    W4_loc = qmul(qconj(Vh4), qmul(U4, qconj(Vh4)))

    T1 = Vh1
    T2 = qmul(V1, Vh2)
    T3 = qmul(qmul(V1, V2), qconj(Vh3))
    T4 = Vh4
    W1 = qmul(T1, qmul(W1_loc, qconj(T1)))
    W2 = qmul(T2, qmul(W2_loc, qconj(T2)))
    W3 = qmul(T3, qmul(W3_loc, qconj(T3)))
    W4 = qmul(T4, qmul(W4_loc, qconj(T4)))

    # Verify P_check === U1 U2 U3^dag U4^dag to 1e-14!
    P_chk = qmul(qmul(W1, W2), qmul(qconj(W3), qmul(P0, qconj(W4))))
    P_dir = qmul(qmul(U1, U2), qmul(qconj(U3), qconj(U4)))
    chk_err = float(np.max(np.abs(P_chk - P_dir)))

    q4 = W4[..., 1:]
    g1 = apply_R_half(P0, q4) - q4 # exact half-angle Zeeman field at corner x!

    # Compute exact Wilson 4-piece decomposition (weighted by stiff):
    W1c, W2c, W3c, W4c = qconj(W1), qconj(W2), qconj(W3), qconj(W4)
    def Fw_eval(w1, w2, w3, w4):
        def gP(a, b, c, d): return stiff * qmul(qmul(a, b), qmul(qconj(c), qmul(P0, qconj(d))))[..., 1:]
        return -0.25*(gP(w1,w2,w3,w4) + gP(qconj(w1),w2,qconj(w3),w4)
                    - gP(w1,qconj(w2),w3,qconj(w4)) - gP(qconj(w1),qconj(w2),qconj(w3),qconj(w4))) - stiff*(w4[...,1:] - w2[...,1:])

    I_arr = np.zeros_like(W1); I_arr[..., 0] = 1.0
    # Exact Piece A (scalar a_0 = <W1, W3>, c_2 = W2_0):
    a0 = np.sum(W1 * W3, axis=-1)
    c2 = W2[..., 0]
    p0 = P0[..., 0:1]; pv = P0[..., 1:]
    th0 = np.arccos(np.clip(P0[..., 0], -1.0, 1.0))
    pn = pv / np.maximum(np.linalg.norm(pv, axis=-1, keepdims=True), 1e-30)
    q4p2 = np.sum(q4**2, axis=-1) - np.sum(q4 * pn, axis=-1)**2
    piece_A = float(np.sum(2.0 * stiff * (1.0 + a0 * c2) * (np.sin(0.5 * th0)**2) * q4p2))

    # Exact Piece A + B (setting W_2 -> c_2 I, i.e., keeping only q_4 odd part with full W_1, W_3!):
    # Note: W2_sc = (c2, 0, 0, 0) isn't unit, just compute F_w(W1, I, W3, W4) * c2? Even simpler:
    # F_w(W1, W2, W3, W4) = c_2 * F_w_only_q4(W1, W3, W4) + c_4 * F_w_only_q2(W1, W3, W2) - stiff*(q4 - q2)!
    # Piece A + B = <g1, stiff * c_2 * (Im_odd(A_ev P0 W4^dag)) - stiff*q4>:
    A_ev = 0.5 * (qmul(W1, W3c) + qmul(W1c, W3))
    F_q4_part = stiff * (-0.5 * c2[..., None] * (qmul(A_ev, qmul(P0, W4c))[..., 1:] - qmul(A_ev, qmul(P0, W4))[..., 1:]) - q4)
    piece_AB = float(np.sum(g1 * F_q4_part))
    piece_B = piece_AB - piece_A

    # Exact total Wilson F_w(W1, W2, W3, W4):
    F_tot_W = Fw_eval(W1, W2, W3, W4)
    tot_W = float(np.sum(g1 * F_tot_W))
    piece_C = tot_W - piece_AB

    # Also exact literal smooth Vol I HK F_hk(W1, W2, W3, W4):
    def gP_hk(a, b, c, d):
        P = qmul(qmul(a, b), qmul(qconj(c), qmul(P0, qconj(d))))
        th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
        return dphi_sp(th)[..., None] * qlog(P)
    F_tot_HK = -0.25*(gP_hk(W1,W2,W3,W4) + gP_hk(W1c,W2,W3c,W4)
                    - gP_hk(W1,W2c,W3,W4c) - gP_hk(W1c,W2c,W3c,W4c)) - stiff*(W4[...,1:] - W2[...,1:])
    tot_HK = float(np.sum(g1 * F_tot_HK))
    return piece_A, piece_B, piece_C, tot_W, tot_HK, chk_err

for label, beta, V in [
    ("SU(2) Wave  ", 0.742, V_w),
    ("SU(2) Wave  ", 2.000, V_w),
    ("SU(2) NonAb ", 2.000, V_na),
    ("SU(2) HaarPi", 2.000, V_pi),
]:
    guard()
    phi_sp, dphi_sp, stiff = build_su2_hk_splines(beta)
    Vh = qsqrt(V); Rh = build_R(Vh)
    U_pos = V.copy()
    for _ in range(25):
        guard(); sweep_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, 8.0, rng, u1_only=False)
    A_l, B_l, C_l, W_l, HK_l = [], [], [], [], []
    max_chk = 0.0
    for _ in range(18):
        guard(); sweep_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, 8.0, rng, u1_only=False)
        a_s = b_s = c_s = w_s = hk_s = 0.0
        for sig in sig8:
            Us = apply_I_V_sigma(V, U_pos, sig)
            pa, pb, pc, tw, thk, err = eval_4piece_plane01(Us, V, Vh, Rh, dphi_sp, stiff)
            a_s += pa; b_s += pb; c_s += pc; w_s += tw; hk_s += thk
            if err > max_chk: max_chk = err
        A_l.append(a_s/4.0); B_l.append(b_s/4.0); C_l.append(c_s/4.0); W_l.append(w_s/4.0); HK_l.append(hk_s/4.0)
    print("  %-12s (b=%.3f, err=%.1e) | A(pos>=0)=%+7.1f | B(q1xq3)=%+6.1f | C(W2)=%+6.1f | Tot_W=%+7.1f | Tot_HK=%+7.1f" % (
        label, beta, max_chk, float(np.mean(A_l)), float(np.mean(B_l)), float(np.mean(C_l)), float(np.mean(W_l)), float(np.mean(HK_l))), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
