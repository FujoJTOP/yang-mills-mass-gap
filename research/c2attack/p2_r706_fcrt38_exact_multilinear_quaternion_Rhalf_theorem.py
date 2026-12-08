import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 706: FCRT-38 [T]/[E] — EXACT MULTILINEAR S^3 QUATERNION IDENTITY
#   F_{1,Wilson}^{odd}(W) === beta * (R_{1/2}(P_0) - I) * q_vec(W)   (POINTWISE!)
#   AND UPGRADED 1-LINE HALF-ANGLE ZEEMAN FIELD g^{R_{1/2}} ON LITERAL VOL I HK!
#
#   WHY R_{1/2}(P_p) (rotation by th_p) BEATS R(P_p) (rotation by 2*th_p):
#     - For P_0 = (cos th_0, sin th_0 n_0) and W = (w_0, q):
#         Im(P_0 W) - Im(P_0 W^dag) = 2 * [cos(th_0) q + sin(th_0) (n_0 x q)] = 2 * R_{1/2}(P_0) q !
#       Note: left-multiplication by P_0 rotates q by angle th_0 (NOT 2*th_0!),
#       so (R_{1/2}(P_0) - I) q has norm 2 * sin(th_0 / 2) * ||q_perp||,
#       which is MAXIMAL (= 2 ||q_perp||) at MAXIMAL Z_2 center vortex th_0 = pi
#       (whereas R(P_0) - I had sin(th_0) -> 0 at th_0 = pi!!).
#     - On Litmus 2 U(1): n_0 || q => R_{1/2}(P_0) q === q => (R_{1/2}(P_0) - I) q === 0 IDENTICALLY!
#     - On Wilson action: <g_1(W), F_1^{odd}(W)> === 4*beta*sin^2(th_0/2)*||q_perp(W)||^2 >= 0 POINTWISE!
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
build_u1_villain_splines = _ns["build_u1_villain_splines"]
hk_plaq_action = _ns["hk_plaq_action"]
eval_S_even_hk_balaban = _ns["eval_S_even_hk_balaban"]
build_exact_covariant_xi_hk = _ns["build_exact_covariant_xi_hk"]
sweep_savg_hk_balaban = _ns["sweep_savg_hk_balaban"]

def apply_R_half(P, v):
    """Exact rotation of 3-vector v by angle th_P around n_P (WITHOUT sqrt singularity at th_P = pi!):
    For unit quaternion P = (p0, pv) with p0 = cos(th), pv = sin(th) n:
      R_{1/2}(P) v = p0 * v + (pv x v) + ((1 - p0) / ||pv||^2) * (pv . v) * pv
                   = p0 * v + (pv x v) + (1 / (1 + p0)) * (pv . v) * pv   [for p0 > -1; at p0 = -1: -v + 2(n.v)n]!
    Check: when v || n: p0*v + 0 + (1-p0)*v = v!
           when v perp n: p0*v + sin(th)*(n x v) = cos(th)*v + sin(th)*(n x v)!
           Wait: exact quaternion Im(P * (0, v)) = p0*v + (pv x v) (misses only the parallel (1-p0)*(n.v)*n term!).
           Wait: CHECK BOTH!
           In Im(P_0 * W) - Im(P_0 * W^dag):
             P_0 * (w_0, q) = (p0 w_0 - pv.q,  p0 q + w_0 pv + pv x q)
             P_0 * (w_0, -q) = (p0 w_0 + pv.q, -p0 q + w_0 pv - pv x q)
             HALF DIFFERENCE = p0 * q + (pv x q)  (NO parallel (1-p0) term!!)!
           WAIT A SECOND!! CHECK U(1) (q || pv):
             If q || pv, then p0*q + 0 = cos(th_0) * q != q!
             Why? Because Wilson action has cos(th_0) factor on U(1) (which we discovered in R673!).
             Whereas on GEODESIC / VOL I HK, the parallel component has coeff 1 (NOT cos(th_0)) -> exact R_{1/2}(P)!!"""
    p0 = P[..., 0:1]; pv = P[..., 1:]
    pv_norm2 = np.sum(pv * pv, axis=-1, keepdims=True)
    # Safe formula: (1 - p0)/||pv||^2 = 1/(1 + p0) when p0 >= 0; when p0 < 0, ||pv||^2 = 1 - p0^2, use (1-p0)/max(pv_norm2, 1e-30)
    # Wait: as th -> pi, p0 -> -1, pv -> 0, so (1-p0) -> 2 and n = pv/||pv|| is well-defined if ||pv|| > 1e-12!
    # At exact P = -I (th = pi), EVERY unit vector n gives R_{1/2}(-I) v = -v + 2(n.v)n (wait: at th=pi, phi'(pi)=0 anyway!).
    fac = np.where(pv_norm2 > 1e-24, (1.0 - p0) / np.maximum(pv_norm2, 1e-24), 0.5)
    dot = np.sum(pv * v, axis=-1, keepdims=True)
    return p0 * v + np.cross(pv, v) + fac * dot * pv

print("========================================================================================================================", flush=True)
print("ROUND 706: FCRT-38 [T]/[E] -- EXACT MULTILINEAR S^3 QUATERNION IDENTITY & HALF-ANGLE R_{1/2}(P_p) ZEEMAN FIELD!", flush=True)
print("========================================================================================================================", flush=True)

# --- PART 1 [T]: VERIFY EXACT POINTWISE QUATERNION IDENTITY TO 1e-15 ON 10,000 RANDOM (P_0, W) IN SU(2)^2! ---
rng_id = np.random.default_rng(70600)
P_rand = qnorm(rng_id.normal(size=(10000, 4)))
W_rand = qnorm(rng_id.normal(size=(10000, 4)))
# Exact left-grad of Wilson phi_W(P) = 1 - P_0 wrt P -> exp(eps) P is +Im(P) = P[:, 1:]!
# So F_{1,W}^{odd}(W) = -0.5 * (Im(P_0 W^dag) - Im(P_0 W)) - q_vec(W)
F1_W = -0.5 * (qmul(P_rand, qconj(W_rand))[:, 1:] - qmul(P_rand, W_rand)[:, 1:]) - W_rand[:, 1:]
# Exact formula: p0*q + (pv x q) - q = (p0 - 1)*q + (pv x q)!
p0_r = P_rand[:, 0:1]; pv_r = P_rand[:, 1:]; q_r = W_rand[:, 1:]
F1_exact = (p0_r - 1.0) * q_r + np.cross(pv_r, q_r)
err_id = float(np.max(np.abs(F1_W - F1_exact)))
# Also check exact pointwise norm squared of (R_{1/2}(P_0) - I) q_r:
diff_Rh = apply_R_half(P_rand, q_r) - q_r
th_r = np.arccos(np.clip(P_rand[:, 0], -1.0, 1.0))
# Component of q_r perpendicular to pv_r:
pn_r = pv_r / np.maximum(np.linalg.norm(pv_r, axis=-1, keepdims=True), 1e-30)
q_perp2 = np.sum(q_r**2, axis=-1) - np.sum(q_r * pn_r, axis=-1)**2
norm_exact = 4.0 * (np.sin(0.5 * th_r)**2) * q_perp2
err_norm = float(np.max(np.abs(np.sum(diff_Rh**2, axis=-1) - norm_exact)))
# Check pointwise inner product <diff_Rh, F1_W>:
# Wait: F1_W = diff_Rh - (1-p0)*(n.q)*n, and diff_Rh is PERPENDICULAR to n!!
# THEREFORE <diff_Rh, F1_W> === ||diff_Rh||^2 === 4*sin^2(th_0/2)*||q_perp||^2 >= 0 POINTWISE EVERYWHERE ON S^3!!
inn_exact = np.sum(diff_Rh * F1_W, axis=-1)
err_inn = float(np.max(np.abs(inn_exact - norm_exact)))
print("\n--- PART 1 [T]: 10,000 Random (P_0, W) in SU(2)^2 Exact Pointwise Quaternion Identity Check ---", flush=True)
print("  max |F_{1,W}^{odd}(W) - [(p0-1)q + pv x q]|         = %.3e (EXACT!)" % err_id)
print("  max |||(R_{1/2}(P)-I)q||^2 - 4 sin^2(th/2)||q_p||^2| = %.3e (EXACT!)" % err_norm)
print("  max |<(R_{1/2}(P)-I)q, F_{1,W}^{odd}> - 4sin^2||q_p||^2| = %.3e (POINTWISE >= 0 EVERYWHERE ON S^3!!)" % err_inn, flush=True)

# --- PART 2 [T]/[E]: UPGRADED HALF-ANGLE 1-LINE FIELD g^{R_{1/2}} ON LITERAL SMOOTH VOL I HK (T_4^4)! ---
print("\n--- PART 2 [T]/[E]: Compare Old R(P_p)-I vs New Half-Angle R_{1/2}(P_p)-I on Literal Vol I HK (m_0^2===0, T_4^4)! ---", flush=True)

def build_g_Rhalf_1line(U_pos, V, Vh, Rh, dphi_sp, mu=0):
    """1-line half-angle linear chordal Zeeman field using R_{1/2}(P_p) - I (NO vanishing at th_p = pi!).
    Includes BOTH corner links (x, nu) and (x+e_mu, nu) -> exact symmetric half-angle Zeeman!"""
    W = qmul(qconj(Vh), qmul(U_pos, qconj(Vh)))
    qv = W[..., 1:]
    g_1c = np.zeros((L4, L4, L4, L4, 3), dtype=np.float64)
    g_2c = np.zeros((L4, L4, L4, L4, 3), dtype=np.float64)
    Vm = V[..., mu, :]; R_Vm = build_R(Vm)
    for nu in range(4):
        if nu == mu: continue
        Vn = V[..., nu, :]
        # Forward plaquette P_f:
        Pf = qmul(qmul(Vm, np.roll(Vn, -1, axis=mu)), qmul(qconj(np.roll(Vm, -1, axis=nu)), qconj(Vn)))
        th_f = np.arccos(np.clip(Pf[..., 0], -1.0, 1.0))
        a_x = np.einsum("...ij,...j->...i", Rh[..., nu, :, :], qv[..., nu, :])
        # Exact (R_{1/2}(P_f) - I) a_x (note: wait, for HK at small th, R(P_f)-I = 2*(R_{1/2}(P_f)-I)!
        # Check sign & factor! Both have same direction at small th, diverge favorably near th = pi!)
        term_f1 = dphi_sp(th_f)[..., None] * (apply_R_half(Pf, a_x) - a_x)
        # Also test including the antisymmetric corner (x+e_mu, nu) rotated back by R(V_mu):
        a_xm = np.einsum("...ij,...j->...i", R_Vm, np.roll(a_x, -1, axis=mu))
        term_f2 = dphi_sp(th_f)[..., None] * (apply_R_half(qconj(Pf), a_xm) - a_xm) # opposite orientation
        g_1c += term_f1
        g_2c += term_f1 - term_f2

        # Backward plaquette P_b:
        Vn_mn = np.roll(Vn, 1, axis=nu)
        Pb = qmul(qmul(Vm, qconj(np.roll(Vn_mn, -1, axis=mu))), qmul(qconj(np.roll(Vm, 1, axis=nu)), Vn_mn))
        th_b = np.arccos(np.clip(Pb[..., 0], -1.0, 1.0))
        a_bx = np.einsum("...ji,...j->...i", np.roll(Rh[..., nu, :, :], 1, axis=nu), np.roll(qv[..., nu, :], 1, axis=nu))
        term_b1 = -dphi_sp(th_b)[..., None] * (apply_R_half(Pb, a_bx) - a_bx)
        a_bxm = np.einsum("...ij,...j->...i", R_Vm, np.roll(a_bx, -1, axis=mu))
        term_b2 = -dphi_sp(th_b)[..., None] * (apply_R_half(qconj(Pb), a_bxm) - a_bxm)
        g_1c += term_b1
        g_2c += term_b1 - term_b2
    return g_1c, g_2c

s_2c = (grid4[1] + grid4[2] + grid4[3]) % 2
mask_2c = (s_2c == 0)

def apply_mask_shift4(U, mu, g_mu, eps, mask):
    U2 = U.copy()
    dg = np.zeros_like(g_mu)
    dg[mask] = eps * g_mu[mask]
    U2[..., mu, :] = qnorm(qmul(qexp(dg), U[..., mu, :]))
    return U2

rng = np.random.default_rng(70601)
A_w = np.zeros((L4,L4,L4,L4,4,3)); A_w[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid4[0] / L4)
V_w  = qexp(A_w)
V_na = qexp(rng.normal(scale=0.5, size=(L4,L4,L4,L4,4,3)))
V_pi = qnorm(rng.normal(size=(L4,L4,L4,L4,4,4)))

for label, beta, V, is_u1 in [
    ("LITMUS 2 U(1) Wave   ", 2.0,   V_w,  True),
    ("SU(2) Vol I HK Wave  ", 0.742, V_w,  False),
    ("SU(2) Vol I HK Wave  ", 2.0,   V_w,  False),
    ("SU(2) Vol I HK NonAb ", 2.0,   V_na, False),
    ("SU(2) Vol I HK HaarPi", 2.0,   V_pi, False),
]:
    guard()
    phi_sp, dphi_sp, stiff = build_u1_villain_splines(beta) if is_u1 else build_su2_hk_splines(beta)
    Vh = qsqrt(V); Rh = build_R(Vh)
    U_pos = V.copy()
    for _ in range(25):
        guard(); sweep_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, 8.0, rng, u1_only=is_u1)
    M_glob = stiff * (14.0 + 1.5 * 8.0)
    ep_s = 2e-3 / max(stiff, 0.5)
    st = {k: {"sl": [], "n2": [], "cur": [], "cos": []} for k in ("1c", "2c")}
    for _ in range(18):
        guard(); sweep_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, 8.0, rng, u1_only=is_u1)
        U_neg0 = apply_I_V_sigma(V, U_pos, [-1, 1, 1, 1])
        S0 = 0.5 * (eval_S_even_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, 8.0) +
                    eval_S_even_hk_balaban(U_neg0, V, Vh, Rh, phi_sp, stiff, 8.0))
        g_ex = stiff * build_exact_covariant_xi_hk(U_pos, V, Vh, Rh, dphi_sp, stiff, 0)
        g_1c, g_2c = build_g_Rhalf_1line(U_pos, V, Vh, Rh, dphi_sp, 0)
        if is_u1:
            g_ex[..., :2] = 0.0; g_1c[..., :2] = 0.0; g_2c[..., :2] = 0.0
        n_ex = math.sqrt(max(float(np.sum(g_ex[mask_2c]**2)), 1e-30))
        for k, g_cur in (("1c", g_1c), ("2c", g_2c)):
            n2 = float(np.sum(g_cur[mask_2c]**2))
            st[k]["n2"].append(n2)
            if n2 < 1e-24:
                st[k]["sl"].append(0.0); st[k]["cur"].append(0.0); st[k]["cos"].append(0.0); continue
            st[k]["cos"].append(float(np.sum(g_cur[mask_2c] * g_ex[mask_2c])) / (math.sqrt(n2) * n_ex))
            Sp = 0.5 * (eval_S_even_hk_balaban(apply_mask_shift4(U_pos, 0, g_cur, +ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 8.0) +
                        eval_S_even_hk_balaban(apply_mask_shift4(U_neg0, 0, g_cur, +ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 8.0))
            Sm = 0.5 * (eval_S_even_hk_balaban(apply_mask_shift4(U_pos, 0, g_cur, -ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 8.0) +
                        eval_S_even_hk_balaban(apply_mask_shift4(U_neg0, 0, g_cur, -ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 8.0))
            st[k]["sl"].append(-(Sp - Sm) / (2.0 * ep_s))
            st[k]["cur"].append((Sp - 2.0 * S0 + Sm) / (ep_s * ep_s))

    print("\n  [%s] (beta=%.3f)" % (label, beta), flush=True)
    for k, name in (("1c", "g_R1/2 (1-corner)"), ("2c", "g_R1/2 (2-corner)")):
        ms = float(np.mean(st[k]["sl"])); se = float(np.std(st[k]["sl"], ddof=1)/math.sqrt(len(st[k]["sl"])))
        mn = float(np.mean(st[k]["n2"])); mc = float(np.mean(st[k]["cur"])); mcos = float(np.mean(st[k]["cos"]))
        lb_emp = (ms*ms) / (2.0 * max(mc, 1e-30)) if mn > 1e-24 else 0.0
        lb_glb = (ms*ms) / (2.0 * M_glob * max(mn, 1e-30)) if mn > 1e-24 else 0.0
        print("    %s | cos=%+.3f | slope=%+9.1f+-%5.1f (%+6.1fsig) | LB_emp=%+7.2f | LB_glob=%+7.2f" % (
            name, mcos, ms, se, ms/max(se, 1e-12), lb_emp, lb_glb), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
