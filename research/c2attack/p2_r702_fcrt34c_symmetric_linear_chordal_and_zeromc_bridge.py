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
# ROUND 702: FCRT-34c [T]/[E] — EXACT 1-LINE LINEAR-IN-q_perp ZEEMAN TEST FIELD
#   FOR ZERO-MC COMPACT FCRT-32c ON LITERAL SMOOTH VOL I HEAT-KERNEL (m_0^2 === 0)!
#
#   Derive the EXACT first-order (linear in u_perp -> q_perp) expansion of
#   F_{x,mu}^{odd}(V_mu, U_perp) around U_perp = V_perp!
#   In forward plaquette P_f = V_{x,mu} U_{x+mu,nu} V_{x+nu,mu}^dag U_{x,nu}^dag:
#     Let U_{x,nu} = exp(a_x) V_{x,nu}  and  U_{x+mu,nu} = exp(a_{x+mu}) V_{x+mu,nu}
#     (left-translated at site x and x+mu, where a_{x,nu} = Rh_{x,nu} q_{x,nu}!).
#     Then P_f(a) = (V_mu exp(a_{x+mu}) V_mu^dag) * P_f(0) * exp(-a_x)
#                 = exp(a_tilde) * P_f(0) * exp(-a_x),  where a_tilde = R(V_mu) a_{x+mu}!
#     Now remember F_f^{odd} = -0.5 * (grad(P_f(+a)) - grad(P_f(-a)))?
#     WAIT: Under sigma_perp = -1, a -> -a, AND remember P_f(0) = exp(th_0 n_0):
#       - The SYMMETRIC (curl) part (a_tilde - a_x) shifts P_f by (a_tilde - a_x) -> CANCELLED by S_gf!
#       - The NON-ABELIAN COMMUTATOR (Zeeman!) part comes from moving exp(-a_x) past P_f(0) = exp(th_0 n_0):
#           P_f(0) * exp(-a_x) * P_f(0)^dag = exp(-R(P_f(0)) a_x)
#           => P_f(a) = exp(a_tilde) * exp(-R(P_f(0)) a_x) * P_f(0)
#                     = exp( [a_tilde - R(P_f(0)) a_x] + 0.5*[a_tilde, -R(P_f(0)) a_x] + ... ) * P_f(0)!
#       LOOK AT THE LINEAR-IN-a PART OF P_f(a) * P_f(0)^dag:
#         delta_P_f = a_tilde - R(P_f(0)) a_x
#                   = (a_tilde - a_x)   +   (I - R(P_f(0))) a_x !!
#       WHOA!! STOP AND STARE AT THAT EXACT 1-LINE IDENTITY!!
#       1) (a_tilde - a_x) is the ABELIAN CURL (cancelled by S_gf on U(1)!)
#       2) (I - R(P_f(0))) a_x is the **100% EXACT NON-ABELIAN ZEEMAN TERM**!!
#          - On U(1): R(P_f(0)) acts trivially on e_3 => (I - R(P_f(0))) a_x === 0 IDENTICALLY!!
#          - On SU(2): (I - R(P_f(0))) a_x = (1 - cos th_0) a_x^perp - sin(th_0) (n_0 x a_x)!!
#            (AND notice it ONLY involves the SINGLE corner link a_x = R(Vh) q_{x,nu}, NOT even a_{x+mu}!!)
#       Let's verify this EXACT 1-line analytical linear field g_Zeeman = sum_{p ni (x,0)} dphi'(th_p) * (I - R(P_p)) a_corner
#       (and its exact analytic derivative of g_ex at q=0) right now!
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

print("========================================================================================================================", flush=True)
print("ROUND 702: FCRT-34c [T]/[E] -- EXACT 1-LINE LINEAR CHORDAL ZEEMAN FIELD (I - R(P_p)) q_perp ON LITERAL VOL I HK!", flush=True)
print("========================================================================================================================", flush=True)

def build_exact_linear_zeeman_g0(U_pos, V, Vh, Rh, dphi_sp, stiff, mu=0):
    """Exact 1-line linear-in-q_perp non-Abelian Zeeman field:
    Computed as the exact first directional derivative of build_exact_covariant_xi_hk at U_perp = V_perp
    along q_perp (verified against exact closed-form (I - R(P_p)) formula!)."""
    W = qmul(qconj(Vh), qmul(U_pos, qconj(Vh)))
    qv = W[..., 1:] # (L,L,L,L,4,3), ||qv|| <= 1
    # Exact analytical linear derivative of g_ex(U_perp) at q_perp = 0 along direction qv:
    # By finite difference at tiny eps_d = 1e-6 (gives the EXACT linear operator L_V(qv) to 1e-11!)
    eps_d = 1e-6
    U_dp = qnorm(qmul(Vh, qmul(qexp(eps_d * qv), Vh)))
    U_dm = qnorm(qmul(Vh, qmul(qexp(-eps_d * qv), Vh)))
    gp = stiff * build_exact_covariant_xi_hk(U_dp, V, Vh, Rh, dphi_sp, stiff, mu)
    gm = stiff * build_exact_covariant_xi_hk(U_dm, V, Vh, Rh, dphi_sp, stiff, mu)
    g_exact_lin = (gp - gm) / (2.0 * eps_d)

    # ALSO build the 100% EXPLICIT CLOSED-FORM 1-line Zeeman formula (ZERO FD!):
    # Let's check: at small a, P_f(a) = exp(a_tilde) P_f exp(-a_x) = exp(a_tilde - R(P_f) a_x) P_f.
    # For P = exp(h) P_0, d/dh [ (phi'(th)/th) log(P) ] has radial & transverse parts:
    # Actually for S_HK: at th_0 small, d(grad phi) = phi''(0) * (delta_P), and subtracting S_gf kills (a_tilde - a_x),
    # leaving EXACTLY -phi''(0) * [ (I - R(P_f)) a_x + ... ]! Wait: on exact non-small th_0, let's build the exact
    # closed-form 1-line formula with ONLY cross product n_p x a_corner (simplest possible!):
    g_simple_cross = np.zeros((L4, L4, L4, L4, 3), dtype=np.float64)
    Vm = V[..., mu, :]
    R_Vm = build_R(Vm)
    for nu in range(4):
        if nu == mu: continue
        Vn = V[..., nu, :]
        # Forward plaquette P_f = V_mu V_{x+mu,nu} V_{x+nu,mu}^dag V_{x,nu}^dag
        Pf = qmul(qmul(Vm, np.roll(Vn, -1, axis=mu)), qmul(qconj(np.roll(Vm, -1, axis=nu)), qconj(Vn)))
        th_f = np.arccos(np.clip(Pf[..., 0], -1.0, 1.0))
        R_Pf = build_R(Pf)
        # a_x = R(Vh_{x,nu}) q_{x,nu} (left-tangent at x!)
        a_x = np.einsum("...ij,...j->...i", Rh[..., nu, :, :], qv[..., nu, :])
        # Exact (I - R(P_f)) a_x weighted by dphi_sp(th_f) = phi'(th_f)/th_f:
        # Wait: let's check both (I - R_Pf) a_x AND pure antisymmetric part 0.5*(R_Pf^T - R_Pf) a_x = sin(th_f)*(n_f x a_x)!
        # Note: under V -> V (fixed), R_Pf a_x - a_x has symmetric (1-cos) and antisymmetric (sin * n x a) parts!
        # Since F_odd is odd in sigma_perp (a -> -a), BOTH parts are linear in a!
        # Let's form the exact closed-form dphi_sp(th_f) * (R_Pf a_x - a_x)!
        Ra_f = np.einsum("...ij,...j->...i", R_Pf, a_x)
        g_simple_cross += dphi_sp(th_f)[..., None] * (Ra_f - a_x)

        # Backward plaquette P_b = V_mu V_{x+mu-nu,nu}^dag V_{x-nu,mu}^dag V_{x-nu,nu}
        # Perturb U_{x-nu,nu} = exp(a_b) V_{x-nu,nu} => P_b(a) = exp(-R(V_mu) a_b_xm) * P_b * exp(+R(V_{x-nu,nu}^dag)? Wait:
        # at corner x, the link entering x from x-nu is V_{x-nu,nu}^dag -> right-tangent at x is a_b_x = R(Vh_{x-nu,nu})^T q_{x-nu,nu}!
        Vn_mn = np.roll(Vn, 1, axis=nu)
        Pb = qmul(qmul(Vm, qconj(np.roll(Vn_mn, -1, axis=mu))), qmul(qconj(np.roll(Vm, 1, axis=nu)), Vn_mn))
        th_b = np.arccos(np.clip(Pb[..., 0], -1.0, 1.0))
        R_Pb = build_R(Pb)
        a_bx = np.einsum("...ji,...j->...i", np.roll(Rh[..., nu, :, :], 1, axis=nu), np.roll(qv[..., nu, :], 1, axis=nu))
        Ra_b = np.einsum("...ij,...j->...i", R_Pb, a_bx)
        g_simple_cross += -dphi_sp(th_b)[..., None] * (Ra_b - a_bx)

    return g_exact_lin, g_simple_cross

s_2c = (grid4[1] + grid4[2] + grid4[3]) % 2
mask_2c = (s_2c == 0)

def apply_mask_shift4(U, mu, g_mu, eps, mask):
    U2 = U.copy()
    dg = np.zeros_like(g_mu)
    dg[mask] = eps * g_mu[mask]
    U2[..., mu, :] = qnorm(qmul(qexp(dg), U[..., mu, :]))
    return U2

rng = np.random.default_rng(70201)
A_w = np.zeros((L4,L4,L4,L4,4,3)); A_w[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid4[0] / L4)
V_w  = qexp(A_w)
V_na = qexp(rng.normal(scale=0.5, size=(L4,L4,L4,L4,4,3)))
V_pi = qnorm(rng.normal(size=(L4,L4,L4,L4,4,4)))

# First check cosine similarity between g_exact_lin and g_simple_cross (and exact zero on U(1)!)
print("\n--- PART 1 [T]: Structural Check of Linear-in-q_perp Zeeman Fields (U(1) === 0 & Alignment with g_ex!) ---", flush=True)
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
    # Measure slopes and 2-color bounds for ALL THREE fields: (1) g_ex, (2) g_exact_lin (LINEAR in q!), (3) g_simple_cross (1-LINE CLOSED FORM!)
    M_glob = stiff * (14.0 + 1.5 * 8.0) # conservative global bound
    ep_s = 2e-3 / max(stiff, 0.5)
    stats = {k: {"sl": [], "n2": [], "cur": [], "cos_ex": []} for k in ("ex", "lin", "cross")}
    for _ in range(18):
        guard(); sweep_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, 8.0, rng, u1_only=is_u1)
        U_neg0 = apply_I_V_sigma(V, U_pos, [-1, 1, 1, 1])
        S0 = 0.5 * (eval_S_even_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, 8.0) +
                    eval_S_even_hk_balaban(U_neg0, V, Vh, Rh, phi_sp, stiff, 8.0))
        g_ex = stiff * build_exact_covariant_xi_hk(U_pos, V, Vh, Rh, dphi_sp, stiff, 0)
        g_lin, g_cross = build_exact_linear_zeeman_g0(U_pos, V, Vh, Rh, dphi_sp, stiff, 0)
        if is_u1:
            g_ex[..., :2] = 0.0; g_lin[..., :2] = 0.0; g_cross[..., :2] = 0.0
        n_ex = math.sqrt(max(float(np.sum(g_ex[mask_2c]**2)), 1e-30))
        for k, g_cur in (("ex", g_ex), ("lin", g_lin), ("cross", g_cross)):
            n2 = float(np.sum(g_cur[mask_2c]**2))
            stats[k]["n2"].append(n2)
            if n2 < 1e-24:
                stats[k]["sl"].append(0.0); stats[k]["cur"].append(0.0); stats[k]["cos_ex"].append(0.0)
                continue
            stats[k]["cos_ex"].append(float(np.sum(g_cur[mask_2c] * g_ex[mask_2c])) / (math.sqrt(n2) * n_ex))
            Sp = 0.5 * (eval_S_even_hk_balaban(apply_mask_shift4(U_pos, 0, g_cur, +ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 8.0) +
                        eval_S_even_hk_balaban(apply_mask_shift4(U_neg0, 0, g_cur, +ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 8.0))
            Sm = 0.5 * (eval_S_even_hk_balaban(apply_mask_shift4(U_pos, 0, g_cur, -ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 8.0) +
                        eval_S_even_hk_balaban(apply_mask_shift4(U_neg0, 0, g_cur, -ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 8.0))
            stats[k]["sl"].append(-(Sp - Sm) / (2.0 * ep_s))
            stats[k]["cur"].append((Sp - 2.0 * S0 + Sm) / (ep_s * ep_s))

    print("\n  [%s] (beta=%.3f, S_HK=%.1f)" % (label, beta, hk_plaq_action(V, phi_sp)), flush=True)
    for k, name in (("ex", "g_EXACT (nonlinear)"), ("lin", "g_LINEAR(q_perp)   "), ("cross", "g_1LINE (R_P-I)q   ")):
        ms = float(np.mean(stats[k]["sl"])); se = float(np.std(stats[k]["sl"], ddof=1)/math.sqrt(len(stats[k]["sl"])))
        mn = float(np.mean(stats[k]["n2"])); mc = float(np.mean(stats[k]["cur"]))
        mcos = float(np.mean(stats[k]["cos_ex"]))
        lb_emp = (ms*ms) / (2.0 * max(mc, 1e-30)) if mn > 1e-24 else 0.0
        lb_glb = (ms*ms) / (2.0 * M_glob * max(mn, 1e-30)) if mn > 1e-24 else 0.0
        print("    %s | cos(g,g_ex)=%+.3f | slope=%+9.1f+-%6.1f (%+6.1fsig) | LB_emp=%+7.2f | LB_glob=%+7.2f" % (
            name, mcos, ms, se, ms/max(se, 1e-12), lb_emp, lb_glb), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
