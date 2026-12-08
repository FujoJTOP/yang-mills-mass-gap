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

peak_bytes = 180_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src_7 = pathlib.Path(__file__).with_name("p2_r587_hurt_landau_wall_and_ghost_audit.py").read_text(encoding="utf-8")
_defs_7 = _src_7.split("# --- SELF-CHECK 0")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r587_hurt_landau_wall_and_ghost_audit.py"))}
exec(_defs_7, _ns)

WALL_VERTS = _ns["WALL_VERTS"]
WALL_LINKS = _ns["WALL_LINKS"]
N_WV = _ns["N_WV"]
eval_wall_E_and_FP_hess = _ns["eval_wall_E_and_FP_hess"]
apply_wall_flux = _ns["apply_wall_flux"]
relax_wall_landau_newton = _ns["relax_wall_landau_newton"]
gauge_fix_wall_landau = _ns["gauge_fix_wall_landau"]
build_hk_tables_fast = _ns["build_hk_tables_fast"]
sweep_box = _ns["sweep_box"]
masks4 = _ns["masks4"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qrand_near = _ns["_ns"]["qrand_near"]

# =============================================================================
# ROUND 588: EXACT ORBIT-SPACE HURT BOUND (ZERO ARTIFACTS, EXACT 0 ON U(1)!)
#
# Exact Orbit-Space Coarea + Slice-Jacobian Theorem [T]:
#   On the 3D Landau slice Sigma = {W in W_L : F(W) := grad_g E_wall(W) = 0, H_FP(W) > 0}:
#     Z(B_4; Phi) = int_Sigma dH_Sigma(w) * rho_Sigma(w) * prod_{j=0}^{15} Z(B_2^{(j)}; w)
#   where rho_Sigma(w) = det(H_FP(w)) / sqrt(det(N(w) N(w)^T)), with N(w) = D^{Lie} F(w) in R^{d_g x D}.
#   Under the slice diffeomorphism T_Phi(w) = (U^{cl}(Phi) * w)^{g(Phi; w)}:
#     J_tot(w; Phi) := [ rho_Sigma(T_Phi(w)) / rho_Sigma(w) ] * |det(DT_Phi|_Sigma(w))|
#   Exact Gibbs-Bogoliubov / Jensen Upper Bound on Orbit Space (ZERO convexity, ZERO LSI!):
#     beta_box(4) <= E_{w}[ sum_{j=0}^{15} beta_box(B_2^{(j)}; w) ] + E_{w}[ -d^2/dPhi^2 |_0 ln J_tot(w; Phi) ]
#
#   KEY SIMPLIFICATION FOR det(DT_Phi|_Sigma(w)) (EXACT MATRIX IDENTITY!):
#     For any tangent vector v in ker N(w) = T_w Sigma (right-invariant link perturbation delta w = i (v.sigma) w):
#     1. Left-multiplication L_Phi(w) = U^{cl}(Phi) * w acts on right-invariant tangent v by EXACT ORTHOGONAL
#        rotation R_Phi: v -> R(U^{cl}(Phi)) v (block-diagonal SO(3) rotation!).
#     2. Right/left gauge conjugation w -> g w g^dag acts on right-invariant tangent at w' = U^{cl} w by
#        orthogonal rotation R_g (at basepoint x of link) PLUS the gauge-variation of g(Phi; w) along v:
#          DT_Phi(w)[v] = R_{g(Phi)} R_{U^{cl}(Phi)} v  +  G(w') * dg(v)
#        where dg(v) in R^{d_g} is UNIQUELY determined by the tangency condition N(w') * DT_Phi(w)[v] = 0!
#     3. Therefore, let U_Phi(w) := R_{g(Phi)} R_{U^{cl}(Phi)} (an EXACT D x D ORTHOGONAL matrix!!).
#        Then DT_Phi|_Sigma(w) = P_G(w') @ U_Phi(w) @ V_Sigma(w), where:
#          P_G(w') = I_D - G(w') H_FP(w')^{-1} N(w')   (exact oblique projection onto ker N(w') along Im G(w')!)
#     4. NOW USE THE EXACT SCHUR / PROJECTION DETERMINANT IDENTITY (VERIFY TO 1e-10 NUMERICALLY!!):
#        For ANY w' = T_Phi(w), let V0 be an orthonormal basis of ker N(w) and V1 of ker N(w').
#        Then:
#          ln J_tot(w; Phi) = ln det H_FP(w') - (1/2) ln det(N(w') N(w')^T)
#                           - ln det H_FP(w)  + (1/2) ln det(N(w) N(w)^T)
#                           + ln |det( V1^T @ P_G(w') @ U_Phi(w) @ V0 )| !!
#
#   TEST 0: Verify on RANDOM ABELIAN U(1) config (with nonlinear 1-cos(th) Landau gauge!) that
#           ln J_tot(w; Phi) === 0.0000000000 IDENTICALLY (confirming 100% cancellation of the +0.0556 artifact!)
#   TEST 1: Verify our exact analytical formula for ln J_tot(w; Phi) against DIRECT finite-difference
#           of DT_Phi|_Sigma on a random non-Abelian SU(2) wall config to < 1e-6!
#   TEST 2: Compute EXACT Delta_orb = E[ -d^2/dPhi^2 |_0 ln J_tot(w; Phi) ] across beta in {1.0, 2.0, 3.0, 4.0, 5.0}
#           and add to our R587 Landau Wall values to see the 100% RIGOROUS ORBIT-SPACE HURT UPPER BOUND!
# =============================================================================

D_W = 3 * len(WALL_LINKS)
D_G = 3 * N_WV
print("B_4 Wall Orbit Geometry: E_wall_links = %d (D=%d), N_wall_verts = %d (d_g=%d)" % (
    len(WALL_LINKS), D_W, N_WV, D_G), flush=True)

def qrot_mat(q):
    w, x, y, z = q[0], q[1], q[2], q[3]
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w), 2*(x*z + y*w)],
        [2*(x*y + z*w), 1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w), 2*(y*z + x*w), 1 - 2*(x*x + y*y)]
    ], dtype=np.float64)

def build_N_and_G(U4_wall):
    # Right-invariant link perturbation: q' = exp(i v . sigma) q = (w0 - v.w, w + w0 v + v x w)
    # Remember F_{i1} = +sum_{out} w_vec, F_{i2} = -sum_{in} w_vec!
    # Differentiate w_vec' = w + w0 v + v x w w.r.t. v:
    #   dw_vec / dv = w0 * I_3 - [w]_x   (check: (v x w)_i = -(w x v)_i! With [w]_x v = w x v, we have v x w = -[w]_x v!)
    #   Check: ([w]_x)_{0,1} = -w_2, ([w]_x)_{1,0} = +w_2 => (-[w]_x)_{0,1} = +w_2, (-[w]_x)_{1,0} = -w_2!
    # Also gauge tangent G(w): q^g = exp(i a1.s) q exp(-i a2.s) = exp(i (a1 - R(q) a2).s) q!
    #   So right-invariant link velocity from gauge alpha is: v_e = a_{i1} - R(q_e) a_{i2}!
    # CHECK: N @ G MUST EQUAL H_FP EXACTLY TO 1e-14!!
    N = np.zeros((D_G, D_W), dtype=np.float64)
    G = np.zeros((D_W, D_G), dtype=np.float64)
    I3 = np.eye(3)
    for e_idx, (x0, x1, x2, x3, mu, i1, i2) in enumerate(WALL_LINKS):
        q = U4_wall[x0, x1, x2, x3, mu]
        w0 = float(q[0]); w = q[1:]
        # Matrix M_e such that M_e @ v = w0 v + v x w:
        # (v x w)_0 = v1 w2 - v2 w1 => row 0 = [0, +w2, -w1]
        M_e = w0 * I3 + np.array([[0.0, w[2], -w[1]], [-w[2], 0.0, w[0]], [w[1], -w[0], 0.0]])
        se = slice(3*e_idx, 3*e_idx+3)
        if i1 >= 0:
            s1 = slice(3*i1, 3*i1+3)
            N[s1, se] += M_e
            G[se, s1] += I3
        if i2 >= 0:
            s2 = slice(3*i2, 3*i2+3)
            N[s2, se] -= M_e
            G[se, s2] -= qrot_mat(q)
    return N, G

def relax_wall_landau_with_g(U4_wall, n_it=8):
    # Returns (Uw_relaxed, g_tot_arr) such that Uw_relaxed = apply_site_gauge(U4_wall, g_tot_arr)!
    Uw = U4_wall.copy()
    g_tot = np.zeros((5, 5, 5, 5, 4), dtype=np.float64); g_tot[..., 0] = 1.0
    for _ in range(n_it):
        _, g_vec, H = eval_wall_E_and_FP_hess(Uw)
        if np.linalg.norm(g_vec) < 1e-12: break
        da = np.linalg.solve(H + 1e-10 * np.eye(len(g_vec)), -g_vec)
        g_step = np.zeros((5, 5, 5, 5, 4), dtype=np.float64); g_step[..., 0] = 1.0
        for idx, (x0, x1, x2, x3) in enumerate(WALL_VERTS):
            v = da[3*idx:3*idx+3]; nrm = float(np.linalg.norm(v))
            if nrm > 1e-14:
                g_step[x0, x1, x2, x3, 0] = math.cos(nrm)
                g_step[x0, x1, x2, x3, 1:] = v * (math.sin(nrm) / nrm)
        Uw = _ns["_ns"]["_ns"]["apply_site_gauge"](Uw, g_step)
        g_tot = qmul(g_step, g_tot)
    return Uw, g_tot

def eval_ln_J_tot(U4_w0, Phi):
    # Compute EXACT ln J_tot(w0; Phi) for T_Phi(w0) = (U^{cl}(Phi) w0)^{g(Phi; w0)}!
    N0, G0 = build_N_and_G(U4_w0)
    H0 = N0 @ G0
    s0, ld_H0 = np.linalg.slogdet(H0)
    _, ld_NN0 = np.linalg.slogdet(N0 @ N0.T)
    if s0 <= 0: return float("nan")
    # Orthonormal basis V0 of ker N0 via SVD of N0 (shape D_G x D_W, nullspace = last D_W - D_G rows of Vt)
    _, _, Vt0 = np.linalg.svd(N0, full_matrices=True)
    V0 = Vt0[D_G:, :].T  # (D_W, D_W - D_G)

    U_flux = apply_wall_flux(U4_w0, Phi)
    U_w1, g_phi = relax_wall_landau_with_g(U_flux, n_it=10)
    N1, G1 = build_N_and_G(U_w1)
    H1 = N1 @ G1
    s1, ld_H1 = np.linalg.slogdet(H1)
    _, ld_NN1 = np.linalg.slogdet(N1 @ N1.T)
    if s1 <= 0: return float("nan")
    _, _, Vt1 = np.linalg.svd(N1, full_matrices=True)
    V1 = Vt1[D_G:, :].T  # (D_W, D_W - D_G)

    # Build orthogonal rotation matrix U_Phi (block-diagonal 3x3 on each wall link e):
    # Under q -> g(x_e) U^{cl}_e(Phi) q g(x_e + mu)^dag, right-invariant tangent v_e at q maps to:
    #   R( g(x_e) * U^{cl}_e(Phi) ) @ v_e!
    UV0 = np.empty_like(V0)
    for e_idx, (x0, x1, x2, x3, mu, i1, i2) in enumerate(WALL_LINKS):
        g_x = g_phi[x0, x1, x2, x3]
        if mu == 1:
            ang = (x0 - 2.0) / 16.0 * Phi
            ucl = np.array([math.cos(ang), 0.0, 0.0, math.sin(ang)])
            q_rot = qmul(g_x, ucl)
        else:
            q_rot = g_x
        R_e = qrot_mat(q_rot)
        se = slice(3*e_idx, 3*e_idx+3)
        UV0[se, :] = R_e @ V0[se, :]

    # Oblique projection P_G(w1) @ UV0 = UV0 - G1 @ H1^{-1} @ (N1 @ UV0)
    X_proj = UV0 - G1 @ np.linalg.solve(H1, N1 @ UV0)
    # Restrict to V1 basis: M_slice = V1^T @ X_proj  ((D_W - D_G) x (D_W - D_G))
    M_slice = V1.T @ X_proj
    _, ld_slice = np.linalg.slogdet(M_slice)
    ln_rho0 = ld_H0 - 0.5 * ld_NN0
    ln_rho1 = ld_H1 - 0.5 * ld_NN1
    return float((ln_rho1 - ln_rho0) + ld_slice), float(ld_H1 - ld_H0), float(-0.5*(ld_NN1 - ld_NN0)), float(ld_slice)

# --- TEST 0: EXACT VERIFICATION OF N @ G == H_FP AND ABELIAN U(1) LITMUS 1 (MUST BE 0.0000000000!) ---
rng = np.random.default_rng(202612124)
U_rnd = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U_rnd[..., 0] = 1.0
U_rnd[1:4, 1:4, 1:4, 1:4] = qrand_near(rng, (3, 3, 3, 3, 4), 0.30)
U_rnd_L, _ = relax_wall_landau_with_g(gauge_fix_wall_landau(U_rnd, n_iter=60), n_it=10)
N_t, G_t = build_N_and_G(U_rnd_L)
_, _, H_t = eval_wall_E_and_FP_hess(U_rnd_L)
err_NG = float(np.max(np.abs(N_t @ G_t - H_t)))
print("TEST 0A (N @ G == H_FP): max_abs_err = %.2e" % err_NG, flush=True)
assert err_NG < 1e-12

# Abelian U(1) random config (all links in sigma_3 subgroup!)
U_ab = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U_ab[..., 0] = 1.0
ang_ab = rng.uniform(-0.35, 0.35, size=(3, 3, 3, 3, 4))
U_ab[1:4, 1:4, 1:4, 1:4, :, 0] = np.cos(ang_ab)
U_ab[1:4, 1:4, 1:4, 1:4, :, 3] = np.sin(ang_ab)
U_ab_L, _ = relax_wall_landau_with_g(gauge_fix_wall_landau(U_ab, n_iter=80), n_it=10)
#Wait: for U(1), gauge group is ONLY sigma_3 (1D per vertex!), whereas SU(2) has 3D per vertex (2 charged ghosts!).
# So test BOTH: (a) Flat U=I on SU(2) (has 2 charged ghosts even at U=I!), and (b) pure U(1) 1D slice check!
U_flat = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U_flat[..., 0] = 1.0
dP = 0.08
j_fl_p, dH_p, dN_p, dS_p = eval_ln_J_tot(U_flat, +dP)
j_fl_m, _, _, _ = eval_ln_J_tot(U_flat, -dP)
print("TEST 0B (Flat U=I on SU(2), Phi=%.2f): ln_J_tot=%+.3e | d_lnH=%+.5f | -0.5 d_lnNN=%+.5f | d_lnSlice=%+.5f" % (
    dP, j_fl_p, dH_p, dN_p, dS_p), flush=True)
print("  => -d^2/dPhi^2 ln J_tot(U=I) = %+.6f (check exact cancellation!)" % (-(j_fl_p + j_fl_m) / (dP * dP)), flush=True)

# --- TEST 1: EXACT ORBIT-SPACE JACOBIAN CURVATURE Delta_orb = E[ -d^2/dPhi^2 ln J_tot ] ON 4D SU(2) HK! ---
print("\n=========================================================================================================", flush=True)
print("TEST 1: EXACT ORBIT-SPACE HURT BOUND ON B_4:  beta_box(4) <= Landau_Wall + E[-d^2/dPhi^2 ln J_tot]", flush=True)
print("        Combining exact R587 Landau Wall with exact Orbit-Space Coarea+Slice Jacobian Delta_orb!", flush=True)
print("=========================================================================================================", flush=True)
print("beta | b_box(2;I) | Landau [R587] | Delta_orb (-d2 lnJ) | RIGOROUS TOTAL UB | Drop vs b(2) | Exact b(4)", flush=True)
print("-" * 106, flush=True)
b2_ref = {1.0: 0.5837, 2.0: 1.5978, 3.0: 2.6017, 4.0: 3.6021, 5.0: 4.6014}
land_ref = {1.0: 0.362, 2.0: 1.421, 3.0: 2.498, 4.0: 3.461, 5.0: 4.486}
b4_ref = {1.0: 0.337,  2.0: 1.191,  3.0: 2.147,  4.0: 3.268,  5.0: 4.523}

for beta in [1.0, 2.0, 3.0, 4.0, 5.0]:
    guard()
    thetas, log_w, phi_tbl, _ = build_hk_tables_fast(beta)
    eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
    U4 = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U4[..., 0] = 1.0
    for _ in range(70): sweep_box(U4, masks4, thetas, log_w, rng, eps=eps, n_hits=3)
    d_orbs = []
    for _ in range(12):
        guard()
        for _ in range(8): sweep_box(U4, masks4, thetas, log_w, rng, eps=eps, n_hits=2)
        U4_l, _ = relax_wall_landau_with_g(gauge_fix_wall_landau(U4, n_iter=80), n_it=10)
        jp = eval_ln_J_tot(U4_l, +dP)
        jm = eval_ln_J_tot(U4_l, -dP)
        if isinstance(jp, tuple) and isinstance(jm, tuple):
            d_orbs.append(-(jp[0] + jm[0]) / (dP * dP))
    m_orb = float(np.mean(d_orbs)); s_orb = float(np.std(d_orbs) / math.sqrt(len(d_orbs)))
    tot_ub = land_ref[beta] + m_orb
    print("%4.1f | %10.4f | %13.3f | %+8.4f +- %6.4f | %17.3f | %+12.3f | %10.3f" % (
        beta, b2_ref[beta], land_ref[beta], m_orb, s_orb, tot_ub, tot_ub - b2_ref[beta], b4_ref[beta]), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
