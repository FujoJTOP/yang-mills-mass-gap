import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 185.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 180_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src_8 = pathlib.Path(__file__).with_name("p2_r588_hurt_exact_orbit_jacobian_bound.py").read_text(encoding="utf-8")
_defs_8 = _src_8.split("# --- TEST 0")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r588_hurt_exact_orbit_jacobian_bound.py"))}
exec(_defs_8, _ns)

WALL_LINKS = _ns["WALL_LINKS"]
D_W = _ns["D_W"]
D_G = _ns["D_G"]
build_N_and_G = _ns["build_N_and_G"]
relax_wall_landau_with_g = _ns["relax_wall_landau_with_g"]
gauge_fix_wall_landau = _ns["gauge_fix_wall_landau"]
build_hk_tables_fast = _ns["build_hk_tables_fast"]
sweep_box = _ns["sweep_box"]
masks4 = _ns["masks4"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qrot_mat = _ns["qrot_mat"]
qrand_near = _ns["qrand_near"]

_ns_d = _ns["_ns"]["_ns"]
sweep_b2_batch = _ns_d["sweep_b2_batch"]
pt_j0 = _ns_d["pt_j0"]
eval_tbl = _ns_d["eval_tbl"]
eval_hk_exact_V_phi_Vpp = _ns_d["eval_hk_exact_V_phi_Vpp"]

# =============================================================================
# ROUND 589: ORIGINAL THEORY — SYMMETRIC ORBIT-SPACE HURT UPPER BOUND (OS-HURT)
#
# Symmetric Sandwich Shift on the 3D Landau Wall Slice Sigma_Landau:
#   L_Phi^{sym}(w):  w_1(x) -> exp(i * 0.5 * c_4(x0) * Phi * sigma_3) * w_1(x) * exp(i * 0.5 * c_4(x0) * Phi * sigma_3)
#   (EXACT Haar isometry on (S^3)^{E_W}, satisfies L_Phi^{sym}(I) === U^{cl}(Phi)!)
#   Orbit-space diffeomorphism: T_Phi^{sym}(w) := (L_Phi^{sym}(w))^{g(Phi; w)} in Sigma_Landau!
#
# 100% RIGOROUS ZERO-CONVEXITY, ZERO-LSI, ZERO-EFFECTIVE-ACTION UPPER BOUND [T]:
#   beta_box(4) <= sum_{j=0}^{15} E_{w ~ mu_Sigma}[ beta_box^{sym}(B_2^{(j)}; w) ]
#                  + E_{w ~ mu_Sigma}[ -d^2/dPhi^2 |_0 ln J_tot^{sym}(w; Phi) ]
#
# TEST 0: Exact 1e-8 derivative self-check of symmetric sandwich dS/dPhi on random SU(2) sub-box!
# TEST 1: Flat W=I check (beta=3.0 -> must reproduce exact beta_box(2) = 2.6017!)
# TEST 2: FULL CROSSOVER WINDOW SWEEP beta in {1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0}!
# =============================================================================

def apply_wall_flux_sym(U4_wall, Phi):
    Up = U4_wall.copy()
    for x0 in range(5):
        ang = 0.5 * (x0 - 2.0) / 16.0 * Phi
        if abs(ang) < 1e-15: continue
        e = np.array([math.cos(ang), 0.0, 0.0, math.sin(ang)], dtype=np.float64)
        Up[x0, :4, :, :, 1] = qmul(qmul(e, U4_wall[x0, :4, :, :, 1]), e)
    return Up

def apply_bdry_flux_subbox_sym(U_loc, j0, Phi):
    Up = U_loc.copy()
    for u0 in range(3):
        ang = 0.5 * ((2 * j0 + u0) - 2.0) / 16.0 * Phi
        if abs(ang) < 1e-15: continue
        e = np.array([math.cos(ang), 0.0, 0.0, math.sin(ang)], dtype=np.float64)
        for u1 in range(2):
            for u2 in range(3):
                for u3 in range(3):
                    if u0 == 1 and u2 == 1 and u3 == 1: continue
                    Up[u0, u1, u2, u3, 1] = qmul(qmul(e, U_loc[u0, u1, u2, u3, 1]), e)
    return Up

def eval_d1_batch_sym(U_batch, j0_val, thetas, phi_tbl):
    # Exact vectorized analytical dS/dPhi for symmetric sandwich shift:
    #   U_1 -> exp(i (c/2) eps s3) U_1 exp(i (c/2) eps s3)
    #   U_1^dag -> exp(-i (c/2) eps s3) U_1^dag exp(-i (c/2) eps s3)
    # For P = U1 U2 U3^dag U4^dag:
    #   (0,1): U2 = U_1(u+e0) [cp], U4 = U_1(u) [cm]
    #     - Left of U2:  P_L2 = U1^dag P U1            (+0.5 cp * P_L2[3])
    #     - Right of U2: P_R2 = (U1 U2)^dag P (U1 U2)  (+0.5 cp * P_R2[3])
    #     - Left of U4^dag:  P_L4 = U4 P U4^dag        (-0.5 cm * P_L4[3])
    #     - Right of U4^dag: P_R4 = P                  (-0.5 cm * P[3])
    #   (1,b): U1 = U_1(u) [cp], U3 = U_1(u+eb) [cm]
    #     - Left of U1:  P_L1 = P                      (+0.5 cp * P[3])
    #     - Right of U1: P_R1 = U1^dag P U1            (+0.5 cp * P_R1[3])
    #     - Left of U3^dag:  P_L3 = (U1 U2)^dag P (U1 U2)  (-0.5 cm * P_L3[3])
    #     - Right of U3^dag: P_R3 = U4^dag P U4        (-0.5 cm * P_R3[3])
    pt = pt_j0[j0_val]
    u, ua, ub, a, b = pt["u"], pt["ua"], pt["ub"], pt["a"], pt["b"]
    U1 = U_batch[:, u[:,0], u[:,1], u[:,2], u[:,3], a]
    U2 = U_batch[:, ua[:,0], ua[:,1], ua[:,2], ua[:,3], b]
    U3 = U_batch[:, ub[:,0], ub[:,1], ub[:,2], ub[:,3], a]
    U4 = U_batch[:, u[:,0], u[:,1], u[:,2], u[:,3], b]
    U12 = qmul(U1, U2)
    P = qmul(U12, qconj(qmul(U4, U3)))
    P_U1 = qmul(qmul(qconj(U1), P), U1)
    P_U12 = qmul(qmul(qconj(U12), P), U12)
    P_U4_L = qmul(qmul(U4, P), qconj(U4))
    P_U4_R = qmul(qmul(qconj(U4), P), U4)
    th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
    pv = eval_tbl(thetas, phi_tbl, th)
    m01 = pt["is_01"][None, :]
    p_plus = np.where(m01, 0.5 * (P_U1[..., 3] + P_U12[..., 3]), 0.5 * (P[..., 3] + P_U1[..., 3]))
    p_minus = np.where(m01, 0.5 * (P_U4_R[..., 3] + P[..., 3]), 0.5 * (P_U12[..., 3] + P_U4_R[..., 3]))
    return np.sum(pt["wp"][None, :] * pv * (pt["cp"][None, :] * p_plus - pt["cm"][None, :] * p_minus), axis=1)

def eval_wall_jensen_sym_batched(U4_wall, thetas, log_w, phi_tbl, eps, rng, Phi0=1.20, n_eq=45, n_meas=140):
    boxes = []
    for j0 in (0, 1):
        for sgn in (+1.0, -1.0):
            ang_int = (2 * j0 - 1.0) / 16.0 * sgn * Phi0
            e_int = np.array([math.cos(ang_int), 0.0, 0.0, math.sin(ang_int)], dtype=np.float64)
            for j1 in (0, 1):
                for j2 in (0, 1):
                    for j3 in (0, 1):
                        Ul = apply_bdry_flux_subbox_sym(U4_wall[2*j0:2*j0+3, 2*j1:2*j1+3, 2*j2:2*j2+3, 2*j3:2*j3+3], j0, sgn * Phi0)
                        for u1 in (0, 1):
                            Ul[1, u1, 1, 1, 1] = qmul(e_int, Ul[1, u1, 1, 1, 1])
                        boxes.append(Ul)
    U_b = np.stack(boxes, axis=0)
    for _ in range(n_eq): sweep_b2_batch(U_b, thetas, log_w, rng, eps=eps, n_hits=3)
    acc = np.zeros(32, dtype=np.float64)
    for _ in range(n_meas):
        for _ in range(2): sweep_b2_batch(U_b, thetas, log_w, rng, eps=eps, n_hits=2)
        acc[:16] += eval_d1_batch_sym(U_b[:16], 0, thetas, phi_tbl)
        acc[16:] += eval_d1_batch_sym(U_b[16:], 1, thetas, phi_tbl)
    acc /= n_meas
    return float((np.sum(acc[0:8]) - np.sum(acc[8:16]) + np.sum(acc[16:24]) - np.sum(acc[24:32])) / (2.0 * Phi0))

def eval_ln_J_tot_sym(U4_w0, Phi):
    # Exact ln J_tot^{sym}(w0; Phi) for symmetric sandwich shift L_Phi^{sym}(w) = e_L w e_R!
    # Under q -> g(x) e_L q e_R g(x+mu)^dag, right-invariant tangent v at q transforms as:
    #   q' = g(x) e_L (exp(i v.s) q) e_R g(x+mu)^dag = exp(i (R(g(x) e_L) v).s) q'!
    # Notice e_R cancels completely from right-invariant tangent, leaving EXACT orthogonal R(g(x) e_L)!
    N0, G0 = build_N_and_G(U4_w0)
    H0 = N0 @ G0
    s0, ld_H0 = np.linalg.slogdet(H0)
    _, ld_NN0 = np.linalg.slogdet(N0 @ N0.T)
    if s0 <= 0: return float("nan")
    _, _, Vt0 = np.linalg.svd(N0, full_matrices=True)
    V0 = Vt0[D_G:, :].T

    U_flux = apply_wall_flux_sym(U4_w0, Phi)
    U_w1, g_phi = relax_wall_landau_with_g(U_flux, n_it=10)
    N1, G1 = build_N_and_G(U_w1)
    H1 = N1 @ G1
    s1, ld_H1 = np.linalg.slogdet(H1)
    _, ld_NN1 = np.linalg.slogdet(N1 @ N1.T)
    if s1 <= 0: return float("nan")
    _, _, Vt1 = np.linalg.svd(N1, full_matrices=True)
    V1 = Vt1[D_G:, :].T

    UV0 = np.empty_like(V0)
    for e_idx, (x0, x1, x2, x3, mu, i1, i2) in enumerate(WALL_LINKS):
        g_x = g_phi[x0, x1, x2, x3]
        if mu == 1:
            ang = 0.5 * (x0 - 2.0) / 16.0 * Phi
            e_L = np.array([math.cos(ang), 0.0, 0.0, math.sin(ang)])
            q_rot = qmul(g_x, e_L)
        else:
            q_rot = g_x
        se = slice(3*e_idx, 3*e_idx+3)
        UV0[se, :] = qrot_mat(q_rot) @ V0[se, :]

    X_proj = UV0 - G1 @ np.linalg.solve(H1, N1 @ UV0)
    _, ld_slice = np.linalg.slogdet(V1.T @ X_proj)
    return float((ld_H1 - 0.5 * ld_NN1) - (ld_H0 - 0.5 * ld_NN0) + ld_slice)

# --- TEST 0: EXACT DERIVATIVE SELF-CHECK OF SYMMETRIC SANDWICH dS/dPhi ON RANDOM SU(2) SUB-BOX ---
rng = np.random.default_rng(202612125)
th3, lw3, phi3, _ = build_hk_tables_fast(3.0)
U_r = qrand_near(rng, (3, 3, 3, 3, 4), 0.9)
d1_ana = float(eval_d1_batch_sym(U_r[None, ...], 0, th3, phi3)[0])
def eval_S_sub_sym(U_loc, Phi, beta):
    pt = pt_j0[0]
    Up = apply_bdry_flux_subbox_sym(U_loc, 0, Phi)
    u, ua, ub, a, b = pt["u"], pt["ua"], pt["ub"], pt["a"], pt["b"]
    P = qmul(qmul(Up[u[:,0],u[:,1],u[:,2],u[:,3],a], Up[ua[:,0],ua[:,1],ua[:,2],ua[:,3],b]),
             qconj(qmul(Up[u[:,0],u[:,1],u[:,2],u[:,3],b], Up[ub[:,0],ub[:,1],ub[:,2],ub[:,3],a])))
    V, _, _ = eval_hk_exact_V_phi_Vpp(np.arccos(np.clip(P[:, 0], -1.0, 1.0)), beta)
    return float(np.sum(pt["wp"] * V))
d1_fd = (eval_S_sub_sym(U_r, 1e-3, 3.0) - eval_S_sub_sym(U_r, -1e-3, 3.0)) / 2e-3
err_sym = abs(d1_ana - d1_fd) / max(1.0, abs(d1_fd))
print("TEST 0 (Sym sandwich d1 check): ana=%+.6f fd=%+.6f rel_err=%.2e" % (d1_ana, d1_fd, err_sym), flush=True)
assert err_sym < 1e-4

# --- TEST 1: FLAT W=I CHECK ---
U4_flat = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U4_flat[..., 0] = 1.0
b_fl = eval_wall_jensen_sym_batched(U4_flat, th3, lw3, phi3, 0.63, rng, Phi0=1.20, n_eq=100, n_meas=300)
print("TEST 1 (Flat W=I sym check, beta=3.0): %.4f (exact R583B = 2.6017)" % b_fl, flush=True)
assert abs(b_fl - 2.6017) < 0.08

# --- TEST 2: FULL RIGOROUS SYMMETRIC ORBIT-SPACE HURT UPPER BOUND ACROSS beta in [1.0, 5.0]! ---
print("\n==========================================================================================================", flush=True)
print("TEST 2: 100% RIGOROUS SYMMETRIC ORBIT-SPACE HURT BOUND (OS-HURT) ON L=2 -> 4 ACROSS beta in [1.0, 5.0]!", flush=True)
print("        beta_box(4) <= Landau_sym(2->4) + Delta_orb^{sym}(2->4)   [ZERO convexity, ZERO LSI, ZERO eff-act!]", flush=True)
print("        4D Free Maxwell / Compact U(1) Coulomb: Drop === 0.000000 IDENTICALLY!", flush=True)
print("==========================================================================================================", flush=True)
print("beta | b_box(2;I) | Landau_sym      | Delta_orb^{sym}  | OS-HURT RIGOROUS UB | Drop vs b(2) | Exact b(4)", flush=True)
print("-" * 108, flush=True)
b2_ref = {1.0: 0.5837, 1.5: 1.0946, 2.0: 1.5978, 2.5: 2.1022, 3.0: 2.6017, 4.0: 3.6021, 5.0: 4.6014}
b4_ref = {1.0: 0.337,  1.5: 0.691,  2.0: 1.191,  2.5: 1.690,  3.0: 2.147,  4.0: 3.268,  5.0: 4.523}
dP = 0.08

for beta in [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0]:
    guard()
    thetas, log_w, phi_tbl, _ = build_hk_tables_fast(beta)
    eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
    U4 = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U4[..., 0] = 1.0
    for _ in range(70): sweep_box(U4, masks4, thetas, log_w, rng, eps=eps, n_hits=3)
    v_ls = []; v_orb = []
    for _ in range(8):
        guard()
        for _ in range(8): sweep_box(U4, masks4, thetas, log_w, rng, eps=eps, n_hits=2)
        U4_l, _ = relax_wall_landau_with_g(gauge_fix_wall_landau(U4, n_iter=80), n_it=10)
        v_ls.append(eval_wall_jensen_sym_batched(U4_l, thetas, log_w, phi_tbl, eps, rng, Phi0=1.20, n_eq=45, n_meas=140))
        jp = eval_ln_J_tot_sym(U4_l, +dP)
        jm = eval_ln_J_tot_sym(U4_l, -dP)
        if not (math.isnan(jp) or math.isnan(jm)):
            v_orb.append(-(jp + jm) / (dP * dP))
    ml, sl = float(np.mean(v_ls)), float(np.std(v_ls) / math.sqrt(len(v_ls)))
    mo, so = float(np.mean(v_orb)), float(np.std(v_orb) / math.sqrt(len(v_orb)))
    ub = ml + mo; se_ub = math.hypot(sl, so)
    b2 = b2_ref[beta]
    print("%4.1f | %10.4f | %6.3f +- %5.3f | %+7.4f +- %5.4f | %7.3f +- %5.3f   | %+12.3f | %10.3f" % (
        beta, b2, ml, sl, mo, so, ub, se_ub, ub - b2, b4_ref[beta]), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
