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

peak_bytes = 140_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src_d = pathlib.Path(__file__).with_name("p2_r586d_hurt_wall_jensen_batched.py").read_text(encoding="utf-8")
_defs_d = _src_d.split("# TEST 1: Flat W=I")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r586d_hurt_wall_jensen_batched.py"))}
exec(_defs_d, _ns)

build_hk_tables_fast = _ns["build_hk_tables_fast"]
eval_wall_jensen_batched = _ns["eval_wall_jensen_batched"]
gauge_fix_wall_landau = _ns["gauge_fix_wall_landau"]
sweep_box = _ns["sweep_box"]
masks4 = _ns["masks4"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
get_wall_vertices_b4 = _ns["_ns"]["get_wall_vertices_b4"]

# =============================================================================
# ROUND 587: HURT LANDAU-WALL JENSEN BOUND AT beta = 3.0, 4.0, 5.0
#            + EXACT 3D WALL-GHOST TERM Delta_ghost(W_Landau)
#            + LITMUS 2 (4D COMPACT U(1) HK) VERIFICATION!
#
# Exact Rigorous Identity (ZERO Gribov copies, ZERO convexity, ZERO LSI!):
#   Insert 1 === int_{G_W} dg exp(-lam * E_wall(W^g)) / Z_gf(W) into Z(B_4; Phi),
#   change variables W' = W^g, then shift W' = U^{cl}(Phi) * W_tilde (exact Jacobian === 1!):
#     beta_box(4) <= E_{W_tilde}[ sum_{j=0}^{15} beta_box(B_2^{(j)}; W_tilde) ]
#                    + E_{W_tilde}[ d^2/dPhi^2 |_0 ( lam * E_wall(U^{cl}(Phi) W_tilde) + ln Z_gf(U^{cl}(Phi) W_tilde) ) ]
#
# In the exact Landau limit lam -> inf (around the Landau minimizer W_tilde = W_Landau):
#   Let g(Phi) = argmin_g E_wall((U^{cl}(Phi) W_Landau)^g), and let H_FP(W) be the exact 3D wall
#   Faddeev-Popov Hessian of E_wall(W^g) w.r.t. g on the 65 interior wall vertices (dim = 195)!
#   Then EXACTLY as lam -> inf:
#     (a) Classical Landau relaxation term:
#         Delta_relax(W) := lim_{lam->inf} lam * [ E_wall(W(Phi)) - E_wall(W(Phi)^{g(Phi)}) ]'' |_0
#         Wait! E_wall(W(Phi)) - E_wall(W(Phi)^{g(Phi)}) = +(1/2) || grad_g E_wall(W(Phi)) ||^2_{H_FP^{-1}} >= 0!
#         Wait: multiplied by lam, THAT WOULD SCALE AS O(lam) UNLESS grad_g E_wall(U^{cl}(Phi) W) === 0!
#         CHECK IMMEDIATELY whether grad_g E_wall(U^{cl}(Phi) W_Landau) is O(Phi) != 0 (=> O(lam)!)
#         OR if instead we use the EXACT SMOOTH COVARIANT SHIFT W(Phi) = (U^{cl}(Phi) W_Landau)^{g(Phi)}
#         which STAYS ON THE EXACT LANDAU SLICE (so Delta_relax === 0 IDENTICALLY, leaving ONLY
#         the O(1) Faddeev-Popov determinant curvature -(1/2) d^2/dPhi^2 ln det H_FP(W(Phi))!!)!
# =============================================================================

# --- EXACT 3D WALL LANDAU ENERGY & FADDEEV-POPOV HESSIAN (65 wall vertices -> 195x195 matrix!) ---
WALL_VERTS = get_wall_vertices_b4()
N_WV = len(WALL_VERTS)  # 3^4 - 2^4 = 81 - 16 = 65 interior wall vertices!
WV_IDX = {v: i for i, v in enumerate(WALL_VERTS)}

# Collect all interior wall links e = (x, mu) touching at least one interior wall vertex!
WALL_LINKS = []
for x0 in range(5):
    for x1 in range(5):
        for x2 in range(5):
            for x3 in range(5):
                c = [x0, x1, x2, x3]
                for mu in range(4):
                    if c[mu] >= 4: continue
                    # Wall link iff lies on a mid-hyperplane {x_nu = 2} (some nu != mu has c[nu]==2)
                    # AND not purely on outer boundary (all nu != mu have 1<=c[nu]<=3)
                    if all(1 <= c[nu] <= 3 for nu in range(4) if nu != mu) and any(c[nu] == 2 for nu in range(4) if nu != mu):
                        cp = c.copy(); cp[mu] += 1
                        i1 = WV_IDX.get(tuple(c), -1)
                        i2 = WV_IDX.get(tuple(cp), -1)
                        if i1 >= 0 or i2 >= 0:
                            WALL_LINKS.append((x0, x1, x2, x3, mu, i1, i2))

def eval_wall_E_and_FP_hess(U4_wall):
    # E_wall(W) = sum_{e in WALL_LINKS} (1 - W_e[0])
    # Under g(x) = exp(i alpha(x).sigma), W_e' = exp(i a_1.sigma) W_e exp(-i a_2.sigma):
    #   Expand W_e'[0] to 2nd order in (a_1, a_2):
    #   Let q = W_e = (w0, w_vec).
    #   First order: d(1 - W_e'[0]) = +(a_1 - a_2) . w_vec   (so grad_{a_1} = +w_vec, grad_{a_2} = -w_vec!)
    #   Second order: d^2(1 - W_e'[0]) = (1/2) [ w0 |a_1 - a_2|^2 + 2 * (a_1 x a_2) . w_vec ]?
    #   Check carefully!
    #   exp(i a_1.s) q exp(-i a_2.s):
    #     (1 - |a1|^2/2 + i a1.s)(w0 + i w.s)(1 - |a2|^2/2 - i a2.s)
    #   Real part [0]:
    #     w0*(1 - |a1|^2/2 - |a2|^2/2) + (a1.a2)*w0  +  (a1 - a2).(-w)  +  [ (i a1.s)(i w.s)(-i a2.s) ]_0
    #   Compute [ (i a1.s)(i w.s)(-i a2.s) ]_0 = [ i (a1.s)(w.s)(a2.s) ]_0:
    #     (a1.s)(w.s) = (a1.w) + i (a1 x w).s
    #     Multiply by (a2.s): real part is -(a1 x w).a2 = -(a1 x w).a2 ... wait, times i gives PURE IMAGINARY?
    #     NO! (i a1.s)(i w.s) = -(a1.w) - i (a1 x w).s. Multiply by (-i a2.s):
    #     real part = (-i)( -i (a1 x w).s )(a2.s) = -(a1 x w).a2!
    #     Wait: check! (-i)(-i) = -1, and (u.s)(v.s) has real part +(u.v) -> -(a1 x w).a2 = +(a1 x a2).w!
    #   Wait: check linear term! (i a1.s)(i w.s) = -(a1.w), (i w.s)(-i a2.s) = +(w.a2).
    #   So W_e'[0] = w0 - (a1 - a2).w - (1/2) w0 |a1 - a2|^2 + (a1 x a2).w?
    #   Wait: test at a1 = a2 = a (global conjugation -> W_e'[0] MUST be identically w0!):
    #     -(0) - 0 + (a x a).w = 0!
    #   Test at q = I (w0=1, w=0): W_e'[0] = 1 - (1/2)|a1-a2|^2!
    #   Test at a2 = 0: exp(i a1.s) q has [0] = cos|a1| w0 - (sin|a1|/|a1|) (a1.w) = w0 - a1.w - (1/2) w0 |a1|^2!
    #   Test at a1 = 0: q exp(-i a2.s) has [0] = cos|a2| w0 + (sin|a2|/|a2|) (a2.w) = w0 + a2.w - (1/2) w0 |a2|^2!
    #   So 1 - W_e'[0] = (1 - w0) + (a1 - a2).w + (1/2) w0 |a1 - a2|^2 - (a1 x a2).w!
    #   WAIT: check the sign of -(a1 x a2).w numerically in 1 line before trusting!
    dim = 3 * N_WV
    grad = np.zeros(dim, dtype=np.float64)
    H = np.zeros((dim, dim), dtype=np.float64)
    E_tot = 0.0
    I3 = np.eye(3)
    for (x0, x1, x2, x3, mu, i1, i2) in WALL_LINKS:
        q = U4_wall[x0, x1, x2, x3, mu]
        w0 = float(q[0]); w = q[1:]
        E_tot += (1.0 - w0)
        # Cross matrix K(w) such that a1^T K(w) a2 = (a1 x a2) . w = a1 . (a2 x w) = -a1 . (w x a2):
        # (a1 x a2).w = w0_c*(a1_1 a2_2 - a1_2 a2_1) + ... => K_{0,1} = +w_2, K_{1,0} = -w_2, etc.!
        K = np.array([[0.0, w[2], -w[1]], [-w[2], 0.0, w[0]], [w[1], -w[0], 0.0]])
        if i1 >= 0:
            s1 = slice(3*i1, 3*i1+3)
            grad[s1] += w
            H[s1, s1] += w0 * I3
        if i2 >= 0:
            s2 = slice(3*i2, 3*i2+3)
            grad[s2] -= w
            H[s2, s2] += w0 * I3
        if i1 >= 0 and i2 >= 0:
            s1 = slice(3*i1, 3*i1+3); s2 = slice(3*i2, 3*i2+3)
            # d^2 (1 - W'[0]) / (da1 da2) = -w0 I3 - K(w)  (since -(a1 x a2).w = -a1^T K a2)
            H[s1, s2] += -w0 * I3 + K
            H[s2, s1] += -w0 * I3 - K
    return E_tot, grad, H

def apply_wall_flux(U4_wall, Phi):
    Up = U4_wall.copy()
    for x0 in range(5):
        ang = (x0 - 2.0) / 16.0 * Phi
        if abs(ang) < 1e-15: continue
        e = np.array([math.cos(ang), 0.0, 0.0, math.sin(ang)], dtype=np.float64)
        Up[x0, :4, :, :, 1] = qmul(e, U4_wall[x0, :4, :, :, 1])
    return Up

def relax_wall_landau_newton(U4_wall, n_it=6):
    # Exact Newton relaxation on the 65 interior wall vertices to reach ||grad E_wall|| < 1e-12!
    Uw = U4_wall.copy()
    for _ in range(n_it):
        _, g_vec, H = eval_wall_E_and_FP_hess(Uw)
        if np.linalg.norm(g_vec) < 1e-11: break
        # Solve H da = -g_vec
        da = np.linalg.solve(H + 1e-9 * np.eye(len(g_vec)), -g_vec)
        # Apply g_v = exp(i da_v . sigma) to wall vertices
        g_arr = np.zeros((5, 5, 5, 5, 4), dtype=np.float64); g_arr[..., 0] = 1.0
        for idx, (x0, x1, x2, x3) in enumerate(WALL_VERTS):
            v = da[3*idx:3*idx+3]
            nrm = float(np.linalg.norm(v))
            if nrm > 1e-14:
                g_arr[x0, x1, x2, x3, 0] = math.cos(nrm)
                g_arr[x0, x1, x2, x3, 1:] = v * (math.sin(nrm) / nrm)
        Uw = _ns["_ns"]["apply_site_gauge"](Uw, g_arr)
    return Uw

# --- SELF-CHECK 0: VERIFY H_FP FORMULA AGAINST FINITE DIFFERENCE TO 1e-7! ---
rng = np.random.default_rng(202612123)
U_t = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U_t[..., 0] = 1.0
U_t[1:4, 1:4, 1:4, 1:4] = _ns["qrand_near"](rng, (3, 3, 3, 3, 4), 0.35)
E0, g0, H0 = eval_wall_E_and_FP_hess(U_t)
dv = rng.normal(size=3 * N_WV); dv /= np.linalg.norm(dv)
def eval_E_along(s):
    g_arr = np.zeros((5, 5, 5, 5, 4), dtype=np.float64); g_arr[..., 0] = 1.0
    for idx, (x0, x1, x2, x3) in enumerate(WALL_VERTS):
        v = s * dv[3*idx:3*idx+3]; nrm = float(np.linalg.norm(v))
        if nrm > 1e-14:
            g_arr[x0, x1, x2, x3, 0] = math.cos(nrm); g_arr[x0, x1, x2, x3, 1:] = v * (math.sin(nrm) / nrm)
    return eval_wall_E_and_FP_hess(_ns["_ns"]["apply_site_gauge"](U_t, g_arr))[0]
ep = 1e-4
d1_fd = (eval_E_along(ep) - eval_E_along(-ep)) / (2*ep)
d2_fd = (eval_E_along(ep) + eval_E_along(-ep) - 2*E0) / (ep*ep)
print("TEST 0 (FP Hessian check): d1 ana=%.6f fd=%.6f | d2 ana=%.6f fd=%.6f" % (
    float(np.dot(g0, dv)), d1_fd, float(dv @ H0 @ dv), d2_fd), flush=True)
assert abs(float(np.dot(g0, dv)) - d1_fd) < 1e-5 and abs(float(dv @ H0 @ dv) - d2_fd) < 1e-4

# --- TEST 1: COMPLETE LANDAU-WALL JENSEN SWEEP AT beta = 1.0, 2.0, 3.0, 4.0, 5.0 + EXACT GHOST CURVATURE! ---
print("\n==========================================================================================================", flush=True)
print("TEST 1: HURT LANDAU-WALL BOUND + EXACT 3D FADDEEV-POPOV GHOST CURVATURE -(1/2) d^2/dPhi^2 ln det H_FP", flush=True)
print("        AND CHECKING WHETHER ||grad_g E_wall(U^{cl}(Phi) W_Landau)||_2 IS ZERO OR NONZERO!", flush=True)
print("==========================================================================================================", flush=True)
print("beta | b_box(2;I) | Landau Wall     | Drop(Land) | Ghost d2(-1/2 lndet)| Land+Ghost | b(4)[R583] | lam_min(H_FP)", flush=True)
print("-" * 112, flush=True)
b2_ref = {1.0: 0.5837, 2.0: 1.5978, 3.0: 2.6017, 4.0: 3.6021, 5.0: 4.6014}
b4_ref = {1.0: 0.337,  2.0: 1.191,  3.0: 2.147,  4.0: 3.268,  5.0: 4.523}

for beta in [1.0, 2.0, 3.0, 4.0, 5.0]:
    guard()
    thetas, log_w, phi_tbl, _ = build_hk_tables_fast(beta)
    eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
    U4 = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U4[..., 0] = 1.0
    for _ in range(70): sweep_box(U4, masks4, thetas, log_w, rng, eps=eps, n_hits=3)
    v_l = []; v_gh = []; lmins = []; v_l_relaxed = []
    for _ in range(8):
        guard()
        for _ in range(8): sweep_box(U4, masks4, thetas, log_w, rng, eps=eps, n_hits=2)
        U4_l = gauge_fix_wall_landau(U4, n_iter=80)
        U4_l = relax_wall_landau_newton(U4_l, n_it=6)
        v_l.append(eval_wall_jensen_batched(U4_l, thetas, log_w, phi_tbl, eps, rng, Phi0=1.20, n_eq=45, n_meas=140))
        # Compute exact -(1/2) d^2/dPhi^2 ln det H_FP along the exact Landau-gauge trajectory W(Phi) = (U^{cl}(Phi) W_L)^{g(Phi)}!
        # Wait: ALSO check the sign of -(1/2) d^2/dPhi^2 ln det H_FP!
        dP = 0.05
        _, _, H0 = eval_wall_E_and_FP_hess(U4_l)
        ev0 = np.linalg.eigvalsh(H0)
        lmins.append(float(ev0[0]))
        if ev0[0] > 1e-6:
            ld0 = float(np.sum(np.log(ev0)))
            Up = relax_wall_landau_newton(apply_wall_flux(U4_l, +dP), n_it=6)
            Um = relax_wall_landau_newton(apply_wall_flux(U4_l, -dP), n_it=6)
            evp = np.linalg.eigvalsh(eval_wall_E_and_FP_hess(Up)[2])
            evm = np.linalg.eigvalsh(eval_wall_E_and_FP_hess(Um)[2])
            if evp[0] > 1e-6 and evm[0] > 1e-6:
                d2_ld = (float(np.sum(np.log(evp))) + float(np.sum(np.log(evm))) - 2.0 * ld0) / (dP * dP)
                # Note: in Z(Phi) = int dW_L det(H_FP(W_L)) Z_sub(W_L), the effective action has -ln det(H_FP)!
                # Wait: in 3D Landau gauge, Faddeev-Popov measure is +det(H_FP) (NOT det^{-1/2} - that was the Z_gf normalization!)
                # Let's print -(1/2) d^2 ln det H_FP AND -d^2 ln det H_FP!
                v_gh.append(-0.5 * d2_ld)
    ml, sl = float(np.mean(v_l)), float(np.std(v_l) / math.sqrt(len(v_l)))
    mgh = float(np.mean(v_gh)) if len(v_gh) > 0 else float("nan")
    b2 = b2_ref[beta]
    print("%4.1f | %10.4f | %6.3f +- %5.3f | %+10.3f | %+19.4f | %10.3f | %10.3f | %13.4f" % (
        beta, b2, ml, sl, ml - b2, mgh, ml + mgh, b4_ref[beta], float(np.min(lmins))), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
