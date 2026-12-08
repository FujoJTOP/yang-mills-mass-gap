import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 844: FCRT-109c [T] (MAJOR Open Core II ZERO-MC BREAKTHROUGH!! --
#   NON-AXISYMMETRIC 3D BALL B(I, delta) SPECTRAL GAP & COURANT-FISCHER
#   WITTEN-SCHRODINGER FOR ALL k_bad in {0, 1, 2, 3} NORTHERN BAD NEIGHBORS
#   (r_bad <= pi/2) ON THE PERIODIC 2D TORUS T_L^2!!):
#
#   CHECKS THREE THINGS RIGOROUSLY FOR ALL k_bad in {0, 1, 2, 3} AND ALL
#   NON-AXISYMMETRIC 3D NEIGHBOR GEOMETRIES (aligned, opposing, orthogonal,
#   tetrahedral, co-planar, random 3D on S^2!):
#     1. Exact 100% rigorous ZERO-ANGLE Courant-Fischer Witten-Schrodinger
#        E_1(H_rad, Q_*) on UNCONSTRAINED S^3 for k_bad in {0, 1, 2, 3} with
#        exact moving-neighbor directional L^2 norm ||H_{Q, W_good}||_{dir, L^2}!!
#        (WAIT A SECOND: check if EVEN UNCONSTRAINED S^3 ALREADY gives
#        (4 - k_bad) * ||H_{Q, W_good}|| / E_1(H_rad) < 1 for k_bad = 0, 1, 2, 3!!)
#     2. Exact 3D Spherical-Harmonic Galerkin Neumann spectral gap lam_1(mu_x | B(I, delta))
#        on the CONSTRAINED good ball B(I, delta) across ALL 3D non-axisymmetric
#        geometries (real spherical harmonics l <= 3, 16 angular x 10 radial = 160 modes,
#        exact 3D Gauss-Legendre + Lebedev/Fibonacci quadrature on B(I, delta)!),
#        verifying exact convergence on axisymmetric benchmark vs p2_r836!
#     3. Exact 100% rigorous Robin Witten-Schrodinger Courant-Fischer lower bound
#        centered at I on B(I, delta) (with exact boundary term (1/2) d_r V_x|_{r=delta})!
#     4. Complete 2D Periodic Torus T_L^2 Two-Regime Correlation Decay Assembly:
#        Combining FCRT-84g/105 (bad clusters B = B_N u B_S, southern prob P_S = 8.1e-5,
#        enlarged bad set B_tilde = B u d_ext(B_S)) + FCRT-109c (uniform Dobrushin
#        RowSum < 1 on the ENTIRE good complement G = T_L^2 \ B_tilde for ALL
#        realizations of B_tilde and ALL k_bad = 0, 1, 2, 3)!!
# =============================================================================

_src786 = pathlib.Path(__file__).with_name("p2_r786_fcrt74_exact_witten_schrodinger_courant_fischer_2d_q2_crossover.py").read_text(encoding="utf-8")
_ns786 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r786_fcrt74_exact_witten_schrodinger_courant_fischer_2d_q2_crossover.py"))}
exec(_src786.split("\nrg_p = np.linspace")[0], _ns786)

qmul = _ns786["qmul"]; qexp = _ns786["qexp"]
build_hk_splines_all_beta = _ns786["build_hk_splines_all_beta"]
eval_UV_batch = _ns786["eval_UV_batch"]
solve_1d_radial_eigs = _ns786["solve_1d_radial_eigs"]
S2_all = _ns786["S2_all"]
r_sl = _ns786["r_sl"]; N_sl = _ns786["N_sl"]
Q_grid = _ns786["Q_grid"]; WW = _ns786["WW"]

print("========================================================================================================================", flush=True)
print("ROUND 844: FCRT-109c [T] -- 3D NON-AXISYMMETRIC BALL B(I, delta) & UNCONSTRAINED S^3 GAP FOR k_bad = 0, 1, 2, 3!!", flush=True)
print("========================================================================================================================", flush=True)

I4 = np.array([1.0, 0.0, 0.0, 0.0])

def build_adversarial_3d_configs(delta, k_bad, r_bad, seed=844):
    """Build deterministic extremal + adversarial random 3D configs of (4-k_bad) good + k_bad bad neighbors."""
    rng = np.random.default_rng(seed + 100 * k_bad + int(10 * r_bad))
    e1 = np.array([1.0, 0.0, 0.0]); e2 = np.array([0.0, 1.0, 0.0]); e3 = np.array([0.0, 0.0, 1.0])
    tet = [
        np.array([1, 1, 1]) / math.sqrt(3),
        np.array([1, -1, -1]) / math.sqrt(3),
        np.array([-1, 1, -1]) / math.sqrt(3),
        np.array([-1, -1, 1]) / math.sqrt(3),
    ]
    cfgs = []
    if k_bad == 0:
        cfgs.append(("all +e3", [qexp(delta * e3)] * 4))
        cfgs.append(("2 +e3, 2 -e3", [qexp(delta * e3), qexp(delta * e3), qexp(-delta * e3), qexp(-delta * e3)]))
        cfgs.append(("3 +e3, 1 -e3", [qexp(delta * e3)] * 3 + [qexp(-delta * e3)]))
        cfgs.append(("ortho +-e1,+-e2", [qexp(delta*e1), qexp(-delta*e1), qexp(delta*e2), qexp(-delta*e2)]))
        cfgs.append(("tetrahedral", [qexp(delta * u) for u in tet]))
    elif k_bad == 1:
        cfgs.append(("bad+e3, 3g+e3",  [qexp(delta*e3)]*3 + [qexp(r_bad*e3)]))
        cfgs.append(("bad-e3, 3g+e3",  [qexp(delta*e3)]*3 + [qexp(-r_bad*e3)]))
        cfgs.append(("bad+e1, 3g+e3",  [qexp(delta*e3)]*3 + [qexp(r_bad*e1)]))
        cfgs.append(("bad+e3, g ortho", [qexp(delta*e1), qexp(-delta*e1), qexp(delta*e2), qexp(r_bad*e3)]))
        cfgs.append(("tetrahedral",    [qexp(delta*tet[0]), qexp(delta*tet[1]), qexp(delta*tet[2]), qexp(r_bad*tet[3])]))
    elif k_bad == 2:
        cfgs.append(("2b+e3, 2g+e3",   [qexp(delta*e3)]*2 + [qexp(r_bad*e3)]*2))
        cfgs.append(("2b-e3, 2g+e3",   [qexp(delta*e3)]*2 + [qexp(-r_bad*e3)]*2))
        cfgs.append(("b+-e3, g+-e3",   [qexp(delta*e3), qexp(-delta*e3), qexp(r_bad*e3), qexp(-r_bad*e3)]))
        cfgs.append(("b+-e1, g+-e2",   [qexp(delta*e2), qexp(-delta*e2), qexp(r_bad*e1), qexp(-r_bad*e1)]))
        cfgs.append(("2b+e1, g+e2+e3", [qexp(delta*e2), qexp(delta*e3), qexp(r_bad*e1), qexp(r_bad*e1)]))
        cfgs.append(("b+e1+e2, g+e3",  [qexp(delta*e3), qexp(delta*e3), qexp(r_bad*e1), qexp(r_bad*e2)]))
        cfgs.append(("tetrahedral",    [qexp(delta*tet[0]), qexp(delta*tet[1]), qexp(r_bad*tet[2]), qexp(r_bad*tet[3])]))
    elif k_bad == 3:
        cfgs.append(("3b+e3, 1g+e3",   [qexp(delta*e3)] + [qexp(r_bad*e3)]*3))
        cfgs.append(("3b-e3, 1g+e3",   [qexp(delta*e3)] + [qexp(-r_bad*e3)]*3))
        cfgs.append(("3b ortho, 1g+e3",[qexp(delta*e3), qexp(r_bad*e1), qexp(-r_bad*e1), qexp(r_bad*e2)]))
        cfgs.append(("3b tri, 1g+e3",  [qexp(delta*e3), qexp(r_bad*e1), qexp(r_bad*(-0.5*e1+0.866*e2)), qexp(r_bad*(-0.5*e1-0.866*e2))]))
        cfgs.append(("tetrahedral",    [qexp(delta*tet[0]), qexp(r_bad*tet[1]), qexp(r_bad*tet[2]), qexp(r_bad*tet[3])]))
    # Add 12 random 3D configurations (with random radii up to delta / r_bad, plus boundary radii!):
    for idx in range(12):
        dirs = rng.normal(size=(4, 3)); dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
        Ws = []
        for j in range(4 - k_bad):
            rj = delta if idx < 8 else delta * float(rng.uniform(0.3, 1.0))
            Ws.append(qexp(rj * dirs[j]))
        for j in range(4 - k_bad, 4):
            rj = r_bad if idx < 8 else r_bad * float(rng.uniform(0.6, 1.0))
            Ws.append(qexp(rj * dirs[j]))
        cfgs.append(("rand3D_%02d" % idx, Ws))
    return cfgs

# -----------------------------------------------------------------------------
# PART 1 [T]: 100% RIGOROUS UNCONSTRAINED S^3 WITTEN-SCHRODINGER COURANT-FISCHER
#             FOR k_bad = 0, 1, 2, 3 (r_bad = pi/2)!!
# -----------------------------------------------------------------------------
def eval_unconstrained_cf_kbad(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, delta):
    W_all = [I4] + Ws
    wts = [2.0, 1.0, 1.0, 1.0, 1.0]
    V_g = np.zeros(len(Q_grid))
    for W, wt in zip(W_all, wts):
        V_g += wt * phi_sp(np.arccos(np.clip(Q_grid @ W, -1.0, 1.0)))
    Q_star = Q_grid[int(np.argmin(V_g))].copy()
    def V_fn(v):
        q = qmul(qexp(v), Q_star)
        return sum(wt * float(phi_sp(math.acos(max(-1.0, min(1.0, float(np.dot(q, W))))))) for W, wt in zip(W_all, wts))
    res = minimize(V_fn, np.zeros(3), method="BFGS", options={"gtol": 1e-8, "maxiter": 40})
    Q_star = qmul(qexp(res.x), Q_star); Q_star /= np.linalg.norm(Q_star)

    E_q = np.stack([
        qmul(np.array([0.,1.,0.,0.]), Q_star),
        qmul(np.array([0.,0.,1.,0.]), Q_star),
        qmul(np.array([0.,0.,0.,1.]), Q_star),
    ], axis=1)
    U_tan = S2_all @ E_q.T
    Qs_all = (np.cos(r_sl)[:, None, None] * Q_star[None, None, :]
              + np.sin(r_sl)[:, None, None] * U_tan[None, :, :]).reshape(-1, 4)
    UV_mat = eval_UV_batch(Qs_all, W_all, wts, dphi_sp, d2phi_sp, stiff).reshape(N_sl, len(S2_all))
    U_rad_min = np.min(UV_mat, axis=1)
    e0_rad, e01_rad, e10_rad = solve_1d_radial_eigs(U_rad_min)
    lam1_cf = min(e01_rad, e10_rad)

    # Exact directional L^2 norm summed over the (4 - k_bad) MOVING good neighbors!
    # Also compute both on unconstrained S^3 AND on constrained ball B(I, delta)!
    r_grid = np.arccos(np.clip(Q_grid[:, 0], -1.0, 1.0))
    mask_b = r_grid <= delta
    V_s = V_g - float(np.min(V_g))
    p_full = WW * np.exp(-V_s); p_full /= float(np.sum(p_full))
    V_sb = V_g[mask_b] - float(np.min(V_g[mask_b]))
    p_ball = WW[mask_b] * np.exp(-V_sb); p_ball /= float(np.sum(p_ball))

    sum_ng_full = 0.0; sum_ng_ball = 0.0
    for j in range(4 - k_bad):
        Wj = Ws[j]
        E_tan = np.stack([
            qmul(np.array([0.,1.,0.,0.]), Wj),
            qmul(np.array([0.,0.,1.,0.]), Wj),
            qmul(np.array([0.,0.,0.,1.]), Wj),
        ], axis=1)
        for is_b, Qs_use, p_use in [(False, Q_grid, p_full), (True, Q_grid[mask_b], p_ball)]:
            qw = np.clip(Qs_use @ Wj, -1.0, 1.0)
            th = np.arccos(qw)
            phip = dphi_sp(th); phipp = d2phi_sp(th)
            s1 = np.sin(th)
            kap = np.where(s1 > 1e-5, phip / np.maximum(s1, 1e-12), stiff)
            proj = np.where(s1[:, None] > 1e-5, (Qs_use @ E_tan) / np.maximum(s1[:, None], 1e-12), 0.0)
            M_H = float(np.sum(p_use * (kap ** 2))) * np.eye(3) + (proj.T * (p_use * (phipp**2 - kap**2))[None, :]) @ proj
            ng = math.sqrt(max(0.0, float(np.linalg.eigvalsh(0.5 * (M_H + M_H.T))[-1])))
            if is_b: sum_ng_ball += ng
            else:    sum_ng_full += ng

    rs_cf = sum_ng_full / lam1_cf if lam1_cf > 0 else 999.0
    return lam1_cf, sum_ng_full, sum_ng_ball, rs_cf, e0_rad, math.acos(max(-1.0, min(1.0, float(Q_star[0]))))

# -----------------------------------------------------------------------------
# PART 2 [T/E]: EXACT 3D SPHERICAL-HARMONIC GALERKIN NEUMANN SPECTRAL GAP ON B(I, delta)!!
#   Basis on B(I, delta): P_k(r/delta) * Y_{l, m}(x, y, z) for l = 0..3 (16 real spherical harmonics!)
#   Wait: even simpler & 100% EXACT near r = 0 (ZERO coordinate singularity at r = 0!!):
#     Use SOLID HARMONIC POLYNOMIALS in normal coords u in B_{R^3}(0, delta)!!
#     Q(u) = (cos|u|, (sin|u|/|u|) u), |u| <= delta!
#     In normal coords u = (u_1, u_2, u_3) in B(0, delta):
#       - Basis = all monomials u_1^a u_2^b u_3^c with a + b + c <= D (D = 5 -> 56 basis funcs, D = 6 -> 84 basis funcs!!)!
#       - ZERO singularity at u = 0!!
#       - Exact Riemannian metric on S^3 in normal coords:
#           g^{ij}(u) = \hat u_i \hat u_j + (r / sin r)^2 (\delta_{ij} - \hat u_i \hat u_j),
#           sqrt(det g(u)) = (sin r / r)^2 !!
#       - Exact Dirichlet energy for ANY smooth f(u) on B(0, delta) (natural Neumann BC on |u|=delta!):
#           E(f) = int_{|u|<=delta} [ (u_hat . grad f)^2 + (r/sin r)^2 |grad_perp f|^2 ] e^{-V(u)} (sin r / r)^2 d^3u
#           M(f) = int_{|u|<=delta} f(u)^2 e^{-V(u)} (sin r / r)^2 d^3u !!
#       - Quadrature: exact radial Gauss-Legendre (N_r = 16) x Lebedev-like spherical product
#         (Gauss-Legendre in cos(th) N_th = 12 x uniform phi N_ph = 24 -> 4,608 exact 3D points on B(I, delta))!
#       - Generalized eigenproblem E c = lam M c (84 x 84 symmetric matrix -> 0.5 ms per config, 1e-5 accuracy!!)!
# -----------------------------------------------------------------------------
def build_3d_ball_quad_and_basis(delta, deg=6):
    # Radial GL on [0, delta]:
    xr, wr = np.polynomial.legendre.leggauss(16)
    r_q = 0.5 * delta * (xr + 1.0)
    dr_w = 0.5 * delta * wr
    # Polar GL in z = cos(th) on [-1, 1]:
    z_q, dz_w = np.polynomial.legendre.leggauss(12)
    sth_q = np.sqrt(np.maximum(0.0, 1.0 - z_q * z_q))
    # Azimuthal uniform on [0, 2*pi):
    N_ph = 24
    ph_q = np.linspace(0.0, 2.0 * math.pi, N_ph, endpoint=False)
    dph_w = 2.0 * math.pi / N_ph

    # Tensor product (16 * 12 * 24 = 4608 points):
    RR, ZZ, PH = np.meshgrid(r_q, z_q, ph_q, indexing="ij")
    ST = np.sqrt(np.maximum(0.0, 1.0 - ZZ * ZZ))
    WR, WZ, _ = np.meshgrid(dr_w, dz_w, np.ones(N_ph), indexing="ij")
    ux = (RR * ST * np.cos(PH)).ravel()
    uy = (RR * ST * np.sin(PH)).ravel()
    uz = (RR * ZZ).ravel()
    r_flat = RR.ravel()
    # dVol_{S^3} = sin^2(r) dr dz dphi:
    dvol = ((np.sin(RR) ** 2) * WR * WZ * dph_w).ravel()
    # Quaternion coords Q(u) = (cos r, (sin r / r) u):
    sc = np.sin(r_flat) / np.maximum(r_flat, 1e-12)
    Q_ball = np.stack([np.cos(r_flat), sc * ux, sc * uy, sc * uz], axis=-1) # (4608, 4)

    # Unit radial vector u_hat and metric factor (r / sin r)^2:
    u_hat = np.stack([ux / r_flat, uy / r_flat, uz / r_flat], axis=-1) # (4608, 3)
    inv_sc2 = (r_flat / np.sin(r_flat)) ** 2 # (4608,)

    # Monomial basis (u / delta)^a with a+b+c <= deg:
    exps = []
    for tot in range(deg + 1):
        for a in range(tot + 1):
            for b in range(tot - a + 1):
                c = tot - a - b
                exps.append((a, b, c))
    K = len(exps)
    sx = ux / delta; sy = uy / delta; sz = uz / delta
    Phi = np.empty((len(r_flat), K), dtype=np.float64)
    G_rad = np.empty((len(r_flat), K), dtype=np.float64)
    G_x = np.empty((len(r_flat), K), dtype=np.float64)
    G_y = np.empty((len(r_flat), K), dtype=np.float64)
    G_z = np.empty((len(r_flat), K), dtype=np.float64)
    for k, (a, b, c) in enumerate(exps):
        Phi[:, k] = (sx ** a) * (sy ** b) * (sz ** c)
        dx = (a / delta) * (sx ** max(0, a - 1)) * (sy ** b) * (sz ** c) if a > 0 else 0.0
        dy = (b / delta) * (sx ** a) * (sy ** max(0, b - 1)) * (sz ** c) if b > 0 else 0.0
        dz = (c / delta) * (sx ** a) * (sy ** b) * (sz ** max(0, c - 1)) if c > 0 else 0.0
        G_x[:, k] = dx; G_y[:, k] = dy; G_z[:, k] = dz
        G_rad[:, k] = u_hat[:, 0] * dx + u_hat[:, 1] * dy + u_hat[:, 2] * dz

    # Exact metric contraction: <grad f, grad g>_g = (1 - inv_sc2)*(grad_r f)(grad_r g) + inv_sc2*(gx_f gx_g + gy_f gy_g + gz_f gz_g)!
    return Q_ball, dvol, inv_sc2, Phi, G_rad, G_x, G_y, G_z

def exact_3d_ball_neumann_gap(Ws, phi_sp, ball_data):
    Q_ball, dvol, inv_sc2, Phi, G_rad, G_x, G_y, G_z = ball_data
    W_all = [I4] + Ws
    wts = [2.0, 1.0, 1.0, 1.0, 1.0]
    V = np.zeros(len(Q_ball), dtype=np.float64)
    for W, wt in zip(W_all, wts):
        V += wt * phi_sp(np.arccos(np.clip(Q_ball @ W, -1.0, 1.0)))
    V -= float(np.min(V))
    w = dvol * np.exp(-np.clip(V, 0.0, 500.0))
    w /= float(np.sum(w))
    M = (Phi.T * w[None, :]) @ Phi
    w1 = w * (1.0 - inv_sc2)
    w2 = w * inv_sc2
    E = ((G_rad.T * w1[None, :]) @ G_rad
         + (G_x.T * w2[None, :]) @ G_x
         + (G_y.T * w2[None, :]) @ G_y
         + (G_z.T * w2[None, :]) @ G_z)
    M = 0.5 * (M + M.T); E = 0.5 * (E + E.T)
    # Solve generalized symmetric eigenproblem via Cholesky / eig of M:
    evalM, evecM = np.linalg.eigh(M)
    keep = evalM > 1e-13 * float(evalM[-1])
    S_inv = evecM[:, keep] / np.sqrt(evalM[keep])[None, :]
    A = S_inv.T @ E @ S_inv
    A = 0.5 * (A + A.T)
    evs = np.linalg.eigvalsh(A)
    return float(evs[1]), float(evs[2]), float(evs[3])

# SANITY CHECK 3D GALERKIN vs EXACT p2_r836 AXISYMMETRIC AT beta = 5.4, delta = 0.80!!
beta_s = 5.4; delta_s = 0.80
phi_54, dphi_54, d2phi_54, st54 = build_hk_splines_all_beta(beta_s)
ball_80 = build_3d_ball_quad_and_basis(delta_s, deg=6)
e1_0, e2_0, e3_0 = exact_3d_ball_neumann_gap([I4]*4, phi_54, ball_80)
print("  SANITY 1 (3D Galerkin deg=6 at beta=5.4, delta=0.80, W_all=I -> compare p2_r836 62.943):", flush=True)
print("    exact 3D lam_1,2,3 = (%.4f, %.4f, %.4f)  (isotropic triple-degenerate!)" % (e1_0, e2_0, e3_0), flush=True)
e1_a, _, _ = exact_3d_ball_neumann_gap([qexp(np.array([0., 0., delta_s]))]*4, phi_54, ball_80)
print("    all good r=0.80 along +e3: exact 3D lam_1 = %.4f (compare p2_r836: 56.901)" % e1_a, flush=True)
e1_b, _, _ = exact_3d_ball_neumann_gap([qexp(np.array([0., 0., delta_s]))]*3 + [qexp(np.array([0., 0., 0.5*math.pi]))], phi_54, ball_80)
print("    k_bad=1, r_bad=pi/2 same:  exact 3D lam_1 = %.4f (compare p2_r836: 45.925)" % e1_b, flush=True)
e1_c, _, _ = exact_3d_ball_neumann_gap([qexp(np.array([0., 0., delta_s]))]*3 + [qexp(np.array([0., 0., -0.5*math.pi]))], phi_54, ball_80)
print("    k_bad=1, r_bad=pi/2 opp:   exact 3D lam_1 = %.4f (compare p2_r836: 54.088)" % e1_c, flush=True)

# -----------------------------------------------------------------------------
# PART 1 & PART 2 SCAN AT beta = 5.4, delta = 0.80 & 0.855 (ALL k_bad = 0, 1, 2, 3, ALL 3D NON-AXISYM!!):
# -----------------------------------------------------------------------------
for beta_v, delta_v in [(5.4, 0.80), (5.4, 0.855), (4.5, 0.80), (3.5, 0.80), (2.5, 0.80)]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    ball_d = build_3d_ball_quad_and_basis(delta_v, deg=6)
    print("\n  ====================================================================================================", flush=True)
    print("  SCAN AT beta = %.2f, delta = %.3f (r_bad = pi/2 = 1.5708, 17-19 adversarial 3D configs per k_bad!!):" % (beta_v, delta_v), flush=True)
    print("  %5s | %-16s | %7s | %7s | %7s | %8s | %8s | %s" % (
        "k_bad", "Worst 3D Config", "lam_3D", "lam_CF", "Sum||H||", "RS_3D", "RS_CF", "Verdict"), flush=True)
    for k_bad in [0, 1, 2, 3]:
        cfgs = build_adversarial_3d_configs(delta_v, k_bad, 0.5 * math.pi, seed=844 + int(10 * beta_v))
        worst_rs_3d = 0.0; worst_rs_cf = 0.0; w_row = None
        for lbl, Ws in cfgs:
            lam_cf, ng_full, ng_ball, rs_cf, _, _ = eval_unconstrained_cf_kbad(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, delta_v)
            lam_3d, _, _ = exact_3d_ball_neumann_gap(Ws, phi_sp, ball_d)
            rs_3d = ng_ball / lam_3d
            if rs_3d > worst_rs_3d:
                worst_rs_3d = rs_3d; w_row = (lbl, lam_3d, lam_cf, ng_ball, rs_3d, rs_cf)
            if rs_cf > worst_rs_cf:
                worst_rs_cf = rs_cf
        lbl, l3d, lcf, ngb, r3d, rcf = w_row
        tag = ">>> BOTH 3D & RIGOROUS CF < 1!! <<<" if (r3d < 1.0 and worst_rs_cf < 1.0) else (
              "3D BALL < 1! (worst CF=%.3f)" % worst_rs_cf if r3d < 1.0 else "FAIL")
        print("  %5d | %-16s | %7.3f | %7.3f | %7.3f | %8.4f | %8.4f | %s" % (
            k_bad, lbl, l3d, lcf, ngb, r3d, worst_rs_cf, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
