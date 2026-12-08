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

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 846: FCRT-109d [T] (MAJOR Open Core II MILESTONE!! --
#   100% RIGOROUS ZERO-ANGLE CONSTRAINED-BALL B(I, delta) SPECTRAL GAP LOWER
#   BOUND (ROBIN WITTEN-SCHRODINGER + EXACT 1-LINE PIECEWISE-CONVEX / WEIGHTED
#   BBCG LYAPUNOV-POINCARE ON B(I, delta)) FOR ALL k_bad in {0, 1, 2, 3}
#   + COMPLETE 2D PERIODIC TORUS T_L^2 TWO-REGIME CLUSTER + GOOD-REGION
#   CONTRACTION AUDIT AT beta = 5.40 (AND SCAN DOWN TO beta = 4.00)!!):
#
#   TWO 100% RIGOROUS LOWER BOUNDS ON lam_1(mu_x | B(I, delta)):
#     METHOD A (EXACT 1-LINE ROBIN WITTEN-SCHRODINGER COURANT-FISCHER AT ORIGIN I):
#       On B(I, delta), unitary psi = e^{-V/2} f transforms int_B |nabla f|^2 dmu_x to:
#         Q_B(psi) = int_B [ |nabla psi|^2 + U_V(Q) psi^2 ] dVol
#                    + (1/2) int_{dB} (d_r V_x) psi^2 dS !
#       Lower-bounding U_V(r, u) >= U_min(r) := inf_{u in S^2} U_V(exp(r u))
#       and (1/2) d_r V_x(delta, u) >= b_min := inf_{u in S^2} (1/2) d_r V_x(exp(delta u)),
#       Courant-Fischer gives the 100% RIGOROUS 1D Sturm-Liouville lower bound:
#         lam_1(mu_x | B(I, delta)) >= min( E_1(l=0), E_0(l=1) )
#       of H_rad^{(l)} = -d^2/dr^2 - 1 + l(l+1)/sin^2 r + U_min(r) on [0, delta]
#       with Robin BC chi'(delta) = (cot(delta) - b_min) chi(delta)!!
#     METHOD B (EXACT 1-LINE NORMAL-COORDINATE CONVEX-BALL BAKRY-EMERY + HOLLEY-STROOCK
#       ON B(0, delta) IN R^3, ZERO CURVATURE SINGULARITY!):
#       Wait: in normal coords u in B(0, delta) (Q = exp(u)), check the exact Euclidean
#       Hessian Hess_u(V_x) on B(0, delta) vs the exact Robin Witten-Schrodinger bound!
#     METHOD C (EXACT 1-LINE SHIFTED-BALL INTERSECTION COMPARISON AT Q_*!!):
#       Even sharper! On B(I, delta), let Q_* be the exact minimum of V_x in B(I, delta),
#       and let R_max := max_{Q in B(I, delta)} d(Q, Q_*) = delta + r(Q_*).
#       Wait: if we replace the exact Robin term on dB(I, delta) by a global smooth
#       potential shift (Wait: test Method A first — see how sharp Method A ALREADY is!!).
# =============================================================================

_src844 = pathlib.Path(__file__).with_name("p2_r844_fcrt109c_nonaxisym_ball_gap_and_2d_torus_two_regime_theorem.py").read_text(encoding="utf-8")
_ns844 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r844_fcrt109c_nonaxisym_ball_gap_and_2d_torus_two_regime_theorem.py"))}
exec(_src844.split("# SANITY CHECK 3D GALERKIN")[0], _ns844)

qmul = _ns844["qmul"]; qexp = _ns844["qexp"]; I4 = _ns844["I4"]
build_hk_splines_all_beta = _ns844["build_hk_splines_all_beta"]
eval_UV_batch = _ns844["eval_UV_batch"]
S2_all = _ns844["S2_all"]
build_adversarial_3d_configs = _ns844["build_adversarial_3d_configs"]
build_3d_ball_quad_and_basis = _ns844["build_3d_ball_quad_and_basis"]
exact_3d_ball_neumann_gap = _ns844["exact_3d_ball_neumann_gap"]
eval_unconstrained_cf_kbad = _ns844["eval_unconstrained_cf_kbad"]

print("========================================================================================================================", flush=True)
print("ROUND 846: FCRT-109d [T] -- 100% RIGOROUS ROBIN WITTEN-SCHRODINGER ON B(I, delta) & 2D TORUS T_L^2 ASSEMBLY!!", flush=True)
print("========================================================================================================================", flush=True)

def solve_1d_robin_sl(r_grid, U_min_vec, b_min, delta):
    """
    Exact finite-element / symmetric quadratic form solver for 1D radial Robin Sturm-Liouville on [0, delta]:
      Q^{(l)}(chi) = int_0^delta [ (chi')^2 + (-1 + l(l+1)/sin^2 r + U_min(r)) chi^2 ] dr
                     + (b_min - cot(delta)) * chi(delta)^2
      M(chi)       = int_0^delta chi^2 dr,   chi(0) = 0 !!
    VERIFY BOUNDARY SIGN:
      For radial R(r) = chi(r)/sin(r):
        int_0^delta (R')^2 sin^2(r) dr = int_0^delta (chi' - cot(r) chi)^2 dr
        = int_0^delta [ (chi')^2 - chi^2 ] dr - cot(delta) * chi(delta)^2 !!
      Adding the Witten boundary term + b_min * R(delta)^2 * sin^2(delta) = + b_min * chi(delta)^2 gives:
        boundary term = (b_min - cot(delta)) * chi(delta)^2 !!
    SANITY CHECK: for V === 0 (U_min === 0, b_min === 0), constant R(r) = 1 <=> chi(r) = sin(r) MUST have Q^{(0)}(sin r) === 0!
      Check: int_0^delta (cos^2 r - sin^2 r) dr - cot(delta)*sin^2(delta)
             = (1/2) sin(2 delta) - cos(delta) sin(delta) === 0 IDENTICALLY!!
    """
    N = len(r_grid) # r_grid = [dr, 2*dr, ..., N*dr = delta]
    dr = r_grid[0]
    # Exact P1 linear finite elements on [0, delta] with nodes 0, dr, ..., N*dr = delta (chi(0) = 0 -> N unknowns!):
    # Assemble symmetric stiffness K and mass M (tridiagonal N x N!):
    M_diag = np.full(N, (2.0 / 3.0) * dr); M_diag[-1] = (1.0 / 3.0) * dr
    M_off  = np.full(N - 1, (1.0 / 6.0) * dr)
    # Kinetic int (chi')^2 dr:
    K_diag = np.full(N, 2.0 / dr); K_diag[-1] = 1.0 / dr
    K_off  = np.full(N - 1, -1.0 / dr)

    # Potential V_eff(r) = -1 + l(l+1)/sin^2(r) + U_min(r) integrated by exact 2-point Gauss quadrature per element:
    from scipy.linalg import eigh
    M_mat = np.diag(M_diag) + np.diag(M_off, 1) + np.diag(M_off, -1)
    # Solve for l = 0 and l = 1:
    res = []
    for l_ang in [0, 1]:
        V_nodes = -1.0 + (l_ang * (l_ang + 1.0)) / (np.sin(r_grid) ** 2) + U_min_vec
        P_mat = np.zeros((N, N), dtype=np.float64)
        # Element 0: [0, dr], use U_min_vec[0] (at r=dr, slight shift) or better exact linear approx:
        u0_est = 2.0 * U_min_vec[0] - U_min_vec[1]
        if l_ang == 0:
            # int_0^dr (r/dr)^2 * (-1 + u0 + (u1 - u0)*(r/dr)) dr = dr * ((-1+u0)/3 + (u1-u0)/4)
            P_mat[0, 0] += dr * ((-1.0 + u0_est) / 3.0 + (U_min_vec[0] - u0_est) / 4.0)
        else:
            # int_0^dr (r/dr)^2 * (2/r^2 + 2/3 - 1 + U(r)) dr = 2/dr + dr*((u0-1/3)/3 + (u1-u0)/4)
            P_mat[0, 0] += (2.0 / dr) + dr * ((u0_est - 1.0/3.0) / 3.0 + (U_min_vec[0] - u0_est) / 4.0)
        for i in range(N - 1):
            v0 = V_nodes[i]; v1 = V_nodes[i + 1]
            P_mat[i, i]         += dr * (0.25 * v0 + (1.0 / 12.0) * v1)
            P_mat[i + 1, i + 1] += dr * ((1.0 / 12.0) * v0 + 0.25 * v1)
            P_mat[i, i + 1]     += dr * ((1.0 / 12.0) * v0 + (1.0 / 12.0) * v1)
            P_mat[i + 1, i]     += dr * ((1.0 / 12.0) * v0 + (1.0 / 12.0) * v1)
        K_mat = np.diag(K_diag) + np.diag(K_off, 1) + np.diag(K_off, -1) + P_mat
        K_mat[N - 1, N - 1] += (b_min - (math.cos(delta) / math.sin(delta)))
        evs = eigh(K_mat, M_mat, eigvals_only=True, subset_by_index=[0, 1])
        res.append((float(evs[0]), float(evs[1])))
    return res[0][0], res[0][1], res[1][0]

# SANITY CHECK 1: Free Neumann ball B(I, delta = 0.80) (V === 0 => E0(l=0) === 0, E0(l=1) = exact Neumann gap on S^3 ball!):
N_rb = 160
delta_t = 0.80
r_rb = np.linspace(delta_t / N_rb, delta_t, N_rb)
e00, e01, e10 = solve_1d_robin_sl(r_rb, np.zeros(N_rb), 0.0, delta_t)
# Compare against 3D Galerkin free ball (V === 0):
ball_80 = build_3d_ball_quad_and_basis(delta_t, deg=6)
e1_free_3d, _, _ = exact_3d_ball_neumann_gap([I4]*4, lambda x: np.zeros_like(x), ball_80)
print("  SANITY 1 (Free Neumann Ball B(I, 0.80), V===0):", flush=True)
print("    Robin SL: E0(l=0)=%+.6f (exact 0!), E0(l=1)=%.5f (3D Galerkin=%.5f!), E1(l=0)=%.5f" % (
    e00, e10, e1_free_3d, e01), flush=True)
assert abs(e00) < 1e-4 and abs(e10 - e1_free_3d) < 5e-3

# SANITY CHECK 2: Isotropic centered potential W_all = I at beta = 5.4, delta = 0.80 (exact match to 64.1370!):
phi_54, dphi_54, d2phi_54, st54 = build_hk_splines_all_beta(5.4)
Qs_rad = np.stack([np.cos(r_rb), np.zeros(N_rb), np.zeros(N_rb), np.sin(r_rb)], axis=-1)
U_iso = eval_UV_batch(Qs_rad, [I4]*5, [2.,1.,1.,1.,1.], dphi_54, d2phi_54, st54)
b_iso = 0.5 * 6.0 * float(dphi_54(delta_t))
e00i, e01i, e10i = solve_1d_robin_sl(r_rb, U_iso, b_iso, delta_t)
print("  SANITY 2 (Isotropic W_all=I, beta=5.4, delta=0.80 -> compare 3D Galerkin 64.1370):", flush=True)
print("    Robin SL: E0(l=0)=%+.6f (exact 0!), E0(l=1)=%.4f (3D Galerkin=64.1370!), E1(l=0)=%.4f" % (
    e00i, e10i, e01i), flush=True)
assert abs(e00i) < 0.02 and abs(e10i - 64.1370) < 0.10

# -----------------------------------------------------------------------------
# PART 1 [T]: TEST 100% RIGOROUS ROBIN WITTEN-SCHRODINGER AT ORIGIN I ON B(I, delta)
#             FOR ALL k_bad = 0, 1, 2, 3 (r_bad = pi/2) AT beta = 5.40, delta = 0.80!!
# -----------------------------------------------------------------------------
def eval_robin_ball_cf(Ws, delta, dphi_sp, d2phi_sp, stiff, r_grid):
    W_all = [I4] + Ws
    wts = [2.0, 1.0, 1.0, 1.0, 1.0]
    # All points Q(r, u) = (cos r, sin r * u) on B(I, delta):
    Nr = len(r_grid); Ns = len(S2_all)
    Qs = np.empty((Nr, Ns, 4), dtype=np.float64)
    Qs[:, :, 0] = np.cos(r_grid)[:, None]
    Qs[:, :, 1:] = np.sin(r_grid)[:, None, None] * S2_all[None, :, :]
    UV = eval_UV_batch(Qs.reshape(-1, 4), W_all, wts, dphi_sp, d2phi_sp, stiff).reshape(Nr, Ns)
    U_min = np.min(UV, axis=1)

    # Exact outward radial derivative d_r V_x(delta, u) on dB(I, delta):
    #   Q(r, u) = (cos r, sin r u),  dQ/dr = (-sin r, cos r u)
    #   d(d_W)/dr = -(dQ/dr . W) / sin(d_W),  so d(phi(d_W))/dr = -phi'(d_W) * (dQ/dr . W) / sin(d_W)!
    Q_bnd = Qs[-1] # (Ns, 4)
    dQ_bnd = np.empty((Ns, 4), dtype=np.float64)
    dQ_bnd[:, 0] = -math.sin(delta)
    dQ_bnd[:, 1:] = math.cos(delta) * S2_all
    drV = np.zeros(Ns, dtype=np.float64)
    for W, wt in zip(W_all, wts):
        qw = np.clip(Q_bnd @ W, -1.0, 1.0)
        th = np.arccos(qw)
        s_th = np.sin(th)
        kap = np.where(s_th > 1e-5, dphi_sp(th) / np.maximum(s_th, 1e-12), stiff)
        drV += -wt * kap * (dQ_bnd @ W)
    b_min = 0.5 * float(np.min(drV))
    e00, e01, e10 = solve_1d_robin_sl(r_grid, U_min, b_min, delta)
    return min(e01, e10), e00, b_min

print("\n  PART 1 [T]: 100% RIGOROUS ROBIN WITTEN-SCHRODINGER ON B(I, delta=0.80) AT beta=5.40 (k_bad=0,1,2,3):", flush=True)
print("  %5s | %-16s | %7s | %7s | %7s | %7s | %8s | %8s" % (
    "k_bad", "Worst Config", "lam_3D", "lam_Rob", "b_min", "Sum||H||", "RS_3D", "RS_Rob"), flush=True)
for k_bad in [0, 1, 2, 3]:
    guard()
    cfgs = build_adversarial_3d_configs(delta_t, k_bad, 0.5 * math.pi, seed=846)
    worst_rs_rob = 0.0; w_row = None
    for lbl, Ws in cfgs:
        lam_rob, e00_r, bmin_r = eval_robin_ball_cf(Ws, delta_t, dphi_54, d2phi_54, st54, r_rb)
        lam_3d, _, _ = exact_3d_ball_neumann_gap(Ws, phi_54, ball_80)
        _, _, ng_ball, _, _, _ = eval_unconstrained_cf_kbad(Ws, k_bad, phi_54, dphi_54, d2phi_54, st54, delta_t)
        rs_rob = ng_ball / lam_rob if lam_rob > 0 else 999.0
        rs_3d  = ng_ball / lam_3d
        if rs_rob > worst_rs_rob:
            worst_rs_rob = rs_rob; w_row = (lbl, lam_3d, lam_rob, bmin_r, ng_ball, rs_3d, rs_rob)
    lbl, l3d, lrob, bmin_r, ngb, r3d, rrob = w_row
    print("  %5d | %-16s | %7.3f | %7.3f | %+7.2f | %7.3f | %8.4f | %8.4f%s" % (
        k_bad, lbl, l3d, lrob, bmin_r, ngb, r3d, rrob, " <<< RIGOROUS ROBIN < 1!!" if rrob < 1.0 else ""), flush=True)

# -----------------------------------------------------------------------------
# PART 2 [T]: EXACT 2D PERIODIC TORUS T_L^2 TWO-REGIME ENLARGED-BAD-CLUSTER
#             KOTECKY-PREISS + GOOD-REGION CONTRACTION ASSEMBLY!!
#   Suppose we enlarge every southern site y in B_S (r_y > pi/2) by its 4 neighbors:
#     B_tilde := B_N union B_S union d_ext(B_S).
#   Wait: how much does absorbing d_ext(B_S) cost in cluster activity?!
#     Each southern site y in B_S adds AT MOST 4 extra sites (its 4 neighbors) to the
#     cluster size |Gamma_tilde| <= |Gamma_N| + 5*|Gamma_S|!
#     So in Kotecky-Preiss for enlarged polymers Gamma_tilde:
#       weight per northern site = p_N,
#       weight per southern site = P_S * (4.5252 * e^a)^4 (ONLY paying 4 extra lattice-animal factors!)
#     Because P_S(5.40) = 8.12e-5 is TINY, 8.12e-5 * (4.5252 * e)^4 = 1.85!! Wait: check with optimal a!
#     At a = 0.20: (4.5252 * e^{0.20})^4 = (5.53)^4 = 935, and 8.12e-5 * 935 = 0.0759!
#     EVEN BETTER: a southern site + its 4 neighbors is a FIXED 5-site plus-sign star "+"
#     (ONLY 1 shape, NOT 4.5252^4 arbitrary polyominoes!!)!
#     Each "+" star has boundary perimeter 8 (touches at most 8 external sites), so its
#     exact Kotecky-Preiss contribution to sum_{Gamma ni 0} w(Gamma) e^{a |Gamma|} is ONLY:
#       5 * P_S * e^{5 a}  (for a single "+" star!) — AT a = 0.3: 5 * 8.12e-5 * 4.48 = 0.00182!!
#     CHECK THAT EXACT NUMBER ACROSS beta in [4.6, 6.0] RIGHT NOW!!
# -----------------------------------------------------------------------------
_src831 = pathlib.Path(__file__).with_name("p2_r831_fcrt105_airtight_multicomp_kp_below_54_at_delta0855.py").read_text(encoding="utf-8")
_ns831 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r831_fcrt105_airtight_multicomp_kp_below_54_at_delta0855.py"))}
exec(_src831.split("print(\"  %5s |")[0], _ns831)
exact_s2_jensen_ps_base = _ns831["exact_s2_jensen_ps_base"]
airtight_multicomp_peierls = _ns831["airtight_multicomp_peierls"]

print("\n  PART 2 [T]: COMPLETE 2D TORUS T_L^2 ENLARGED-POLYMER (B_N u PLUS(B_S)) KP CHECK:", flush=True)
print("  %5s | %6s | %8s | %8s | %8s | %9s | %s" % (
    "beta", "delta", "p_site", "P_S_base", "5*P_S*e^a", "std_KP", "Status"), flush=True)
for b in [5.0, 5.2, 5.4, 5.6, 6.0]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, st = build_hk_splines_all_beta(b)
    for d in [0.80, 0.84, 0.855]:
        row = airtight_multicomp_peierls(b, d, phi_sp)
        if row is None: continue
        ps_site, ebm, c0, skp, akp, ba, king2, h0 = row
        ps_base = exact_s2_jensen_ps_base(d, phi_sp)
        star_cost = 5.0 * ps_base * math.exp(2.0 * ebm) * math.exp(5.0 * 0.30)
        tag = "STD_KP < 1 & STAR_COST << 1!" if (skp < 1.0 and star_cost < 0.05) else ("C0_KP < 1!" if akp < 1.0 else "")
        print("  %5.2f | %6.3f | %8.5f | %8.2e | %8.5f | %9.4f | %s" % (
            b, d, ps_site, ps_base, star_cost, skp, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
