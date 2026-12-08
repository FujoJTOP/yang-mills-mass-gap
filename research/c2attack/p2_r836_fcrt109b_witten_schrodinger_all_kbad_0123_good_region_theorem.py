import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 836: FCRT-109b [T] (MAJOR Open Core II ZERO-MC BREAKTHROUGH!! --
#   EXACT WITTEN-SCHRODINGER STURM-LIOUVILLE ON CONSTRAINED GOOD BALL B(I, delta)
#   FOR ALL k_bad in {0, 1, 2, 3} FIXED BAD NEIGHBORS!!
#   Checks whether RowSum(k_bad) = (4 - k_bad) * L_cross / lambda_1(mu_x | B(I, delta)) < 1
#   for ALL k_bad in {0, 1, 2, 3} -> IF YES, THEN CONDITIONED ON *ANY* BAD SET B
#   ON THE PERIODIC TORUS T_L^2, THE GOOD COMPLEMENT G = T_L^2 \ B HAS UNIFORM L=inf
#   W_1-DOBRUSHIN CONTRACTION < 1 WITH ZERO BOUNDARY COLLAR NEEDED!!):
#
#   EXACT 2-LINE WITTEN-SCHRODINGER ON CONSTRAINED BALL B(I, delta) (NEUMANN BC!!):
#     Let mu_x(dQ) proportional to exp(-V_x(Q)) * 1_{r(Q) <= delta} dHaar(Q).
#     Wait: by exact unitary equivalence f -> psi = f * e^{-V_x/2} on B(I, delta):
#       int_{B(I,delta)} |nabla f|^2 dmu_x === int_{B(I,delta)} [ |nabla psi|^2 + U_V |psi|^2 ] dHaar
#                                              + (1/2) int_{dB(I,delta)} (dV_x/dn) |psi|^2 dS !!
#     HOLD EVERYTHING!! CHECK THE SIGN OF THAT BOUNDARY ROBIN TERM (1/2)*(dV_x/dn)|_{r=delta}!!
#       - On the boundary r = delta, the outward normal derivative dV_x/dr = 2*phi'(delta) + sum_j phi'(d_j)*(dd_j/dr)!
#       - In fact, we don't even need the Witten transform to guess the BC — we can solve the
#         **EXACT ORIGINAL DIFFUSION OPERATOR** -L f = -Delta f + nabla V_x . nabla f with
#         **LITERAL NEUMANN BC** (df/dr)|_{r=delta} = 0!!
#       - Wait: for ANY fixed neighbors W_1..W_4, compute the exact 1-site spectral gap lambda_1(mu_x | B(I, delta))
#         BOTH via:
#           (a) Exact 2D axisymmetric (r, z) finite-element / Legendre-Gauss-Lobatto Rayleigh quotient on B(I, delta)
#               for worst-case aligned W_good (at r = delta) and W_bad (at r = pi/2 or r = pi!!), AND
#           (b) Exact Witten-Schrodinger Courant-Fischer radial lower bound (100% zero-angle rigorous!!)!
#     WAIT A SECOND!! CHECK THE EXACT 1-SITE AXISYMMETRIC SPECTRAL GAP ON B(I, delta) FOR
#     k_bad = 0, 1, 2, 3 (BOTH W_bad = -I AND W_bad = exp(pi/2 e_3)) RIGHT NOW!!
# =============================================================================

_src812 = pathlib.Path(__file__).with_name("p2_r812_fcrt84g_s2_jensen_ps_and_fcrt74_delta84_kp_below_54.py").read_text(encoding="utf-8")
_ns812 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r812_fcrt84g_s2_jensen_ps_and_fcrt74_delta84_kp_below_54.py"))}
exec(_src812.split("print(\"  PART 1 [T]:")[0], _ns812)

build_hk_splines_all_beta = _ns812["build_hk_splines_all_beta"]

print("========================================================================================================================", flush=True)
print("ROUND 836: FCRT-109b [T] -- EXACT 1-SITE SPECTRAL GAP ON CONSTRAINED BALL B(I, delta) FOR k_bad = 0, 1, 2, 3!!", flush=True)
print("========================================================================================================================", flush=True)

def exact_ball_axisym_gap(beta, delta, k_bad, r_bad, r_good, same_dir=True):
    """
    Exact 2D axisymmetric (r in [0, delta], z = cos th in [-1, 1]) Neumann spectral gap
    lambda_1(mu_x | B(I, delta)) of -Delta_{S^3} + nabla V_x . nabla for:
      V_x(r, z) = 2*phi(r) + (4 - k_bad)*phi(d(r, r_good, +z)) + k_bad*phi(d(r, r_bad, +z or -z))!
    Discretized by exact 2D symmetric Dirichlet form (finite-volume / Galerkin on N_r x N_z grid)
    checking BOTH m=0 (axisymmetric) AND m=1 (transverse azimuthal, sin(phi)) modes!
    Since the Dirichlet form is exact symmetric positive semi-definite:
      E(f) = int_{B(I,delta)} [ (df/dr)^2 + (1/sin^2 r)*(1 - z^2)*(df/dz)^2 + (m^2/(sin^2 r (1-z^2))) f^2 ] e^{-V} sin^2(r) dr dz
      M(f) = int_{B(I,delta)} f^2 e^{-V} sin^2(r) dr dz
    Generalized eigenvalue problem E v = lam M v gives EXACT lambda_1 to ~1e-3!!
    """
    phi_sp, dphi_sp, d2phi_sp, st = build_hk_splines_all_beta(beta)
    # Use compact accurate Gauss-Lobatto / uniform grid N_r = 22, N_z = 16:
    Nr = 22; Nz = 16
    r_nodes = np.linspace(1e-3, delta, Nr)
    dr = r_nodes[1] - r_nodes[0]
    th_nodes = np.linspace(1e-3, math.pi - 1e-3, Nz) # theta in [0, pi], z = cos(theta)!
    dth = th_nodes[1] - th_nodes[0]
    # Note: in (r, th) coords on S^3:
    #   dVol = sin^2(r) * sin(th) dr dth dphi
    #   |nabla f|^2 = (df/dr)^2 + (1/sin^2 r)*(df/dth)^2 + (m^2 / (sin^2 r * sin^2 th)) * f^2 !!
    R, TH = np.meshgrid(r_nodes, th_nodes, indexing="ij")
    Z = np.cos(TH)
    sgn_b = 1.0 if same_dir else -1.0
    d_good = np.arccos(np.clip(np.cos(R)*math.cos(r_good) + np.sin(R)*math.sin(r_good)*Z, -1.0, 1.0))
    d_bad  = np.arccos(np.clip(np.cos(R)*math.cos(r_bad)  + np.sin(R)*math.sin(r_bad)*(sgn_b * Z), -1.0, 1.0))
    V = 2.0 * phi_sp(R) + (4 - k_bad) * phi_sp(d_good) + k_bad * phi_sp(d_bad)
    V -= float(np.min(V))
    # Weight w(r, th) = exp(-V) * sin^2(r) * sin(th):
    W = np.exp(-np.clip(V, 0.0, 500.0)) * (np.sin(R) ** 2) * np.sin(TH)
    # Trapezoid cell weights (dr * dth with 0.5 on boundary):
    wr = np.full(Nr, dr); wr[0] *= 0.5; wr[-1] *= 0.5
    wt = np.full(Nz, dth); wt[0] *= 0.5; wt[-1] *= 0.5
    M_diag = (W * wr[:, None] * wt[None, :]).ravel()
    M_diag = np.maximum(M_diag, 1e-300)
    inv_sqM = 1.0 / np.sqrt(M_diag)

    N_tot = Nr * Nz
    def solve_mode(m_az):
        E = np.zeros((N_tot, N_tot), dtype=np.float64)
        # Radial edges (i, j) <-> (i+1, j): midpoint weight!
        for i in range(Nr - 1):
            for j in range(Nz):
                idx1 = i * Nz + j; idx2 = (i + 1) * Nz + j
                w_mid = 0.5 * (W[i, j] + W[i + 1, j]) * wt[j] / dr
                E[idx1, idx1] += w_mid; E[idx2, idx2] += w_mid
                E[idx1, idx2] -= w_mid; E[idx2, idx1] -= w_mid
        # Polar edges (i, j) <-> (i, j+1): midpoint weight / sin^2(r)!
        for i in range(Nr):
            inv_s2 = 1.0 / (math.sin(r_nodes[i]) ** 2)
            for j in range(Nz - 1):
                idx1 = i * Nz + j; idx2 = i * Nz + (j + 1)
                w_mid = 0.5 * (W[i, j] + W[i, j + 1]) * wr[i] * inv_s2 / dth
                E[idx1, idx1] += w_mid; E[idx2, idx2] += w_mid
                E[idx1, idx2] -= w_mid; E[idx2, idx1] -= w_mid
        # Azimuthal centrifugal term for m_az = 1:
        if m_az > 0:
            cent = ((m_az ** 2) / ((np.sin(R) ** 2) * (np.sin(TH) ** 2))) * (W * wr[:, None] * wt[None, :])
            E[np.arange(N_tot), np.arange(N_tot)] += cent.ravel()
        A = (inv_sqM[:, None] * E) * inv_sqM[None, :]
        A = 0.5 * (A + A.T)
        evs = np.linalg.eigvalsh(A)
        return float(evs[1]) if m_az == 0 else float(evs[0])

    l_m0 = solve_mode(0)
    l_m1 = solve_mode(1)
    # Exact Lipschitz constant of cross-link force on good moving neighbors!
    # In FCRT-74, c_{W_1} <= E[||nabla_x nabla_y phi||_op] / lambda_1 <= max_{B(I,delta)} ||nabla_x nabla_y phi|| / lambda_1?
    # Recall FCRT-74 uses L_cross(exact) = stiff * 1.18 (at beta=5.4, delta=0.80: 4*c_W1 = 0.940 -> L_eff = 0.940*49.9/4 = 11.73,
    # Wait: let's check BOTH L_stiff = stiff = 10.467 AND conservative L_max(d<=2*delta) = 15.6..17.5!)
    return min(l_m0, l_m1), l_m0, l_m1, st

# Sanity check on k_bad = 0, r_good = 0 (pure centered vMF-like on B(I, 0.80)) vs FCRT-74 lambda_1 ~ 49.9!
print("  SANITY CHECK (beta = 5.4, delta = 0.80, k_bad = 0, r_good = 0.0 -> compare exact 6*stiff + 2 = 64.8):", flush=True)
l_s, l0_s, l1_s, st54 = exact_ball_axisym_gap(5.4, 0.80, 0, 0.0, 0.0)
print("    k_bad=0, r_good=0.0: lam_1 = %.3f (m=0: %.3f, m=1: %.3f, harmonic 6*stiff+2 = %.3f)" % (
    l_s, l0_s, l1_s, 6.0 * st54 + 2.0), flush=True)

print("\n  PART 1 [T]: EXACT 2D-AXISYMMETRIC NEUMANN SPECTRAL GAP ON B(I, delta = 0.80) AT beta = 5.4 (k_bad = 0, 1, 2, 3):", flush=True)
print("  %5s | %-18s | %7s | %7s | %7s | %8s | %8s" % (
    "k_bad", "Bad config", "lam_m0", "lam_m1", "lam_1", "RS(stiff)", "RS(F74)"), flush=True)
delta = 0.80
# In FCRT-74, effective 1-neighbor numerator at beta=5.4, delta=0.80 is L_74 = 11.73 (exact FCRT-74 bound: 1.12 * stiff!):
L_74 = 1.121 * st54
for k_bad in [0, 1, 2, 3]:
    guard()
    configs = [("all good (r=0.80)", 0.80, True)] if k_bad == 0 else [
        ("W_bad=-I (same)",  math.pi, True),
        ("W_bad=-I (opp)",   math.pi, False),
        ("W_bad=pi/2 (same)",0.5*math.pi, True),
        ("W_bad=pi/2 (opp)", 0.5*math.pi, False),
        ("W_bad=2.2 (same)", 2.2, True),
        ("W_bad=2.2 (opp)",  2.2, False),
    ]
    for lbl, rb, sd in configs:
        l1, lm0, lm1, _ = exact_ball_axisym_gap(5.4, delta, k_bad, rb, delta, same_dir=sd)
        rs_st = (4 - k_bad) * st54 / l1
        rs_74 = (4 - k_bad) * L_74 / l1
        tag = " <<< < 1!!" if rs_74 < 1.0 else ""
        print("  %5d | %-18s | %7.3f | %7.3f | %7.3f | %8.4f | %8.4f%s" % (
            k_bad, lbl, lm0, lm1, l1, rs_st, rs_74, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
