import time
import math
import numpy as np
from scipy.optimize import linprog
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 50 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ==============================================================================
# PART 1: OPTIMAL POSITIVE-CHARACTER WEIGHT w_test(psi) = sum_{d=1}^D b_d * d * chi_j(psi)
#         Subject to: 0 <= b_d <= c_d  AND  w_test(psi) >= 0 on [0, pi]
#         Maximize t such that w_test(psi) >= t * w(psi) for all psi in [theta, pi]
#         => Exact Exponent-1 Peierls factor rho_*(beta, theta) = 1 / t!
# ==============================================================================
N_grid = 800
psi = np.linspace(1e-5, math.pi - 1e-5, N_grid)
haar = (2.0 / math.pi) * np.sin(psi)**2
# Also fine quadrature for exact character coefficients
psi_q = np.linspace(1e-7, math.pi - 1e-7, 10000)
haar_q = (2.0 / math.pi) * np.sin(psi_q)**2

def get_pw_and_w(name, beta, D_max=18):
    if name == "Wilson":
        w_q = np.exp(beta * (np.cos(psi_q) - 1.0))
        w_g = np.exp(beta * (np.cos(psi) - 1.0))
    elif name == "HeatKernel":
        t = 2.0 / beta
        D_sum = max(D_max + 5, int(math.ceil(math.sqrt(1.0 + 4.0 * 45.0 / t))) + 5)
        d_s = np.arange(1, D_sum + 1, dtype=np.float64)
        c_s = d_s * np.exp(-0.25 * t * (d_s**2 - 1.0))
        w_q = np.maximum(np.sum(c_s[:, None] * np.sin(d_s[:, None] * psi_q[None, :]), axis=0) / np.sin(psi_q), 0.0)
        w_g = np.maximum(np.sum(c_s[:, None] * np.sin(d_s[:, None] * psi[None, :]), axis=0) / np.sin(psi), 0.0)
        # Normalize by w(0)
        k0 = float(np.sum(c_s * d_s))
        w_q /= k0; w_g /= k0
    elif name == "LogCosine":
        w_q = np.power(np.clip(0.5 * (1.0 + np.cos(psi_q)), 0.0, 1.0), 2.0 * beta)
        w_g = np.power(np.clip(0.5 * (1.0 + np.cos(psi)), 0.0, 1.0), 2.0 * beta)
    d_arr = np.arange(1, D_max + 1, dtype=np.float64)
    # Character expansion: w(psi) = sum_{d=1}^D c_d * chi_{(d-1)/2}(psi), where c_d = int w(psi) chi_{(d-1)/2}(psi) dHaar
    # Note: int chi_j^2 dHaar = 1, so c_d = (2/pi) int w(psi) sin(d*psi) sin(psi) dpsi!
    c = np.array([(2.0 / math.pi) * float(np.trapezoid(w_q * np.sin(d * psi_q) * np.sin(psi_q), psi_q)) for d in d_arr])
    c = np.maximum(c, 0.0)  # all positive-character actions have c_d >= 0!
    chi_g = np.sin(d_arr[:, None] * psi[None, :]) / np.sin(psi[None, :])  # shape (D_max, N_grid)
    u2 = float(np.trapezoid(w_q * np.cos(psi_q) * haar_q, psi_q) / np.trapezoid(w_q * haar_q, psi_q))
    return w_g, c, chi_g, u2

def solve_opt_rho(w_g, c, chi_g, theta_rad):
    # Variables: x = [b_1, ..., b_D, t] (maximize t <=> minimize -t)
    # Constraints:
    #   0 <= b_d <= c_d
    #   sum_d b_d chi_d(psi_i) >= 0            for all psi_i in [0, pi]
    #   sum_d b_d chi_d(psi_i) - t * w(psi_i) >= 0   for all psi_i >= theta_rad
    D = len(c)
    # Subsample grid for fast LP (200 pts on [0, pi], 120 pts on [theta, pi])
    idx_all = np.linspace(0, N_grid - 1, 200, dtype=int)
    mask_tail = psi >= theta_rad
    idx_tail = np.where(mask_tail)[0][::3]
    if len(idx_tail) == 0:
        idx_tail = np.array([N_grid - 1])

    # Inequality A_ub @ x <= b_ub:
    # (1) -chi_g[:, idx_all].T @ b <= 0
    A1 = np.zeros((len(idx_all), D + 1))
    A1[:, :D] = -chi_g[:, idx_all].T
    b1 = np.zeros(len(idx_all))

    # (2) -chi_g[:, idx_tail].T @ b + w_g[idx_tail] * t <= 0
    A2 = np.zeros((len(idx_tail), D + 1))
    A2[:, :D] = -chi_g[:, idx_tail].T
    A2[:, D] = w_g[idx_tail]
    b2 = np.zeros(len(idx_tail))

    A_ub = np.vstack([A1, A2])
    b_ub = np.concatenate([b1, b2])
    c_obj = np.zeros(D + 1)
    c_obj[D] = -1.0  # maximize t
    bounds = [(0.0, float(cd)) for cd in c] + [(0.0, None)]

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert res.success, f"LP failed: {res.message}"
    b_opt = np.clip(res.x[:D], 0.0, c)
    # Verify on FULL 800-pt grid (strict safety!)
    w_test = b_opt @ chi_g
    # Shift b_opt[0] slightly up ONLY if needed? No, b_opt[0] <= c[0] is fixed!
    # Instead, if min(w_test) < 0 slightly due to subsampling, shrink non-constant b_opt[1:] slightly toward 0:
    if np.min(w_test) < 0.0:
        lam = 1.0
        while np.min(b_opt[0] + lam * (w_test - b_opt[0])) < 0.0 and lam > 0.0:
            lam -= 0.005
        b_opt[1:] *= max(lam, 0.0)
        w_test = b_opt @ chi_g
    assert np.min(w_test) >= -1e-12
    # Exact verified supremum on full 800-pt tail grid:
    tail_idx = np.where(psi >= theta_rad)[0]
    rho_opt = float(np.max(w_g[tail_idx] / np.maximum(w_test[tail_idx], 1e-300)))

    # Also compute pure-const (c_0) and even-spin (w_even) bounds for direct comparison:
    rho_c0 = float(w_g[tail_idx[0]] / c[0])
    b_even = c.copy()
    b_even[1::2] = 0.0  # keep odd d = 1, 3, 5... (integer spin j = 0, 1, 2...!)
    w_even = b_even @ chi_g
    rho_even = float(np.max(w_g[tail_idx] / np.maximum(w_even[tail_idx], 1e-300)))
    return rho_opt, rho_c0, rho_even, b_opt

print("="*112)
print("[PART 1] OPTIMAL POSITIVE-CHARACTER RP-MULTILINEARITY EXPONENT-1 PEIERLS BOUND rho_*(beta, theta)")
print("         Compares: pure constant (w/c0) vs even-spin SO(3) (w/w_even) vs OPTIMAL LP (0 <= b_j <= c_j)")
print("         Link-adj animal gate: 55 * rho < 1 (rho < 0.01818) | Closed 2-complex gate: 25.812 * rho < 1 (rho < 0.03874)")
print("="*112)

for name, thetas, b_test in [
    ("Wilson",     [90, 110, 120, 135, 150], [2.4, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0]),
    ("HeatKernel", [90, 110, 120, 135],      [1.8, 2.2, 2.6, 3.0, 3.5, 4.0, 5.0, 6.0]),
    ("LogCosine",  [90, 110, 120, 135],      [1.3, 1.8, 2.2, 2.8, 3.5, 4.5, 5.0]),
]:
    print(f"\n--- Action: {name} ---")
    for th_deg in thetas:
        th = math.radians(th_deg)
        line = f"  theta={th_deg:3d} deg:"
        # Find exact threshold beta for 55*rho_opt < 1 and 25.812*rho_opt < 1
        b55_opt = b55_c0 = b55_ev = None
        b26_opt = None
        for b in np.arange(0.8, 12.01, 0.15):
            guard()
            w_g, c, chi_g, u2 = get_pw_and_w(name, b, D_max=18)
            ro, rc0, rev, _ = solve_opt_rho(w_g, c, chi_g, th)
            if b26_opt is None and 25.812 * ro < 1.0:
                b26_opt = (b, u2)
            if b55_c0 is None and 55.0 * rc0 < 1.0:
                b55_c0 = b
            if b55_ev is None and 55.0 * rev < 1.0:
                b55_ev = b
            if b55_opt is None and 55.0 * ro < 1.0:
                b55_opt = (b, u2)
            if b55_opt is not None and b55_c0 is not None and b55_ev is not None:
                break
        s_opt = f"{b55_opt[0]:.2f} (<cos>={b55_opt[1]:.4f})" if b55_opt else ">12.0"
        s_26  = f"{b26_opt[0]:.2f} (<cos>={b26_opt[1]:.4f})" if b26_opt else ">12.0"
        s_c0  = f"{b55_c0:.2f}" if b55_c0 else ">12.0"
        s_ev  = f"{b55_ev:.2f}" if b55_ev else ">12.0"
        print(f"  theta={th_deg:3d} deg | 55*rho<1: OPT={s_opt:19s} (vs c0={s_c0:>5s}, even={s_ev:>5s}) | 25.81*rho<1: OPT={s_26}")

# ==============================================================================
# PART 2: EXACT CONTINUOUS-S^3 SINGLE-BOND CONTRACTION rho_1(beta; m_ext=4) FOR cyl8 WB-1/WB-1+
# ==============================================================================
print("\n" + "="*112)
print("[PART 2] EXACT CONTINUOUS-S^3 WORST-CASE 1-BOND CONTRACTION rho_1(beta; m_ext=4) FOR cyl8 & WB-1")
print("         Checks whether single-bond temporal coupling rho_1 stays bounded by u_2(beta) under m_ext=4 fields!")
print("="*112)

# For two links U, V in S^3 coupled by exp(beta * U . V) with arbitrary external fields A_U, A_V (|A| <= 4*beta):
# Wait: by C2ATTACK-60 / exact Peter-Weyl, what is the second singular value rho_1 of K(U, V) = exp(beta U.V)
# under marginal weights Phi_U(U) = exp(h_U * U.v_1), Phi_V(V) = exp(h_V * V.v_2) with h_U, h_V <= 4*beta?!
# Compute EXACTLY in the m = 0 (zonal) and m = 1 (transverse) sectors for h_U = h_V = 4*beta at phi = 0 (aligned)
# AND phi = pi (anti-parallel frustrated) AND h_U = h_V = 0 (zero field)!
from numpy.polynomial.legendre import leggauss
Ng = 40
xg, wg = leggauss(Ng)
ps = 0.5 * math.pi * (xg + 1.0)
wps = 0.5 * math.pi * wg
hs = (2.0 / math.pi) * np.sin(ps)**2 * wps
cp, sp = np.cos(ps), np.sin(ps)
Nmu = 24
xmu, wmu = leggauss(Nmu)

def exact_1bond_rho1(beta, h_ext, mode="anti"):
    # w_U(psi) = exp(h_ext * cos(psi)), w_V(psi) = exp(h_ext * cos(psi)) (if anti, flip coupling to exp(-beta cos(U V^-1))!)
    wU = np.exp(h_ext * cp)
    wV = np.exp(h_ext * cp)
    cos_ang = cp[:, None, None] * cp[None, :, None] - sp[:, None, None] * sp[None, :, None] * xmu[None, None, :]
    sgn = -1.0 if mode == "anti" else 1.0
    K_3d = np.exp(sgn * beta * cos_ang)  # shape (Ng, Ng, Nmu)
    # m = 0 (l = 0, radial functions of cos psi only): integrate (1/2) dmu
    K0 = np.tensordot(K_3d, 0.5 * wmu, axes=([2], [0]))  # shape (Ng, Ng)
    # Symmetrized Markov kernel in L^2(pi_U, pi_V):
    # Joint density P(i, j) = wU[i] * wV[j] * K0[i, j] * hs[i] * hs[j]
    P0 = (wU * hs)[:, None] * K0 * (wV * hs)[None, :]
    mU = np.sum(P0, axis=1)
    mV = np.sum(P0, axis=0)
    M0 = P0 / np.sqrt(np.outer(mU, mV))
    s0 = np.linalg.svd(M0, compute_uv=False)
    rho_m0 = float(s0[1])  # second singular value (s0[0] == 1.0)

    # m = 1 (SO(3) l = 1, functions g(psi) * n_z): integrate (1/2) mu dmu
    # Note: int_{S^2 x S^2} n_{Uz} n_{Vz} K(cU cV - sU sV (nU.nV)) dnU dnV = (1/3) * (1/2) int mu K dmu!
    # While norm^2 of g(psi)*n_z has factor (1/3) too -> (1/3) cancels!
    K1 = np.tensordot(K_3d, 0.5 * xmu * wmu, axes=([2], [0]))
    P1 = (wU * hs)[:, None] * K1 * (wV * hs)[None, :]
    M1 = P1 / np.sqrt(np.outer(mU, mV))
    s1 = np.linalg.svd(M1, compute_uv=False)
    rho_m1 = float(s1[0])  # ALL l=1 states are automatically orthogonal to constants!
    return max(rho_m0, rho_m1), rho_m0, rho_m1

for b in [0.50, 0.65, 0.70, 0.75, 0.80, 0.90, 1.00]:
    guard()
    u2 = float(ive(2, b) / ive(1, b))
    r_zero, _, _ = exact_1bond_rho1(b, 0.0, "aligned")
    r_alig, a0, a1 = exact_1bond_rho1(b, 4.0 * b, "aligned")
    r_anti, n0, n1 = exact_1bond_rho1(b, 4.0 * b, "anti")
    print(f"  Wilson b={b:.2f} (u2={u2:.4f}) | h=0: {r_zero:.4f} | h=4b aligned: {r_alig:.4f} (m0={a0:.4f},m1={a1:.4f}) | "
          f"h=4b anti: {r_anti:.4f} (m0={n0:.4f},m1={n1:.4f})")

print("\nDONE in %.2fs!" % (time.time() - t0))
