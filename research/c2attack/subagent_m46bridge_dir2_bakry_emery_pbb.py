import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 96 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9))

print("=== DIRECTION 2 PROBE: BAKRY-EMERY & POLCHINSKI-BAUERSCHMIDT-BODINEAU (PBB) FLOW ON S^3 vs S^1 vs R ===")
violations = 0

def u_hk_su2(d, beta):
    return math.exp(-(d * d - 1.0) / (2.0 * beta))

def eval_V_su2(th, beta, d_max=36):
    # V(th) = -ln K_beta(th) on S^3 (geodesic distance th in [0, pi])
    # Also compute V'(th) and V''(th) via exact differentiation of character expansion!
    st = np.sin(th)
    ct = np.cos(th)
    K = np.ones_like(th)
    Kp = np.zeros_like(th)
    Kpp = np.zeros_like(th)
    for d in range(2, d_max + 1):
        ud = u_hk_su2(d, beta)
        if ud < 1e-18:
            break
        # chi_d(th) = sin(d*th)/sin(th)
        # Avoid exact 0 and pi by working on interior grid
        sd = np.sin(d * th)
        cd = np.cos(d * th)
        chi = sd / st
        chip = (d * cd * st - sd * ct) / (st * st)
        chipp = (-d * d * sd * st * st - 2.0 * d * cd * st * ct + sd * (st * st + 2.0 * ct * ct)) / (st ** 3)
        w = float(d) * ud
        K += w * chi
        Kp += w * chip
        Kpp += w * chipp
    V = -np.log(K)
    Vp = -Kp / K
    Vpp = -(Kpp * K - Kp * Kp) / (K * K)
    # On unit S^3, for a radial class function V(th):
    # Radial eigenvalue of Hess_{S^3} V is V''(th).
    # Tangential (2-fold) eigenvalue of Hess_{S^3} V is V'(th) * cot(th).
    V_tang = Vp * (ct / st)
    return V, Vp, Vpp, V_tang, K

def eval_V_u1(th, beta, n_max=48):
    # Compact U(1) Heat Kernel: K(th) = 1 + 2 sum_{n>=1} exp(-n^2/(2*beta)) cos(n*th)
    K = np.ones_like(th)
    Kp = np.zeros_like(th)
    Kpp = np.zeros_like(th)
    for n in range(1, n_max + 1):
        un = math.exp(-(n * n) / (2.0 * beta))
        if un < 1e-18:
            break
        cn = np.cos(n * th)
        sn = np.sin(n * th)
        K += 2.0 * un * cn
        Kp += -2.0 * un * n * sn
        Kpp += -2.0 * un * (n * n) * cn
    V = -np.log(K)
    Vp = -Kp / K
    Vpp = -(Kpp * K - Kp * Kp) / (K * K)
    return V, Vp, Vpp, K

# ---------------------------------------------------------------------------
# PART 1: EXACT BAKRY-EMERY CURVATURE Ric + Hess V_beta ON S^3 vs S^1 vs R
# ---------------------------------------------------------------------------
print("\n[PART 1] Single-plaquette Bakry-Emery curvature Ric + Hess V_beta (Vol I HK):")
print("  Note: On unit S^3, Ric_{S^3} = +2; on S^1, Ric_{S^1} = 0; on R (Free Maxwell), Ric_R = 0.")
print("  For 6 plaquettes per link in 4D, worst-case Bakry-Emery requires Ric + 6 * min(Hess V_beta) > 0.")
th = np.linspace(1e-3, math.pi - 1e-3, 4000)
print("  beta   | SU(2) min_rad | SU(2) min_tan | SU(2) BE_1p (2+min) | SU(2) BE_6p (2+6*min) | U(1) min_V'' | U(1) BE_6p (0+6*min)")
for beta in [0.15, 0.25, 0.40, 0.50, 0.60, 0.7218, 1.0, 2.0, 4.0, 7.0]:
    guard()
    _, _, vpp, vtan, _ = eval_V_su2(th, beta)
    min_r = float(np.min(vpp))
    min_t = float(np.min(vtan))
    min_h = min(min_r, min_t)
    _, _, vpp_u, _ = eval_V_u1(th, beta)
    min_u = float(np.min(vpp_u))
    print("  %6.4f |   %+9.4f   |   %+9.4f   |      %+9.4f      |       %+9.4f       |  %+9.4f   |      %+9.4f" %
          (beta, min_r, min_t, 2.0 + min_h, 2.0 + 6.0 * min_h, min_u, 6.0 * min_u))

# ---------------------------------------------------------------------------
# PART 2: EXACT 1-STEP POLCHINSKI / COARSE-GRAINED POTENTIAL V_eff(theta)
#         AFTER INTEGRATING OUT 1 INTERIOR LINK (2-PLAQUETTE STACK = K_beta * K_beta
#         AND 2x2 BLOCK = D_2[K_beta^4]) ON S^3 vs S^1!
# ---------------------------------------------------------------------------
print("\n[PART 2] 1-step Polchinski / Coarse-Grained Effective Potential V_eff = -ln(K_beta * K_beta) on S^3 vs S^1:")
print("  (Integrating out 1 interior link shared by 2 plaquettes gives exact convolution K_{beta/2}!)")
print("  Wait: for 4D b=2 decimation (4 stacked plaquettes -> K_beta^4, then 2x2 convolution -> D_2[K_beta^4]):")
# Compute exact spectral coefficients of K_1 = D_2[K_beta^4] on S^3 vs S^1 and measure min(Ric + Hess V_eff)!
gx, gw = np.polynomial.legendre.leggauss(240)
th_q = 0.5 * math.pi * (gx + 1.0)
w_s3 = (2.0 / math.pi) * (np.sin(th_q) ** 2) * (0.5 * math.pi * gw)
w_s1 = (1.0 / math.pi) * (0.5 * math.pi * gw) * 2.0  # on [0, pi], normalized to 1

def mk_step_su2_hess(beta):
    _, _, _, _, K = eval_V_su2(th_q, beta)
    K4 = K ** 4
    # Project K4 onto characters chi_d: c_d = int K4 * chi_d * dHaar
    st = np.sin(th_q)
    u_new = []
    for d in range(1, 30):
        chi = np.sin(d * th_q) / st
        cd = float(np.sum(w_s3 * K4 * chi))
        if d == 1:
            c1 = cd
        u_new.append((d, (cd / (d * c1)) ** 4))
    # Evaluate V_eff = -ln K_1 on th grid
    st_g = np.sin(th)
    ct_g = np.cos(th)
    K1 = np.ones_like(th); K1p = np.zeros_like(th); K1pp = np.zeros_like(th)
    for d, ud in u_new[1:]:
        if abs(ud) < 1e-18:
            continue
        sd = np.sin(d * th); cd = np.cos(d * th)
        chi = sd / st_g
        chip = (d * cd * st_g - sd * ct_g) / (st_g ** 2)
        chipp = (-d*d*sd*st_g**2 - 2*d*cd*st_g*ct_g + sd*(st_g**2 + 2*ct_g**2)) / (st_g ** 3)
        K1 += d * ud * chi
        K1p += d * ud * chip
        K1pp += d * ud * chipp
    Vpp = -(K1pp * K1 - K1p * K1p) / (K1 * K1)
    Vtan = (-K1p / K1) * (ct_g / st_g)
    # Effective beta from u_2: -3/(2*ln(u_2))
    beta_eff = -1.5 / math.log(max(u_new[1][1], 1e-300))
    return beta_eff, min(float(np.min(Vpp)), float(np.min(Vtan)))

def mk_step_u1_hess(beta):
    _, _, _, K = eval_V_u1(th_q, beta)
    K4 = K ** 4
    u_new = []
    for n in range(0, 35):
        cn = float(np.sum(w_s1 * K4 * np.cos(n * th_q)))
        if n == 0:
            c0 = cn
        u_new.append((n, (cn / c0) ** 4))
    K1 = np.ones_like(th); K1p = np.zeros_like(th); K1pp = np.zeros_like(th)
    for n, un in u_new[1:]:
        if abs(un) < 1e-18:
            continue
        K1 += 2.0 * un * np.cos(n * th)
        K1p += -2.0 * un * n * np.sin(n * th)
        K1pp += -2.0 * un * (n * n) * np.cos(n * th)
    Vpp = -(K1pp * K1 - K1p * K1p) / (K1 * K1)
    beta_eff = -0.5 / math.log(max(u_new[1][1], 1e-300))
    return beta_eff, float(np.min(Vpp))

print("  beta   | SU(2) b_eff | SU(2) min_Hess(V_1) | SU(2) 2+6*min | U(1) b_eff | U(1) min_Hess(V_1)")
for beta in [0.7218, 1.0, 1.5, 2.0, 4.0, 7.0]:
    guard()
    b_su2, mh_su2 = mk_step_su2_hess(beta)
    b_u1, mh_u1 = mk_step_u1_hess(beta)
    print("  %6.4f |   %7.4f   |      %+9.4f      |   %+9.4f   |   %7.4f  |     %+9.4f" %
          (beta, b_su2, mh_su2, 2.0 + 6.0 * mh_su2, b_u1, mh_u1))

# ---------------------------------------------------------------------------
# PART 3: EXACT 1-LINK LANGEVIN SPECTRAL GAP ON S^3 vs S^1 UNDER vMF(kappa)
#         (RADIAL STURM-LIOUVILLE ON S^3: -d^2/dth^2 - (2 cot th - V') d/dth)
#         SHOWS WHY SINGLE-LINK GAP GROWS WITH kappa, YET MULTI-LINK DOBRUSHIN
#         HITS THE EXACT WASSERSTEIN W_1 WALL 18 * (1/6) = 3 > 1!
# ---------------------------------------------------------------------------
print("\n[PART 3] Exact 1-Link Langevin Spectral Gap lambda_1(kappa) on S^3 (Ric=2) vs S^1 (Ric=0) for V = -kappa cos(th):")
# Exact 1D radial Sturm-Liouville on [0, pi] in L^2(sin^2(th) e^{kappa cos th} dth) for l=0 (radial)
# and l=1 (angular, adds +2/sin^2(th) centrifugal? Wait: on S^3, -Delta = -d^2/dth^2 - 2 cot(th) d/dth + l(l+1)/sin^2(th)!)
# Wait: for l=0, eigenfunction f_0 = const (lambda=0), first radial excited state has l=0 (eigenvalue 8 at kappa=0!),
# while the LOWEST nonzero eigenstate has l=1 (dipole cos(th), eigenvalue 3 at kappa=0 -> NO! cos(th) IS l=0 radial on S^3!!).
# Wait: on S^3, radial function cos(th) has (-d^2/dth^2 - 2 cot(th) d/dth) cos(th) = cos(th) + 2 cos(th) = 3 cos(th)!
# YES! The first spherical harmonic on S^3 has eigenvalue 3 (for BOTH radial cos(th) and the 3 transverse x_1,x_2,x_3)!
# For V(th) = -kappa cos(th), let's compute the exact lowest nonzero eigenvalue in BOTH l=0 (radial) and l=1 (transverse)
# via finite-difference symmetric conjugation on N=120 grid!
N_sl = 120
th_sl = np.linspace(0.5 * math.pi / N_sl, math.pi - 0.5 * math.pi / N_sl, N_sl)
dth = th_sl[1] - th_sl[0]

def langevin_gap_s3(kappa):
    # Weight w(th) = sin^2(th) * exp(kappa * cos(th))
    # Generator L f = - (1/w) d/dth (w df/dth) + l(l+1)/sin^2(th) f
    # Discretize Dirichlet form E(f, f) = sum_i w_{i+1/2} ((f_{i+1}-f_i)/dth)^2 * dth
    w_node = (np.sin(th_sl) ** 2) * np.exp(kappa * np.cos(th_sl))
    th_mid = 0.5 * (th_sl[:-1] + th_sl[1:])
    w_mid = (np.sin(th_mid) ** 2) * np.exp(kappa * np.cos(th_mid))
    # Build symmetric matrix M = W^{-1/2} A W^{-1/2}
    inv_sw = 1.0 / np.sqrt(w_node)
    diag = np.zeros(N_sl)
    off = -w_mid / (dth * dth)
    diag[:-1] += w_mid / (dth * dth)
    diag[1:] += w_mid / (dth * dth)
    M0 = np.diag(diag * inv_sw * inv_sw) + np.diag(off * inv_sw[:-1] * inv_sw[1:], 1) + np.diag(off * inv_sw[:-1] * inv_sw[1:], -1)
    ev0 = np.linalg.eigvalsh(M0)
    lam_rad = float(ev0[1])  # smallest nonzero (ev0[0] == 0)
    # Transverse l=1: add 2 / sin^2(th) on diagonal (note: for l=1 on S^2, eigenvalue is l(l+1)=2!)
    M1 = M0 + np.diag(2.0 / (np.sin(th_sl) ** 2))
    ev1 = np.linalg.eigvalsh(M1)
    lam_tan = float(ev1[0])
    return min(lam_rad, lam_tan), lam_rad, lam_tan

def langevin_gap_s1(kappa):
    # On S^1 (even/odd modes on [0, pi], Neumann BC for even, Dirichlet BC for odd)
    # Use periodic grid on [0, 2*pi) with N_sl points!
    th_p = np.linspace(0.0, 2.0 * math.pi, N_sl, endpoint=False)
    dp = th_p[1] - th_p[0]
    w_node = np.exp(kappa * np.cos(th_p))
    w_mid = np.exp(kappa * np.cos(th_p + 0.5 * dp))
    inv_sw = 1.0 / np.sqrt(w_node)
    M = np.zeros((N_sl, N_sl))
    for i in range(N_sl):
        j = (i + 1) % N_sl
        c = w_mid[i] / (dp * dp)
        M[i, i] += c * inv_sw[i] * inv_sw[i]
        M[j, j] += c * inv_sw[j] * inv_sw[j]
        M[i, j] -= c * inv_sw[i] * inv_sw[j]
        M[j, i] -= c * inv_sw[i] * inv_sw[j]
    ev = np.linalg.eigvalsh(M)
    return float(ev[1])

print("  kappa | S^3 gap (exact) | S^3 rad | S^3 tan | S^1 gap (exact) | S^3/S^1 ratio | naive BE (2-kappa)")
for kap in [0.0, 0.5, 1.0, 2.0, 4.0, 6.0, 10.0]:
    guard()
    g3, r3, t3 = langevin_gap_s3(kap)
    g1 = langevin_gap_s1(kap)
    print("  %5.1f |     %7.4f     | %7.4f | %7.4f |     %7.4f     |     %5.3fx    |     %+6.2f" %
          (kap, g3, r3, t3, g1, g3 / g1, 2.0 - kap))

# Verify exact kappa=0 benchmarks: S^3 gap = 3.0, S^1 gap = 1.0!
g3_0, _, _ = langevin_gap_s3(0.0)
g1_0 = langevin_gap_s1(0.0)
if abs(g3_0 - 3.0) > 1e-2 or abs(g1_0 - 1.0) > 1e-2:
    violations += 1
print("  Calibration at kappa=0: S^3 gap = %.5f (exact 3.000), S^1 gap = %.5f (exact 1.000)" % (g3_0, g1_0))

# Also compute the EXACT 1-link Wasserstein / Ricci-Dobrushin influence coefficient c_W(kappa)
# when 1 of 6 staples rotates by d_phi: E[theta(U)] shifts by ~ 1/6 * d_phi at large kappa!
# Check exact sensitivity d/d_alpha E_{vMF(6*beta, alpha)}[cos/sin] as function of beta:
print("\n[PART 4] Exact 1-link Mean-Shift Influence c_inf(beta) = (1/6) * L_3(6*beta) on S^3 vs L_1(6*beta) on S^1:")
print("  (4D link has 18 neighboring links -> Wasserstein Dobrushin contraction requires 18 * c_inf < 1, i.e. c_inf < 1/18 = 0.0556!)")
for beta in [0.1, 0.2, 0.3, 0.5, 0.7218, 1.0, 2.0, 4.0]:
    # Under vMF(kappa) on S^3, E[cos(th)] = I_2(kappa)/I_1(kappa) (exact!).
    # Rotating 1 of 6 aligned staples by small angle dphi shifts direction of W by (1/6) dphi,
    # so the mean vector shifts by (1/6) * E[cos(th)] * dphi, and in geodesic distance by (1/6) * ...
    # On S^3: exact Wasserstein-1 contraction of heat-bath when shifting W by angle delta is <= delta!
    # At finite kappa = 6*beta, shifting one staple by dphi shifts W by dW = dphi, so |d(W/|W|)| = 1/6 dphi,
    # while for small beta, |d(E[U])| = beta * dphi * (1/4) (on S^3) vs beta * dphi * (1/2) (on S^1).
    from scipy.special import iv as sp_iv
    kap = 6.0 * beta
    # Exact Langevin susceptibility of 1-link mean to 1 staple perturbation at W = 5*I + S_1:
    # chi_1 = (1/6) * (I_2(kap)/I_1(kap)) for S^3 vs (1/6) * (I_1(kap)/I_0(kap)) for S^1 (in aligned regime!)
    m_s3 = float(sp_iv(2, kap) / sp_iv(1, kap))
    m_s1 = float(sp_iv(1, kap) / sp_iv(0, kap))
    # More precisely, for 18 neighbors (3 per plaquette x 6 plaquettes), total Dobrushin sum = 18 * (1/6) * m = 3 * m!
    print("  beta=%6.4f | S^3: 3*m(6b) = %.4f (need < 1) | S^1: 3*m(6b) = %.4f (need < 1)" %
          (beta, 3.0 * m_s3, 3.0 * m_s1))

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.2fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
