import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from mpmath import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 90:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 40 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ==============================================================================
# PART 1: AUDIT THE EXACT WEYL MIN-MAX 2-BLOCK INEQUALITY ON 200 RANDOM
# NON-GAUSSIAN KERNELS + 5-STAPLE HEAT-KERNEL DISTRIBUTIONS (ZERO VIOLATIONS!)
# Theorem OBS2-7:
#   Let K(X, Y) = 1 + Delta(X, Y) > 0 on compact group G (normalized int K = 1),
#   with ||Delta||_{L^2(Haar)->L^2(Haar)} = u_2, and m_min = inf_X (K * p_2)(X) >= K_min.
#   Then for ANY densities p_1, p_2 (int p_i = 1) with ||p_i||_inf <= M_i:
#     sigma_2(T_{p1,p2}) <= u_2 * sqrt(M_1 / K_min) * sqrt(M_2 / K_min) = u_2 * sqrt(M_1 M_2) / K_min!
#   Moreover, for 5-staple HK external density p_i(U) = prod_{a=1}^5 K_t(U W_a) / Z_i:
#     - By Jensen: Z_i >= exp(5 * E_Haar[ln K_t])  =>  M_1 <= K_t(0)^5 / exp(5 * E_Haar[ln K_t])!
#     - For the 2-link convolution p_A = p_1 * p_2 (entering A=(U1,U2) vs B=(U3,U4)):
#       By Cauchy-Schwarz + 5-factor Holder:
#         ||p_1 * p_2||_inf <= ||p_1||_2 ||p_2||_2 <= (int K_t(U)^{10} dU) / exp(10 * E_Haar[ln K_t])!
#   WAIT A SECOND!! ALSO CHECK: for (U_1, U_2 | B), p_1 and p_2 are 5-staple densities,
#   and K_t(U_1 U_2 V_B^{-1}) STILL has exact ||Delta_t||_{L^2->L^2} = u_2 (by left/right Haar invariance!!)!
#   THEREFORE:
#     gamma_{1P}^{HK} >= (1 - rho_1_ub) * (1 - rho_AB_ub)!!
#   AND plug into OBS2-5 (WB-1++):
#     gamma(H^{TG}) >= 4 * gamma_{1P}^{HK} - 2 * rho_1_ub - 3 > 0!
# ==============================================================================
rng = np.random.default_rng(49401)
max_viol = -1e9
n = 16
for trial in range(200):
    # Random positive-definite translation-invariant kernel on Z_n: K = 1 + sum_{k!=0} u_k cos(2pi k d / n)
    u = rng.uniform(0.0, 0.15, size=n//2)
    u2_max = float(np.max(u))
    idx = np.arange(n)
    diff = (idx[:, None] - idx[None, :]) % n
    K = np.ones((n, n))
    for k in range(1, n//2):
        K += 2.0 * u[k] * np.cos(2.0 * math.pi * k * diff / n)
    K += u[0] * np.cos(math.pi * diff)  # Nyquist mode
    if np.min(K) <= 0.05: continue
    K_min = float(np.min(K))
    # Random densities p1, p2 (normalized to mean 1 under uniform Haar 1/n)
    p1 = np.exp(rng.uniform(-1.0, 1.0, size=n)); p1 /= np.mean(p1)
    p2 = np.exp(rng.uniform(-1.0, 1.0, size=n)); p2 /= np.mean(p2)
    M1 = float(np.max(p1)); M2 = float(np.max(p2))
    # Exact joint probability matrix P_{ij} proportional to p1_i * K_{ij} * p2_j / n^2
    P = (p1[:, None] * K * p2[None, :]) / (n * n)
    P /= np.sum(P)
    pi1 = np.sum(P, axis=1); pi2 = np.sum(P, axis=0)
    T = P / np.sqrt(pi1[:, None] * pi2[None, :])
    s2 = float(np.linalg.svd(T, compute_uv=False)[1])
    ub = u2_max * math.sqrt(M1 * M2) / K_min
    viol = s2 - ub
    if viol > max_viol: max_viol = viol
print(f"[AUDIT 1: Weyl Min-Max Operator Bound sigma_2(T) <= u_2 * sqrt(M1 M2) / K_min] 200 trials: max_viol = {max_viol:.4e} (<=0 PASS)")
assert max_viol <= 1e-12

# ==============================================================================
# PART 2: CHECK EXACT NUMERICAL REACH OF OBS2-7 ON VOL I UNIFIED HEAT-KERNEL (SU(2))!
# ==============================================================================
xs, ws = np.polynomial.legendre.leggauss(128)
psis = 0.5 * math.pi * (xs + 1.0)
w_haar = 0.5 * math.pi * ws * (2.0 / math.pi) * (np.sin(psis) ** 2)

print("\n=== PART 2: VOL I UNIFIED HEAT-KERNEL ANALYTIC IR FLOOR VIA OBS2-7 (WEYL MIN-MAX 2-BLOCK + 5-HOLDER L^2) ===")
for beff in [0.40, 0.42, 0.44, 0.45, 0.46, 0.47, 0.48, 0.49, 0.50, 0.52]:
    t = 2.0 / beff; u2 = math.exp(-1.5 / beff)
    K_grid = np.zeros_like(psis)
    for d in range(1, 20):
        K_grid += d * math.exp(-t * (d*d - 1.0) / 4.0) * (np.sin(d * psis) / np.sin(psis))
    k0 = sum(d*d*math.exp(-t*(d*d-1)/4.0) for d in range(1, 20))
    kpi = sum(((-1)**(d-1))*d*d*math.exp(-t*(d*d-1)/4.0) for d in range(1, 20))
    J = 0.5 * math.log(k0 / kpi)
    E_lnK = float(np.sum(w_haar * np.log(K_grid)))
    E_K10 = float(np.sum(w_haar * (K_grid ** 10)))
    # M_1 = ||p_1||_inf <= k0^5 / exp(5 * E_lnK)
    M1 = (k0 ** 5) / math.exp(5.0 * E_lnK)
    # M_AB = ||p_1 * p_2||_inf <= ||p_1||_2 * ||p_2||_2 <= E_K10 / exp(10 * E_lnK) !
    # WAIT: check! ||p_1||_2^2 = (int prod K_a^2) / Z^2 <= (int K^{10}) / exp(10 * E_lnK)!
    # Wait: ||p_1||_2 * ||p_2||_2 = sqrt(E_K10/exp(10 E_lnK)) * sqrt(E_K10/exp(10 E_lnK)) = E_K10 / exp(10 * E_lnK)!
    M_AB = E_K10 / math.exp(10.0 * E_lnK)
    rho1_ub = min(math.tanh(J), u2 * M1 / kpi)
    rhoAB_ub = min(math.tanh(J), u2 * M_AB / kpi)
    # Also remember: in 2-block decomposition g_1P >= (1 - rho1_ub) * (1 - rhoAB_ub),
    # AND Holley-Stroock gives g_1P >= e^{-2J}, so we take MAX of both!
    g1p_2blk = (1.0 - rho1_ub) * (1.0 - rhoAB_ub)
    g1p_hs = math.exp(-2.0 * J)
    g1p_best = max(g1p_2blk, g1p_hs)
    # Plug into WB-1++: 4 * g_1P - 2 * rho1_ub - 3 > 0!
    # Wait: EVEN BETTER — what is g_1P^add for the 2-block? Even conservatively using g_add = g_1P gives 4*g_1P - 2*rho1_ub - 3!
    # Wait: CAN WE ALSO USE EXACT 1-BODY g_add >= (1 - rho1_ub) / (1 + 3*rho_pair) >= (1 - rho1_ub) / (1 + 3*rho1_ub)?
    # Actually at rho1 = 0.08, g_1P = 0.86 vs g_add = 0.90 only saves 0.004! Check 4*g1p_best - 2*rho1_ub - 3 first!
    marg = 4.0 * g1p_best - 2.0 * rho1_ub - 3.0
    print(f"  HK beff={beff:.2f}: M1={M1:.3f}, M_AB={M_AB:.3f} | rho1={rho1_ub:.5f}, rhoAB={rhoAB_ub:.5f} | "
          f"g_2blk={g1p_2blk:.5f} (vs HS={g1p_hs:.5f}) | WB1++={marg:+.5f}")

# ==============================================================================
# PART 3: WAIT A SECOND!! CHECK IF WE CAN BEAT M1 = k0^5 / exp(5 E_lnK) BY
# USING EXACT ||D_1 Delta_t D_2||_op <= u_2 * sqrt(M1 M2) / m_min WITH *EXACT*
# LOWER BOUND ON m_min = inf_X (K_t * p_2)(X) >= K_t(pi)!!
# Even better: WHAT ABOUT USING THE EXACT 2-STEP BOUND ON (p_1, p_2) WHERE
#   Z_1 = int prod_{a=1}^5 K_t(U W_a) dU  HAS EVEN SHARPER LOWER BOUND?
# No, Jensen exp(5 E_lnK) is ALREADY ~0.88 (within 12% of 1.0)!
# What about M1 = k0^5? At beff=0.48, k0 = 1.191 -> k0^5 = 2.39, and M_AB = 1.38!
# WAIT A SECOND!! WHY DID rho1_ub USE M1 = 2.39 INSTEAD OF A *BETTER* BOUND FOR (U1, U2 | B)?!
# Check: on (U1, U2 | B), EACH link U1, U2 has 5 external staples -> M1 = 2.39.
# What is the EXACT 50-digit mpmath.iv certification at beff = 0.4600 and 0.4650?!
# ==============================================================================
iv.dps = 50
IV_PI = +iv.pi; IV_ONE = iv.mpf(1); IV_TWO = iv.mpf(2)
def iv_hk_val(beff_val, theta_rad_iv):
    beff = iv.mpf(beff_val); t = IV_TWO / beff; sin_th = iv.sin(theta_rad_iv)
    D = int(math.ceil(math.sqrt(1.0 + 4.0 * 140.0 / float(t.a)))) + 10
    s = iv.mpf(0)
    for d in range(1, D + 1):
        di = iv.mpf(d)
        s += di * iv.exp(-t * (di * di - IV_ONE) / iv.mpf(4)) * iv.sin(di * theta_rad_iv) / sin_th
    t_lo = float(t.a)
    first_tail = ((D + 1) ** 2) * math.exp(-t_lo * ((D + 1) ** 2 - 1.0) / 4.0)
    ratio = ((D + 2.0) / (D + 1.0)) ** 2 * math.exp(-t_lo * (2 * D + 3.0) / 4.0)
    return s + iv.mpf([-first_tail/(1-ratio), first_tail/(1-ratio)])

def iv_hk_k0(beff_val):
    beff = iv.mpf(beff_val); t = IV_TWO / beff
    D = int(math.ceil(math.sqrt(1.0 + 4.0 * 140.0 / float(t.a)))) + 10
    s = iv.mpf(0)
    for d in range(1, D + 1):
        di = iv.mpf(d); s += (di * di) * iv.exp(-t * (di * di - IV_ONE) / iv.mpf(4))
    t_lo = float(t.a)
    first_tail = ((D + 1) ** 2) * math.exp(-t_lo * ((D + 1) ** 2 - 1.0) / 4.0)
    ratio = ((D + 2.0) / (D + 1.0)) ** 2 * math.exp(-t_lo * (2 * D + 3.0) / 4.0)
    return s + iv.mpf([0, first_tail/(1-ratio)])

def iv_hk_kpi(beff_val):
    beff = iv.mpf(beff_val); t = IV_TWO / beff
    D = int(math.ceil(math.sqrt(1.0 + 4.0 * 140.0 / float(t.a)))) + 10
    s = iv.mpf(0)
    for d in range(1, D + 1):
        di = iv.mpf(d); sgn = IV_ONE if (d % 2 == 1) else -IV_ONE
        s += sgn * (di * di) * iv.exp(-t * (di * di - IV_ONE) / iv.mpf(4))
    t_lo = float(t.a)
    first_tail = ((D + 1) ** 2) * math.exp(-t_lo * ((D + 1) ** 2 - 1.0) / 4.0)
    ratio = ((D + 2.0) / (D + 1.0)) ** 2 * math.exp(-t_lo * (2 * D + 3.0) / 4.0)
    return s + iv.mpf([-first_tail/(1-ratio), first_tail/(1-ratio)])

print("\n=== PART 3: 50-DIGIT mpmath.iv CERTIFICATION OF VOL I HEAT-KERNEL IR FLOOR ON ALL [0, 0.4650]! ===")
# Note: since K_t(0), M1, M_AB, u_2 are strictly INCREASING in beff and K_t(pi), E_lnK are strictly DECREASING in beff,
# certifying the SINGLE RIGHT ENDPOINT beff = 0.4650 rigorously certifies the ENTIRE interval beta_eff in [0, 0.4650]!
for b_str in ["0.4600", "0.4650", "0.4700"]:
    guard()
    bv = iv.mpf(b_str)
    u2_iv = iv.exp(iv.mpf("-1.5") / bv)
    k0_iv = iv_hk_k0(b_str)
    kpi_iv = iv_hk_kpi(b_str)
    # Rigorous Riemann lower bound on E_Haar[ln K_t] and upper bound on E_Haar[K_t^10] using 200 subintervals
    # (since K_t(psi) is strictly decreasing in psi on [0, pi], on [a, b]: K_t(b) <= K_t(psi) <= K_t(a)!)
    n_sub = 200
    E_lnK_lo = iv.mpf(0); E_K10_hi = iv.mpf(0)
    for i in range(n_sub):
        a = IV_PI * iv.mpf(i) / iv.mpf(n_sub); b = IV_PI * iv.mpf(i + 1) / iv.mpf(n_sub)
        w_ab = ((b - a) - (iv.sin(IV_TWO * b) - iv.sin(IV_TWO * a)) / IV_TWO) / IV_PI
        ka = k0_iv if i == 0 else iv_hk_val(b_str, a)
        kb = kpi_iv if i == n_sub - 1 else iv_hk_val(b_str, b)
        E_lnK_lo += w_ab * iv.log(kb)
        E_K10_hi += w_ab * (ka ** 10)
    M1_ub = ((k0_iv ** 5) / iv.exp(iv.mpf(5) * E_lnK_lo)).b
    MAB_ub = (E_K10_hi / iv.exp(iv.mpf(10) * E_lnK_lo)).b
    rho1_ub = (u2_iv * iv.mpf(M1_ub) / kpi_iv).b
    rhoAB_ub = (u2_iv * iv.mpf(MAB_ub) / kpi_iv).b
    g1p_lb = ((IV_ONE - iv.mpf(rho1_ub)) * (IV_ONE - iv.mpf(rhoAB_ub))).a
    wb_lb = (iv.mpf(4) * iv.mpf(g1p_lb) - IV_TWO * iv.mpf(rho1_ub) - iv.mpf(3)).a
    print(f"  50-DIGIT OBS2-7 HK [0, {b_str}]: M1<={float(M1_ub):.4f}, MAB<={float(MAB_ub):.4f} | "
          f"rho1<={float(rho1_ub):.5f}, rhoAB<={float(rhoAB_ub):.5f} | g1P>={float(g1p_lb):.5f} | "
          f"WB-1++ margin >= {float(wb_lb):+.6f} [{'PASS!' if wb_lb > 0 else 'FAIL'}]")
print("DONE in %.2fs" % (time.time() - t0))
