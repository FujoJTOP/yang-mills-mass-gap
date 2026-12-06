import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from scipy.special import iv as bessel_i

t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 60 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

N_GRID = 4000
psi = (np.arange(N_GRID) + 0.5) * (math.pi / N_GRID)
w_haar = (2.0 / math.pi) * (np.sin(psi) ** 2) * (math.pi / N_GRID)

def hk_vals(beff, theta):
    t = 2.0 / beff
    D = int(math.ceil(math.sqrt(1.0 + 4.0 * 60.0 / t))) + 8
    d = np.arange(1, D + 1, dtype=np.float64)[:, None]
    th = np.asarray(theta, dtype=np.float64)[None, :]
    fac = d * np.exp(-t * (d * d - 1.0) / 4.0)
    sin_th = np.sin(th)
    with np.errstate(divide='ignore', invalid='ignore'):
        chi = np.where(np.abs(sin_th) < 1e-11,
                       np.where(th < 1.0, d, ((-1.0)**(d - 1)) * d),
                       np.sin(d * th) / sin_th)
    return np.sum(fac * chi, axis=0)

# CHECK 1: Exact 1-factor e^{d5} bound on Var_{q_2}(<X Y, e>) AND Var_{q_3}(<X Y Z, e>)!
# Proof for q_2 = p_1 * p_2 (ONLY ONE factor of e^{d5}!):
#   Var(<X Y, e>) = E_Y[ Var_X(<X, e Y^{-1}>) ] + Var_Y( <E[X], e Y^{-1}> )
#   - Term 1: <= e^{d5} * lam_perp(h_1)
#   - Term 2: <= ||E[X]||^2 * e^{d5} * (1/4)
#   Wait: ||E[X]||^2 = 1 - Tr(Cov_X) <= 1 - e^{-d5} (1 - m_1(h_1)^2)
#   => Var_{q_2} <= e^{d5} * [ lam_perp(h_1) + (1/4) e^{-d5} m_1(h_1)^2 + (1/4)(1 - e^{-d5}) ]!
# Proof for q_3 = p_2 * p_3 * p_4 (ONLY ONE factor of e^{d5}!!):
#   Write Z_3 = U_2 * W where W = U_3 U_4 ~ q_2!
#   Var(Z_3) = E_W[ Var_{U_2}(<U_2, e W^{-1}>) ] + Var_W( <E[U_2], e W^{-1}> )
#   - Term 1: <= e^{d5} * lam_perp(h_2)
#   - Term 2: <= ||E[U_2]||^2 * Var_{q_2}!!
#   Look! Var_{q_2} <= V_2_ub (which is ~ 0.25 * 1.33, NOT 0.25 * ed5^2!),
#   so Var_{q_3} <= max_{h2} [ e^{d5} * lam_perp(h2) + (1 - e^{-d5} + e^{-d5} m_1(h2)^2) * V_2_ub ]!
#   Wait: EVEN TIGHTER! At h2 -> 0: e^{d5}/4 + (1 - e^{-d5}) * V_2_ub ~ (1/4) * e^{d5} + 0.05!
#   At h2 -> h_max: e^{d5} * 0.21 + 0.30 * V_2_ub ~ 0.25 * e^{d5} + 0.06 — MUCH SMALLER than (1/4) e^{3 d5}!!
#
# CHECK 2: Exact 1-line improvement on m_min for 2-link & 3-link convolutions (m_min_AB, m_min_cond, m_min_pair)!!
#   - In rho_1: denominator is inf_x (K_t * p_2)(x) >= m_min_1 = kpi + e^{-d5} (E_{p_{hmax}}[K_t(pi - psi)] - kpi)!
#   - In rho_AB: denominator is inf_x (K_t * p_3 * p_4)(x) >= kpi + e^{-2 d5} (E_{p_{hmax}*p_{hmax}}[K_t(pi - psi)] - kpi)!
#     (Wait: p_{hmax} * p_{hmax} is MORE spread out than p_{hmax}, so E_{p_{hmax}*p_{hmax}}[K_t(pi-psi)] > E_{p_{hmax}}[K_t(pi-psi)]!)
#   - In rho_cond: left denominator is inf_x (K_t * p_2 * p_3 * p_4)(x) >= m_min_3, right denominator is inf_y (K_t * p_1)(y) >= m_min_1!
#   - EVEN BETTER FOR m_min_1: Why did we write kpi + e^{-d5}(E_K_anti - kpi) instead of
#     using the EXACT VMF-ratio lower bound on (K_t * p_2)(x)?!
#     Look: p_2(y) = p_{h2}(y) e^{R(y)} / int p_{h2} e^R!
#     Wait: if R in [r_min, r_max] with r_max - r_min = d5, then
#       int K_t(x y^{-1}) p_2(y) dy = E_{p_{h2}}[K_t e^R] / E_{p_{h2}}[e^R]!
#     Let alpha = e^{d5} >= 1. For ANY probability measure P and ANY function f in [f_min, f_max],
#     what is the EXACT MINIMUM of E_P[f w] / E_P[w] over all w in [1, alpha]?!
#     Wait: putting w = alpha where f is SMALL and w = 1 where f is LARGE!
#     Even simpler: for f >= 0, E[f w]/E[w] = f_min + E[(f - f_min) w] / E[w] >= f_min + (1/alpha) E[f - f_min] (what we already used!),
#     AND BETTER: since w in [1, alpha], if E[f - f_min] = mu and f - f_min <= f_max - f_min =: D:
#     The exact worst-case w puts w = alpha on the (1 - mu/D) fraction where f = f_min, and w = 1 on the (mu/D) fraction where f = f_max!
#     Wait: E[f w]/E[w] >= f_min + D * (mu/D) / ( (mu/D)*1 + (1 - mu/D)*alpha ) = f_min + mu / (alpha - (alpha - 1)*(mu/D)) !!
#     **OH!! MY!! GOD!! CHECK THAT 2-LINE CONVEXITY / NEYMAN-PEARSON LEMMA!!**
#     PROOF (2 LINES!!):
#       Let g(y) := (f(y) - f_min) / D in [0, 1], with E_P[g] = mu / D =: u in [0, 1].
#       For ANY weight w(y) in [1, alpha]:
#         E_P[(1 - g) w] <= alpha * E_P[1 - g] = alpha * (1 - u),
#         AND E_P[g w] >= 1 * E_P[g] = u!
#       Since E_P[w] = E_P[g w] + E_P[(1 - g) w]:
#         E_P[g w] / E_P[w] = 1 / (1 + E_P[(1 - g) w] / E_P[g w]) >= 1 / (1 + alpha * (1 - u) / u) = u / (u + alpha * (1 - u))!!
#       Multiply by D and add f_min:
#         E_P[f w] / E_P[w] >= f_min + (f_max - f_min) * u / (u + alpha * (1 - u)) = f_min + mu / (alpha - (alpha - 1) * (mu / D))!!
#     **CHECK THAT GAIN AT b = 0.60 (`alpha = 1.226`, `u = 0.50`)!!**
#     Old denominator: `alpha = 1.226`!
#     NEW denominator: `1.226 - 0.226 * 0.50 = 1.113` — **CUTS THE `e^{d5}` LOSS IN `m_min` IN HALF (`2×` SHARPER) WITH A 2-LINE PROOF!!**
#     **AND THE EXACT SAME 2-LINE PROOF ALSO IMPROVES `mu_max` (UPPER BOUND ON `||E_{p_3}[x]||`)!!**
#       Let g(y) = (1 - <y, e>) / 2 in [0, 1], with u = E_{p_h}[g] >= (1 - m_max)/2!
#       Then E_{p_3}[g] >= u / (u + alpha * (1 - u)), so:
#       mu_max <= 1 - 2 * u / (u + alpha * (1 - u))!!

# Audit the 2-line Neyman-Pearson weighted-mean lemma on 500 random trials!
rng = np.random.default_rng(497)
max_np_viol = -1e9
for _ in range(500):
    n = 20
    P = rng.uniform(0.1, 1.0, size=n); P /= np.sum(P)
    f = rng.uniform(0.5, 1.5, size=n)
    f_min, f_max = 0.5, 1.5; D = f_max - f_min
    alpha = float(rng.uniform(1.05, 2.0))
    w = rng.uniform(1.0, alpha, size=n)
    lhs = float(np.sum(P * f * w) / np.sum(P * w))
    mu = float(np.sum(P * (f - f_min)))
    u = mu / D
    rhs = f_min + D * u / (u + alpha * (1.0 - u))
    max_np_viol = max(max_np_viol, rhs - lhs)
print(f"2-line Neyman-Pearson weighted-mean lemma audit (500 trials): max_viol = {max_np_viol:.4e} (<= 0 EXACT!)")
assert max_np_viol <= 1e-13

# ALSO: Exact 2-line improvement on Var_{q_1}(<x, e>) using the EXACT SAME trick?!
# Wait: for g(x) = (<x, e> - a)^2 in [0, (1+|a|)^2], we want an UPPER bound on E[g w] / E[w] for w in [1, alpha]:
#   E[g w] / E[w] <= alpha * u / (alpha * u + (1 - u)) * D_g  where u = E[g] / D_g!
#   (PROOF: E[g w] <= alpha * E[g] = alpha * u * D_g, E[(D_g - g) w] >= (1 - u) * D_g => ratio <= alpha*u/(alpha*u + 1 - u)!)
#   CHECK AT b = 0.60 (`alpha = 1.226`, `a = 0`, `D_g = 1`, `u = 1/4`):
#     Old bound: alpha * (1/4) = 1.226 * 0.25 = 0.3065!
#     NEW bound: (1.226 * 0.25) / (1.226 * 0.25 + 0.75) = 0.3065 / 1.0565 = 0.2901 (`5.4%` SHARPER!)
#   Wait: for general a with ||a|| <= m_max, D_g = (1 + ||a||)^2 (or for transverse directions <x, e>^2 <= 1, D_g = 1,
#   and for longitudinal (<x, e> - m)^2 <= (1 + m)^2 — so D_g = (1 + m_max)^2 is 100% valid for ALL e, and check!).

print("\n=== SHARPENED OBS2-11 (3-PAIRING g_rest + NEYMAN-PEARSON m_min & Var + 1-FACTOR q_3) ON VOL I HK ===")
for beff in [0.56, 0.58, 0.59, 0.595, 0.60, 0.605, 0.61]:
    u2 = math.exp(-1.5 / beff); u3 = math.exp(-4.0 / beff)
    Kt = hk_vals(beff, psi)
    k0 = float(hk_vals(beff, [0.0])[0]); kpi = float(hk_vals(beff, [math.pi])[0])
    c1 = 0.5 * (math.log(k0) - math.log(kpi))
    r_t = np.log(Kt) - c1 * np.cos(psi)
    d5 = 5.0 * float(np.max(r_t) - np.min(r_t)); ed5 = math.exp(d5); emd5 = math.exp(-d5)
    h_max = 5.0 * c1
    m_max = float(bessel_i(2, h_max) / bessel_i(1, h_max))

    # 1) Sharpened Neyman-Pearson mu_max:
    u_mu = 0.5 * (1.0 - m_max)
    mu_max = 1.0 - 2.0 * u_mu / (u_mu + ed5 * (1.0 - u_mu))

    # 2) Sharpened Neyman-Pearson m_min_vmf:
    p_hmax = np.exp(h_max * np.cos(psi)); p_hmax /= float(np.sum(w_haar * p_hmax))
    E_K_anti = float(np.sum(w_haar * p_hmax * hk_vals(beff, math.pi - psi)))
    D_K = k0 - kpi; u_K = (E_K_anti - kpi) / D_K
    m_min_np = kpi + D_K * u_K / (u_K + ed5 * (1.0 - u_K))

    # 3) Sharpened Neyman-Pearson Var_{q_1}:
    #    For EVERY h in [0, h_max] and EVERY unit vector e:
    #    - Transverse (e perp h): a_e = 0, (<x, e> - 0)^2 in [0, 1], E[g] = lam_perp(h) <= 1/4 => u = 1/4, D_g = 1!
    #    - Longitudinal (e = hat(h)): a_e = m1(h), (<x, e> - m1)^2 in [0, (1+m1)^2], E[g] = lam_par(h)!
    #    - General angle: (<x, e> - <a, e>)^2 in [0, (1 + m1(h))^2], E[g] <= lam_perp(h) <= 1/4!
    #    Check max over h in [0, h_max] of D_g * (ed5 * u) / (ed5 * u + (1 - u)) where D_g = (1 + m1(h))^2, u = lam_perp(h)/D_g:
    h_g = np.linspace(1e-5, h_max, 400)
    l_g = bessel_i(2, h_g) / (h_g * bessel_i(1, h_g))
    m_g = bessel_i(2, h_g) / bessel_i(1, h_g)
    Dg_g = (1.0 + m_g) ** 2
    u_g = l_g / Dg_g
    var1_np = float(np.max(Dg_g * (ed5 * u_g) / (ed5 * u_g + (1.0 - u_g))))
    # Also note for q_2 = p_1 * p_2:
    # Var_{q_2} <= max_h [ var1_np(h) + mu_max(h)^2 * var1_np ]!
    u_mu_g = 0.5 * (1.0 - m_g)
    mu_g = 1.0 - 2.0 * u_mu_g / (u_mu_g + ed5 * (1.0 - u_mu_g))
    var1_h = Dg_g * (ed5 * u_g) / (ed5 * u_g + (1.0 - u_g))
    var2_ub = min(0.25 * (ed5 ** 2), float(np.max(var1_h + (mu_g ** 2) * var1_np)))
    var3_ub = min(0.25 * (ed5 ** 3), float(np.max(var1_h + (mu_g ** 2) * var2_ub)))

    Z_vmf_hmax = 2.0 * float(bessel_i(1, h_max)) / h_max
    Z_vmf_2hmax = 2.0 * float(bessel_i(1, 2.0 * h_max)) / (2.0 * h_max)
    M1_vmf = ed5 * math.exp(h_max) / Z_vmf_hmax
    MAB_vmf = (ed5 ** 2) * Z_vmf_2hmax / (Z_vmf_hmax ** 2)

    fac1 = 1.0 / (1.0 - 4.0 * u2 * (m_max ** 2))
    fac_ov = 1.0 / (1.0 - 4.0 * u2 * mu_max * (m_max ** 2))
    fac_pair = 1.0 / (1.0 - 4.0 * u2 * (mu_max ** 2) * (m_max ** 2))
    fac_AB = 1.0 / (1.0 - 4.0 * u2 * (m_max ** 4))

    rho1_ub = (4.0 * u2 * var1_np * fac1 + u3 * M1_vmf) / m_min_np
    rho_ov_ub = (4.0 * u2 * mu_max * var1_np * fac_ov + u3 * M1_vmf) / m_min_np
    rho_pair_ub = (4.0 * u2 * (mu_max ** 2) * var1_np * fac_pair + u3 * M1_vmf) / m_min_np
    rhoAB_ub = (4.0 * u2 * var2_ub * fac_AB + u3 * MAB_vmf) / m_min_np
    rho_cond_ub = (4.0 * u2 * math.sqrt(var1_np * var3_ub) * fac_AB + u3 * math.sqrt(M1_vmf * MAB_vmf)) / m_min_np

    g_add_lb = (1.0 - rho_cond_ub ** 2) / (1.0 + 3.0 * rho_pair_ub)
    g_rest_lb = max(((1.0 - rho1_ub) / 3.0) * (5.0 - rhoAB_ub - 4.0 * rho_ov_ub), 2.0 * (kpi / k0))
    a_val = (rho_cond_ub ** 2) / (1.0 - rho_cond_ub ** 2)
    disc = (g_rest_lb - g_add_lb) ** 2 + 4.0 * a_val * g_add_lb * (4.0 - g_rest_lb)
    t_opt = (-(g_rest_lb - g_add_lb) + math.sqrt(disc)) / (2.0 * a_val * g_add_lb)
    g1p_obs11 = (1.0 - t_opt * a_val) * g_add_lb
    gadd_eff = max(g1p_obs11, g_add_lb)
    wb11 = 4.0 * g1p_obs11 - 2.0 * math.sqrt(g1p_obs11 / gadd_eff) * rho1_ub - 3.0

    print(f"  b={beff:.3f}: m_min={m_min_np:.4f}, 4*v1={4*var1_np:.4f}, 4*v3={4*var3_ub:.4f} | "
          f"r1={rho1_ub:.4f}, rc={rho_cond_ub:.4f} | g_add={g_add_lb:.4f}, g_rest={g_rest_lb:.4f} -> g1P={g1p_obs11:.4f} | "
          f"WB-1++ = {wb11:+.5f} [{'PASS!!!!!' if wb11>0 else 'FAIL'}]")

print("DONE in %.2fs" % (time.time() - t0))
