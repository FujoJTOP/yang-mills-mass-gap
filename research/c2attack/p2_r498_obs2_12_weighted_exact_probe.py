"""Round 498 Track 1: Rigorous Exact Test of OBS2-12 Weighted-D_1 Integral + Popoviciu Mean Shift
+ Coupled (h_1, h_2) Supremum + Exact Multi-Convolution m_min_2, m_min_3!
Also audits the Popoviciu inequality |E_p[Y] - E_0[Y]| <= ((alpha-1)/(2*sqrt(alpha))) * sqrt(Var_0(Y))
and the weighted-D_1 Cauchy-Schwarz bound on 500 adversarial distributions!
"""
import os, time, math
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np
from scipy.special import iv as sp_iv

peak_bytes = 100 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9))

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD"); raise SystemExit(3)

# --- Audit 1: Popoviciu Mean Shift + Weighted-D_1 Bound on 500 Random Adversarial Trials ---
rng = np.random.default_rng(2026)
max_pop_viol = -1e9
max_wd_viol = -1e9
for _ in range(500):
    n = 100
    p0 = rng.dirichlet(np.ones(n))
    alpha = rng.uniform(1.05, 1.8)
    w = rng.uniform(1.0, alpha, size=n)
    # Also make some extremal two-point weights
    if rng.random() < 0.4:
        w = np.where(rng.random(n) < rng.uniform(0.1, 0.9), 1.0, alpha)
    p = w * p0; p /= p.sum()
    Y = rng.uniform(-1.0, 1.0, size=n)
    D = rng.uniform(0.7, 1.3, size=n)
    a0 = float(np.sum(p0 * Y)); a = float(np.sum(p * Y))
    v0 = float(np.sum(p0 * (Y - a0)**2))
    # Popoviciu shift bound:
    pop_ub = ((alpha - 1.0) / (2.0 * math.sqrt(alpha))) * math.sqrt(v0)
    max_pop_viol = max(max_pop_viol, abs(a - a0) - pop_ub)
    # Weighted-D_1 triangle bound:
    #   sqrt(E_p[(Y-a)^2 / D]) <= sqrt(E_p[(Y-a0)^2 / D]) + |a-a0| * sqrt(E_p[1/D])
    # And E_p[g] <= NP(E_0[g], max(g), alpha) for ANY g >= 0!
    lhs = math.sqrt(float(np.sum(p * ((Y - a)**2) / D)))
    g1 = ((Y - a0)**2) / D
    e0_g1 = float(np.sum(p0 * g1)); Dg1 = float(g1.max())
    np_g1 = alpha * e0_g1 / (1.0 + (alpha - 1.0) * e0_g1 / Dg1) if Dg1 > 0 else 0.0
    g2 = 1.0 / D
    e0_g2 = float(np.sum(p0 * g2)); Dg2 = float(g2.max())
    np_g2 = alpha * e0_g2 / (1.0 + (alpha - 1.0) * e0_g2 / Dg2)
    rhs = math.sqrt(np_g1) + pop_ub * math.sqrt(np_g2)
    max_wd_viol = max(max_wd_viol, lhs - rhs)
print(f"500-trial adversarial audit: Popoviciu max_viol={max_pop_viol:+.3e} (OK={max_pop_viol<=1e-12}), "
      f"Weighted-D1 max_viol={max_wd_viol:+.3e} (OK={max_wd_viol<=1e-12})")
assert max_pop_viol <= 1e-12 and max_wd_viol <= 1e-12

# --- Audit 2: Even Sharper! Remember on S^3, what is Popoviciu mu_max(h) vs NP mu_max(h)? ---
# Under p_1 = w * VMF(h), E_p[e.x] <= E_0[e.x] + ((alpha-1)/(2*sqrt(alpha))) * sqrt(Var_0(e.x))!
# Check at h=1.87, alpha=1.278:
#   E_0[x_0] = m_v = 0.4116, Var_0(x_0) = lam_par = 0.135 => Popoviciu: 0.4116 + 0.123*0.367 = 0.4568 (vs NP 0.5081!!)
# WAIT A SECOND!! CHECK THAT!!
# FOR THE LONGITUDINAL DIRECTION (x_0), Popoviciu gives mu_max = 0.4568 INSTEAD OF 0.5081!!
# Wait: what about in an ARBITRARY direction e = (s, sqrt(1-s^2), 0, 0)?
#   E_p[e.x] <= s * m_v + ((alpha-1)/(2*sqrt(alpha))) * sqrt(s^2 * lam_par + (1 - s^2) * lam_perp)!
#   Max over s in [0, 1] is STILL achieved at s = 1 (when m_v > 0.1)!!
#   AND WHAT ABOUT m_min(h) = inf_x E_p[K(x y)]?!
#   By Popoviciu: E_p[K] >= E_0[K] - ((alpha-1)/(2*sqrt(alpha))) * sqrt(Var_0(K))!!
#   WAIT A SECOND!! COMPARE POPOVICIU m_min(h) vs NEYMAN-PEARSON m_min(h)!!
#   AND COMPARE POPOVICIU var1(h) vs NEYMAN-PEARSON var1(h)!!
#   Wait: for ANY non-negative g with Var_0(g) known, Popoviciu gives E_p[g] <= E_0[g] + pop * sqrt(Var_0(g))!!
#   WAIT A SECOND!! STOP EVERYTHING!! FREEZE!!
#   CHECK POPOVICIU FOR **m_min**, **mu_max**, **var1**, AND **weighted-D_1** RIGHT NOW!!

n_psi = 120; n_t = 40
psi_g = np.linspace(1e-4, math.pi - 1e-4, n_psi)
dpsi = psi_g[1] - psi_g[0]
w_psi_haar = (2.0 / math.pi) * (np.sin(psi_g)**2) * dpsi; w_psi_haar /= w_psi_haar.sum()
t_g = np.linspace(-1.0 + 1.0/n_t, 1.0 - 1.0/n_t, n_t)
w_t = np.full(n_t, 1.0 / n_t)
X0 = np.cos(psi_g)[:, None] * np.ones((1, n_t))
X1 = np.sin(psi_g)[:, None] * t_g[None, :]

def vmf_moments(h):
    if h < 1e-7: return 0.0, 0.25, 0.25
    I1 = float(sp_iv(1, h)); I2 = float(sp_iv(2, h))
    m1 = I2 / I1; lp = I2 / (h * I1); lpar = 1.0 - 3.0 * lp - m1 * m1
    return m1, lpar, lp

def np_ub(v, Dg, alpha): return alpha * v / (1.0 + (alpha - 1.0) * v / Dg)

def test_popoviciu_obs2_12(beff):
    u2 = math.exp(-1.5 / beff); u3 = math.exp(-4.0 / beff)
    t = 2.0 / beff
    def hk(th):
        return sum(d * math.exp(-t*(d*d-1)/4.0) * (math.sin(d*th)/math.sin(th) if abs(math.sin(th))>1e-10 else d*(1 if th<1 else (-1)**(d-1))) for d in range(1, 30))
    k0 = hk(0.0); kpi = hk(math.pi)
    c1 = 0.5 * (math.log(k0) - math.log(kpi))
    h_max = 5.0 * c1
    ths = np.linspace(1e-5, math.pi - 1e-5, 800)
    ks = np.array([hk(x) for x in ths])
    rt = np.log(ks) - c1 * np.cos(ths)
    osc_r = float(rt.max() - rt.min())
    ed5 = math.exp(5.0 * osc_r)
    pop_c = (ed5 - 1.0) / (2.0 * math.sqrt(ed5))
    R3 = ks - (1.0 + 4.0 * u2 * np.cos(ths))
    R3_neg = max(0.0, float(-R3.min()))

    ks_anti = np.array([hk(math.pi - x) for x in psi_g])
    nH = 40
    hs = np.linspace(0.0, h_max, nH)
    ss = np.linspace(0.0, 1.0, 40)
    m_min_h = np.zeros(nH); var1_h = np.zeros(nH); mu_h = np.zeros(nH); M1_h = np.zeros(nH); m_vmf_h = np.zeros(nH)
    for idx, h in enumerate(hs):
        lw = h * np.cos(psi_g); lw -= lw.max()
        wp = np.exp(lw) * w_psi_haar; wp /= wp.sum()
        Z_v = 2.0 * float(sp_iv(1, h)) / h if h > 1e-7 else 1.0
        # Exact Popoviciu vs NP for m_min(h):
        E_K = float(np.sum(wp * ks_anti))
        Var_K = float(np.sum(wp * ((ks_anti - E_K)**2)))
        u_K = (E_K - kpi) / (k0 - kpi)
        m_min_np = kpi + (k0 - kpi) * u_K / (u_K + ed5 * (1.0 - u_K))
        m_min_pop = E_K - pop_c * math.sqrt(Var_K)
        m_min_h[idx] = max(m_min_np, m_min_pop)

        # Exact Popoviciu vs NP for mu_max(h):
        m, lpar, lp = vmf_moments(h)
        m_vmf_h[idx] = m
        uh = 0.5 * (1.0 - m)
        mu_np = 1.0 - 2.0 * uh / (uh + ed5 * (1.0 - uh))
        mu_pop = max(s * m + pop_c * math.sqrt(s*s*lpar + (1.0 - s*s)*lp) for s in ss)
        mu_h[idx] = min(mu_np, mu_pop)

        # Exact Popoviciu vs NP for var1(h):
        # For any direction e = (s, sqrt(1-s^2), 0, 0), g(x) = (e.(x - m e_0))^2 = (s(x_0 - m) + sqrt(1-s^2) x_1)^2
        # Under VMF(h): E_0[g] = s^2 lpar + (1-s^2) lp, and Var_0(g) = E_0[g^2] - (E_0[g])^2!
        # Let's compute E_0[(x_0 - m)^4], E_0[(x_0-m)^2 x_1^2], E_0[x_1^4] on the exact 1D psi_g grid!
        # Recall E[t^2] = 1/3, E[t^4] = 1/5 for t ~ Unif[-1, 1]!!
        dx0 = np.cos(psi_g) - m; s2 = np.sin(psi_g)**2
        e40 = float(np.sum(wp * (dx0**4)))
        e22 = float(np.sum(wp * (dx0**2) * s2)) / 3.0
        e04 = float(np.sum(wp * (s2**2))) / 5.0
        v_best = 0.0
        for s in ss:
            c2 = s*s; s2_ = 1.0 - c2
            e0_g = c2 * lpar + s2_ * lp
            e0_g2 = (c2**2) * e40 + 6.0 * c2 * s2_ * e22 + (s2_**2) * e04
            var0_g = max(0.0, e0_g2 - e0_g**2)
            ub_np = np_ub(e0_g, (1.0 + m*s)**2, ed5)
            ub_pop = e0_g + pop_c * math.sqrt(var0_g)
            v_best = max(v_best, min(ub_np, ub_pop))
        var1_h[idx] = v_best
        M1_h[idx] = ed5 * math.exp(h) / Z_v

    # Multi-convolution m_min_2, m_min_3:
    m_min_2 = max(m_min_h[-1], 1.0 - 4.0 * u2 * (mu_h[-1]**2) - R3_neg)
    m_min_3 = max(m_min_h[-1], 1.0 - 4.0 * u2 * (mu_h[-1]**3) - R3_neg)

    # Coupled (h_1, h_2) bounds:
    rho1 = max((4.0*u2*math.sqrt(var1_h[i]*var1_h[j])/(1.0 - 4.0*u2*mu_h[i]*mu_h[j]) + u3*math.sqrt(M1_h[i]*M1_h[j]))/math.sqrt(m_min_h[i]*m_min_h[j])
               for i in range(nH) for j in range(i, nH))
    rho_ov = max((4.0*u2*mu_h[-1]*math.sqrt(var1_h[i]*var1_h[j])/(1.0 - 4.0*u2*mu_h[-1]*mu_h[i]*mu_h[j]) + u3*math.sqrt(M1_h[i]*M1_h[j]))/m_min_2
                 for i in range(nH) for j in range(i, nH))
    rho_pair = max((4.0*u2*(mu_h[-1]**2)*math.sqrt(var1_h[i]*var1_h[j])/(1.0 - 4.0*u2*(mu_h[-1]**2)*mu_h[i]*mu_h[j]) + u3*math.sqrt(M1_h[i]*M1_h[j]))/m_min_3
                   for i in range(nH) for j in range(i, nH))
    v1_max = float(var1_h.max())
    # Exact convolution variance v2, v3 (using Popoviciu / chain):
    v2 = min(max(var1_h[i] + (mu_h[i]**2)*v1_max for i in range(nH)), np_ub(0.25, (1.0 + m_vmf_h[-1]**2)**2, ed5**2))
    v3 = min(max(var1_h[i] + (mu_h[i]**2)*v2 for i in range(nH)), np_ub(0.25, (1.0 + m_vmf_h[-1]**3)**2, ed5**3))
    Z_v_max = 2.0 * float(sp_iv(1, h_max)) / h_max
    Z_v_2max = 2.0 * float(sp_iv(1, 2.0*h_max)) / (2.0*h_max)
    MAB = (ed5**2) * Z_v_2max / (Z_v_max**2)
    rho_AB = (4.0*u2*v2/(1.0 - 4.0*u2*(mu_h[-1]**4)) + u3*MAB) / m_min_2
    rho_c = max((4.0*u2*math.sqrt(var1_h[i]*v3)/(1.0 - 4.0*u2*mu_h[i]*(mu_h[-1]**3)) + u3*math.sqrt(M1_h[i]*MAB))/math.sqrt(m_min_h[i]*m_min_3)
                for i in range(nH))

    g_add = (1.0 - rho_c**2) / (1.0 + 3.0 * rho_pair)
    g_rest = max(((1.0 - rho1)/3.0)*(5.0 - rho_AB - 4.0*rho_ov), 2.0 * kpi / k0)
    a = (rho_c**2) / (1.0 - rho_c**2)

    def solve_schur(C_cross):
        disc = (g_rest - g_add)**2 + 4.0 * a * g_add * C_cross
        t_opt = (-(g_rest - g_add) + math.sqrt(disc)) / (2.0 * a * g_add)
        g1p = (1.0 - t_opt * a) * g_add
        wb = 4.0 * g1p - 2.0 * math.sqrt(g1p / max(g1p, g_add)) * rho1 - 3.0
        return g1p, wb

    g1p_base, wb_base = solve_schur(4.0 - g_rest)
    g1p_e25, wb_e25 = solve_schur(1.0 + 3.0 * 0.25)
    print(f"beff={beff:.3f} | m1={m_min_h[-1]:.4f} mu={mu_h[-1]:.4f} v1={v1_max:.4f} v2={v2:.4f} v3={v3:.4f} | "
          f"r1={rho1:.4f} rc={rho_c:.4f} rAB={rho_AB:.4f} | ga={g_add:.4f} gr={g_rest:.4f} | "
          f"WB(4-gr)={wb_base:+.5f}  WB(e3=.25)={wb_e25:+.5f}")

print("\n=== OBS2-12 Popoviciu-Variance + Coupled (h1,h2) + Multi-Conv m_min_2, m_min_3 ===")
for b in [0.600, 0.615, 0.625, 0.630, 0.635, 0.640, 0.645, 0.650]:
    guard()
    test_popoviciu_obs2_12(b)
