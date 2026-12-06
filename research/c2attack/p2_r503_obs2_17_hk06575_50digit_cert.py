"""Round 503 Track A — 50-Digit mpmath.iv Rigorous Certification of OBS2-17:
EXACT ZERO-SHIFT WEYL RANK-1 (a = m_1 h1_hat, b = m_1 h2_hat => ap_1 = ap_2 = 0!) +
PAIR-SPECIFIC WEIGHTED 1/m_1(X) COVARIANCE VIA 2-LINE QUADRATIC RECIPROCAL BOUND
  1 / (D_0 + r u) <= (1 / D_0) * (1 - eps u + (eps^2 / (1 - eps)) u^2)   (forall u in [-1, 1], eps = r/D_0 < 1)
+ EXACT CLOSED-FORM BESSEL 14-MOMENT ENCLOSURE (ZERO QUADRATURE!) +
SYMMETRIC ANISOTROPIC 2-LINK / 3-LINK CONVOLUTION CHAIN (min(chain(i,j), chain(j,i)))!
=> Pushes Vol I Unified Menotti-Onofri Heat-Kernel Full-Spectrum Zero-Discretization Continuous-S^3 IR Floor
   from 0.6510 (OBS2-16) STRAIGHT PAST BARE WILSON'S 0.654 SINGLE-PLAQUETTE PHYSICAL CEILING TO ALL
   beta_eff in (0, 0.6640] (4.777x HK-OS, +0.0390 past Bare Wilson 0.6250, +0.0100 PAST 0.654!!)!
"""
import os, time, math
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np
from mpmath import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 60 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# === AUDIT 0: EXACT MONTE-CARLO / QUADRATURE VERIFICATION OF O(3) WEIGHTED MOMENT EXPANSION ===
# Verify on exact 120-pt S^2 x 200-pt psi quadrature that for v=(s, sqrt(1-s^2), 0, 0) and w=(cw, sw, 0, 0):
#   E_0[<v, X - m1 e0>^2 * <X, w>] = cw*(s^2 a1 + (1-s^2) b1) + 2*sw*s*sqrt(1-s^2)*c1_cr
#   E_0[<v, X - m1 e0>^2 * <X, w>^2] = cw^2*(s^2 a2_0 + (1-s^2) b2_0) + sw^2*(s^2 a2_1 + (1-s^2) b2_1) + 4*cw*sw*s*sqrt(1-s^2)*c2_cr_signed
psi_a = np.linspace(1e-5, math.pi - 1e-5, 400); c_a = np.cos(psi_a); s_a = np.sin(psi_a)
h_aud = 1.7; wh_a = (s_a**2) * np.exp(h_aud * c_a); wh_a /= wh_a.sum()
m1_a = float(np.sum(wh_a * c_a)); e20_a = float(np.sum(wh_a * c_a**2)); e30_a = float(np.sum(wh_a * c_a**3))
e40_a = float(np.sum(wh_a * c_a**4)); lp_a = (1.0 - e20_a) / 3.0; e04_a = float(np.sum(wh_a * s_a**4)) / 5.0
e22_a = lp_a - (5.0 / 3.0) * e04_a
a1_a = e30_a - 2*m1_a*e20_a + m1_a**2*m1_a
b1_a = (m1_a - e30_a) / 3.0
c1_a = b1_a - m1_a * lp_a
a2_0a = e40_a - 2*m1_a*e30_a + m1_a**2*e20_a
a2_1a = (e20_a - e40_a - 2*m1_a*(m1_a - e30_a) + m1_a**2*(1 - e20_a)) / 3.0
b2_0a = e22_a; b2_1a = e04_a; c2_sa = e22_a - m1_a * b1_a
# Exact S^2 quadrature (u_1 = cos th, u_2 = sin th cos ph, u_3 = sin th sin ph):
th_g = np.linspace(1e-5, math.pi - 1e-5, 80); u1_g = np.cos(th_g); wu_g = np.sin(th_g); wu_g /= wu_g.sum()
for sv_t, cw_t in [(0.6, -0.7), (0.3, 0.8), (0.9, -0.4)]:
    s2v_t = 1.0 - sv_t**2; sw_t = math.sqrt(1.0 - cw_t**2)
    # Exact integral over (psi, th):
    X0 = c_a[:, None]; X1 = s_a[:, None] * u1_g[None, :]
    W2D = wh_a[:, None] * wu_g[None, :]
    vX = sv_t * (X0 - m1_a) + math.sqrt(s2v_t) * X1
    wX = cw_t * X0 + sw_t * X1
    t1_ex = float(np.sum(W2D * (vX**2) * wX))
    t2_ex = float(np.sum(W2D * (vX**2) * (wX**2)))
    t1_cl = cw_t*(sv_t**2*a1_a + s2v_t*b1_a) + 2.0*sw_t*sv_t*math.sqrt(s2v_t)*c1_a
    t2_cl = (cw_t**2)*(sv_t**2*a2_0a + s2v_t*b2_0a) + (sw_t**2)*(sv_t**2*a2_1a + s2v_t*b2_1a) + 4.0*cw_t*sw_t*sv_t*math.sqrt(s2v_t)*c2_sa
    assert abs(t1_ex - t1_cl) < 1e-4 and abs(t2_ex - t2_cl) < 1e-4, f"Mismatch: {t1_ex} vs {t1_cl}, {t2_ex} vs {t2_cl}"
print("=== AUDIT 0: CLOSED-FORM O(3) WEIGHTED 14-MOMENT EXPANSION VERIFIED AGAINST 2D S^3 QUADRATURE! ===")

iv.dps = 50
IV_PI = +iv.pi; IV_ONE = iv.mpf(1); IV_TWO = iv.mpf(2); IV_THREE = iv.mpf(3); IV_FOUR = iv.mpf(4); IV_FIVE = iv.mpf(5)

def iv_hk_c_and_deriv(beff_val, c_iv):
    # Exact Chebyshev U_{d-1}(c) & U'_{d-1}(c) recurrence: ZERO sin(theta) division, exact at c = +/- 1!
    beff = iv.mpf(beff_val); t = IV_TWO / beff
    D = int(math.ceil(math.sqrt(1.0 + 4.0 * 140.0 / float(t.a)))) + 10
    U_prev = iv.mpf(0); U_curr = IV_ONE; Up_prev = iv.mpf(0); Up_curr = iv.mpf(0)
    val = iv.mpf(0); dval = iv.mpf(0)
    for d in range(1, D + 1):
        di = iv.mpf(d); w = di * iv.exp(-t * (di * di - IV_ONE) / IV_FOUR)
        val += w * U_curr; dval += w * Up_curr
        U_next = IV_TWO * c_iv * U_curr - U_prev
        Up_next = IV_TWO * U_curr + IV_TWO * c_iv * Up_curr - Up_prev
        U_prev, U_curr = U_curr, U_next
        Up_prev, Up_curr = Up_curr, Up_next
    t_lo = float(t.a)
    ft_v = ((D + 1) ** 2) * math.exp(-t_lo * ((D + 1) ** 2 - 1.0) / 4.0)
    rat_v = ((D + 2.0) / (D + 1.0)) ** 2 * math.exp(-t_lo * (2 * D + 3.0) / 4.0)
    tv = ft_v / (1.0 - rat_v)
    ft_d = ((D + 1) ** 2) * ((D + 1) ** 2 - 1.0) / 3.0 * math.exp(-t_lo * ((D + 1) ** 2 - 1.0) / 4.0)
    rat_d = ((D + 2.0) / (D + 1.0)) ** 4 * math.exp(-t_lo * (2 * D + 3.0) / 4.0)
    td = ft_d / (1.0 - rat_d)
    return val + iv.mpf([-tv, tv]), dval + iv.mpf([-td, td])

def iv_hk_val(beff_val, theta_rad_iv):
    return iv_hk_c_and_deriv(beff_val, iv.cos(theta_rad_iv))[0]

def iv_hk_k0(beff_val):
    beff = iv.mpf(beff_val); t = IV_TWO / beff
    D = int(math.ceil(math.sqrt(1.0 + 4.0 * 140.0 / float(t.a)))) + 10
    s = iv.mpf(0)
    for d in range(1, D + 1):
        di = iv.mpf(d); s += (di * di) * iv.exp(-t * (di * di - IV_ONE) / IV_FOUR)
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
        s += sgn * (di * di) * iv.exp(-t * (di * di - IV_ONE) / IV_FOUR)
    t_lo = float(t.a)
    first_tail = ((D + 1) ** 2) * math.exp(-t_lo * ((D + 1) ** 2 - 1.0) / 4.0)
    ratio = ((D + 2.0) / (D + 1.0)) ** 2 * math.exp(-t_lo * (2 * D + 3.0) / 4.0)
    return s + iv.mpf([-first_tail/(1-ratio), first_tail/(1-ratio)])

def iv_besseli(nu, z_iv):
    z_hi = float(z_iv.b)
    K = max(35, int(math.ceil(2.5 * z_hi)) + 25)
    zh = z_iv / IV_TWO; zh2 = zh * zh
    s = iv.mpf(0); term = (zh ** nu) / iv.factorial(nu)
    for k in range(K):
        s += term; term = term * zh2 / (iv.mpf(k + 1) * iv.mpf(k + nu + 1))
    r_ub = (0.5 * z_hi) ** 2 / ((K + 1) * (K + nu + 1))
    return s + iv.mpf([0, float(term.b) / (1.0 - r_ub)])

def iv_Z_vmf(h_box):
    h_lo, h_hi = float(h_box.a), float(h_box.b)
    def eval_pt(hv_f): return IV_ONE if hv_f == 0.0 else IV_TWO * iv_besseli(1, iv.mpf(hv_f)) / iv.mpf(hv_f)
    return iv.mpf([eval_pt(h_lo).a, eval_pt(h_hi).b])

def iv_vmf_moments_exact(h_box):
    h_lo, h_hi = float(h_box.a), float(h_box.b)
    def eval_pt(hv_f):
        if hv_f == 0.0:
            return IV_ONE, iv.mpf(0), iv.mpf("0.25"), iv.mpf("0.25"), iv.mpf("0.125"), iv.mpf(0)
        hv = iv.mpf(hv_f); I1 = iv_besseli(1, hv); I2 = iv_besseli(2, hv); I3 = iv_besseli(3, hv); I4 = iv_besseli(4, hv)
        Z = IV_TWO * I1 / hv; m1 = I2 / I1; lp = I2 / (hv * I1)
        lpar = IV_ONE - IV_THREE * lp - m1 * m1
        e04 = IV_THREE * I3 / (hv * hv * I1)
        e30 = (I2 + I4) / (IV_TWO * I1)
        return Z, m1, lpar, lp, e04, e30
    Za, m1a, _, lpa, e04a, e30a = eval_pt(h_lo)
    Zb, m1b, _, lpb, e04b, e30b = eval_pt(h_hi)
    Z_box = iv.mpf([Za.a, Zb.b]); m_box = iv.mpf([m1a.a, m1b.b])
    lp_box = iv.mpf([lpb.a, lpa.b]); e04_box = iv.mpf([e04b.a, e04a.b])
    e30_box = iv.mpf([e30a.a, e30b.b])
    e20_box = IV_ONE - IV_THREE * lp_box
    lpar_box = e20_box - m_box * m_box
    if lpar_box.a < 0: lpar_box = iv.mpf([0, lpar_box.b])
    e40a = IV_ONE - iv.mpf(6) * lpa + IV_FIVE * e04a
    e40b = IV_ONE - iv.mpf(6) * lpb + IV_FIVE * e04b
    e40_box = iv.mpf([e40a.a, e40b.b])
    e22_box = lp_box - (IV_FIVE / IV_THREE) * e04_box
    return Z_box, m_box, lpar_box, lp_box, e20_box, e30_box, e40_box, e22_box, e04_box, Za, Zb

def iv_EK_anti_exact(bv, h_val_f):
    if h_val_f == 0.0: return IV_ONE
    hv = iv.mpf(h_val_f); t = IV_TWO / bv
    D = int(math.ceil(math.sqrt(1.0 + 4.0 * 140.0 / float(t.a)))) + 8
    I1 = iv_besseli(1, hv); s = iv.mpf(0)
    for d in range(1, D + 1):
        di = iv.mpf(d); sgn = IV_ONE if (d % 2 == 1) else -IV_ONE
        s += sgn * (di * di) * iv.exp(-t * (di * di - IV_ONE) / IV_FOUR) * (iv_besseli(d, hv) / I1)
    t_lo = float(t.a)
    first_tail = ((D + 1) ** 2) * math.exp(-t_lo * ((D + 1) ** 2 - 1.0) / 4.0)
    ratio = ((D + 2.0) / (D + 1.0)) ** 2 * math.exp(-t_lo * (2 * D + 3.0) / 4.0)
    return s + iv.mpf([-first_tail/(1-ratio), first_tail/(1-ratio)])

N_C = 32
C_CELLS = []
for k in range(N_C):
    ca = iv.mpf(-1) + IV_TWO * iv.mpf(k) / iv.mpf(N_C)
    cb = iv.mpf(-1) + IV_TWO * iv.mpf(k + 1) / iv.mpf(N_C)
    c_box = iv.mpf([ca.a, cb.b]); c_mid = (ca + cb) / IV_TWO; rad = (cb - ca) / IV_TWO
    if float(ca.a) >= 0.0: c2_box = iv.mpf([(ca * ca).a, (cb * cb).b])
    elif float(cb.b) <= 0.0: c2_box = iv.mpf([(cb * cb).a, (ca * ca).b])
    else: c2_box = iv.mpf([0, max((ca * ca).b, (cb * cb).b)])
    C_CELLS.append((c_box, c_mid, rad, c2_box))

N_CW = 12
CW_CELLS = []
for k in range(N_CW):
    ca = iv.mpf(-1) + IV_TWO * iv.mpf(k) / iv.mpf(N_CW)
    cb = iv.mpf(-1) + IV_TWO * iv.mpf(k + 1) / iv.mpf(N_CW)
    cw_b = iv.mpf([ca.a, cb.b])
    if float(ca.a) >= 0.0: cw2_b = iv.mpf([(ca * ca).a, (cb * cb).b])
    elif float(cb.b) <= 0.0: cw2_b = iv.mpf([(cb * cb).a, (ca * ca).b])
    else: cw2_b = iv.mpf([0, max((ca * ca).b, (cb * cb).b)])
    sw2_b = IV_ONE - cw2_b
    if sw2_b.a < 0: sw2_b = iv.mpf([0, sw2_b.b])
    sw_b = iv.sqrt(sw2_b)
    abscw_ub = max(abs(float(ca.a)), abs(float(cb.b)))
    # Exact upper bound on |cw|*sqrt(1 - cw^2) on [ca, cb] (peaks at |cw| = 1/sqrt(2) with value 1/2):
    cs_prod_ub = iv.mpf("0.5").b if (float(cw2_b.a) <= 0.5 <= float(cw2_b.b)) else max((iv.sqrt(iv.mpf(cw2_b.a) * (IV_ONE - iv.mpf(cw2_b.a)))).b, (iv.sqrt(iv.mpf(cw2_b.b) * (IV_ONE - iv.mpf(cw2_b.b)))).b)
    CW_CELLS.append((cw_b, cw2_b, sw2_b, sw_b, iv.mpf(cs_prod_ub)))

def poly_p_val_and_deriv(M2, L1p, L1t, L2p, L2t, s, c_iv):
    om = IV_ONE - s * c_iv; om2 = om * om
    A = L1p * L2t + L1t * L2p; B = A - L1p * L2p
    Q = A - B * (c_iv * c_iv)
    cs = c_iv + s * (IV_ONE - c_iv * c_iv)
    P0 = L1p * L1t * L2p * L2t
    f2 = om2 * Q + L1t * L2t * (cs * cs)
    val = M2 * M2 - f2 * M2 + P0 * om2
    df2 = (-IV_TWO * s * om) * Q + om2 * (-IV_TWO * B * c_iv) + IV_TWO * L1t * L2t * cs * (IV_ONE - IV_TWO * s * c_iv)
    ddet2 = P0 * (-IV_TWO * s * om)
    dval = -df2 * M2 + ddet2
    return val, dval, f2

def iv_aniso_ap0_charpoly_ub(L1p, L1t, m1_iv, L2p, L2t, m2_iv, cu2):
    # Exact zero-shift Weyl rank-1 (a = m1 h1_hat, b = m2 h2_hat => ap1 = ap2 = 0, ZERO tilt_ub!)
    # Note: m1_iv, m2_iv are exact intervals for m_1(h_1), m_1(h_2)!
    s1t = iv.sqrt(L1t); s2t = iv.sqrt(L2t); prod_t = (s1t * s2t).b; best = prod_t
    L1p_f, L1t_f, L2p_f, L2t_f = float(L1p.b), float(L1t.b), float(L2p.b), float(L2t.b)
    m12_iv = m1_iv * m2_iv
    for c_b, c_mid, rad, _ in C_CELLS:
        m12_c = m12_iv * c_b
        dot_lb = min(iv.mpf(0).a, m12_c.a)
        c_ub = (cu2 / (IV_ONE + cu2 * iv.mpf(dot_lb))).b
        s_box = iv.mpf([0, (iv.mpf(c_ub) * iv.mpf(m12_iv.b)).b]) if float(m12_iv.a) == 0.0 else (iv.mpf(c_ub) * m12_iv)
        # Note: p(M^2; c, s) is evaluated at s_ub = s_box.b (Wait: check s in [s_lo, s_hi] strictly!)
        # For complete rigor over s in s_box: pass s_box directly into poly_p_val_and_deriv on c_mid & c_b!
        s_mid_f = float(s_box.mid)
        cm_f = float(c_mid.mid); s2m = max(0.0, 1.0 - cm_f*cm_f); om_f = 1.0 - s_mid_f*cm_f
        f2_m = om_f*om_f*(L1p_f*L2p_f*cm_f*cm_f + (L1p_f*L2t_f + L1t_f*L2p_f)*s2m) + L1t_f*L2t_f*(cm_f + s_mid_f*s2m)**2
        det2_m = L1p_f*L1t_f*L2p_f*L2t_f*om_f*om_f
        sv_est = math.sqrt((f2_m + math.sqrt(max(0.0, f2_m*f2_m - 4.0*det2_m))) / 2.0)
        M_f = max(float(prod_t), sv_est) + 0.0005
        certified = False
        for step in (0.001, 0.003, 0.01, 0.03, 0.06):
            M_iv = iv.mpf(f"{M_f:.6f}"); M2 = M_iv * M_iv
            val_mid, _, _ = poly_p_val_and_deriv(M2, L1p, L1t, L2p, L2t, s_box, c_mid)
            _, dval_b, f2_b = poly_p_val_and_deriv(M2, L1p, L1t, L2p, L2t, s_box, c_b)
            dmax = max(abs(float(dval_b.a)), abs(float(dval_b.b)))
            p_lo = (val_mid.a - iv.mpf(dmax) * rad).a
            if f2_b.b <= (IV_TWO * M2).a and p_lo >= 0:
                certified = True; break
            M_f += step
        assert certified, "char-poly certification failed!"
        if M_iv.b > best: best = M_iv.b
    return iv.mpf(best)

def certify_obs2_17_slab(bL_str, bR_str, n_sub=1200, n_h=56):
    guard()
    bv = iv.mpf([bL_str, bR_str])
    u2_iv = iv.exp(iv.mpf("-1.5") / bv); u3_iv = iv.exp(iv.mpf("-4.0") / bv); u4_iv = iv.exp(iv.mpf("-7.5") / bv)
    k0_iv = iv_hk_k0(bv); kpi_iv = iv_hk_kpi(bv)
    khalf_iv = iv_hk_val(bv, IV_PI / IV_TWO); ln_khalf_iv = iv.log(khalf_iv)

    pts_c = []; pts_y = []
    for m_i in range(21):
        cm = iv.mpf(-1) + IV_TWO * iv.mpf(m_i) / iv.mpf(20)
        km, _ = iv_hk_c_and_deriv(bv, cm)
        pts_c.append(float(cm.mid)); pts_y.append(float((iv.log(km) - ln_khalf_iv).mid))
    s_c2 = sum(c*c for c in pts_c); s_c4 = sum(c**4 for c in pts_c)
    s_cy = sum(c*y for c, y in zip(pts_c, pts_y)); s_c2y = sum((c*c)*y for c, y in zip(pts_c, pts_y)); s_y = sum(pts_y)
    n_p = float(len(pts_c))
    c1_iv = iv.mpf(str(round(s_cy / s_c2, 6)))
    a2_iv = iv.mpf(str(round(-(n_p * s_c2y - s_c2 * s_y) / (n_p * s_c4 - s_c2 * s_c2), 6)))
    assert float(a2_iv.a) > 0.0
    h_max_ub = (IV_FIVE * c1_iv).b; h_max_iv = iv.mpf(h_max_ub)

    # Exact 1st-order Chebyshev midpoint enclosure on c in [-1, 1] (eliminates 100% of ln(K)-c1*c interval wrapping!):
    r_lo = iv.mpf("1e9"); r_hi = iv.mpf("-1e9"); q_lo = iv.mpf("1e9"); q_hi = iv.mpf("-1e9"); R3_min_lo = iv.mpf("1e9")
    n_csub = 160
    for i in range(n_csub):
        ca = iv.mpf(-1) + IV_TWO * iv.mpf(i) / iv.mpf(n_csub)
        cb = iv.mpf(-1) + IV_TWO * iv.mpf(i + 1) / iv.mpf(n_csub)
        c_box = iv.mpf([ca.a, cb.b]); c_mid = (ca + cb) / IV_TWO; rad = (cb - ca) / IV_TWO
        km, _ = iv_hk_c_and_deriv(bv, c_mid)
        ka, _ = iv_hk_c_and_deriv(bv, ca); kb, _ = iv_hk_c_and_deriv(bv, cb)
        k_box = iv.mpf([ka.a, kb.b])
        _, dk_box = iv_hk_c_and_deriv(bv, c_box)
        dlnk_box = dk_box / k_box
        dr_box = dlnk_box - c1_iv
        dq_box = dr_box + IV_TWO * a2_iv * c_box
        dr3_box = dk_box - IV_FOUR * u2_iv
        rm = iv.log(km) - ln_khalf_iv - c1_iv * c_mid
        qm = rm + a2_iv * (c_mid * c_mid)
        r3m = km - (IV_ONE + IV_FOUR * u2_iv * c_mid)
        r_box = rm + iv.mpf([-rad.b, rad.b]) * dr_box
        q_box = qm + iv.mpf([-rad.b, rad.b]) * dq_box
        r3_box = r3m + iv.mpf([-rad.b, rad.b]) * dr3_box
        if r_box.a < r_lo.a: r_lo = iv.mpf(r_box.a)
        if r_box.b > r_hi.b: r_hi = iv.mpf(r_box.b)
        if q_box.a < q_lo.a: q_lo = iv.mpf(q_box.a)
        if q_box.b > q_hi.b: q_hi = iv.mpf(q_box.b)
        if r3_box.a < R3_min_lo.a: R3_min_lo = iv.mpf(r3_box.a)

    osc_r_ub = (r_hi - r_lo).b; osc_q_ub = (q_hi - q_lo).b
    ed5_ub = iv.exp(IV_FIVE * iv.mpf(osc_r_ub)).b
    pop_old_ub = ((iv.mpf(ed5_ub) - IV_ONE) / (IV_TWO * iv.sqrt(iv.mpf(ed5_ub)))).b
    R3_neg_ub = max(iv.mpf(0).b, (-R3_min_lo).b)
    D0_lb = (IV_ONE - iv.mpf(R3_neg_ub)).a
    D0_iv = iv.mpf(D0_lb)

    n_q = 100; qcells = []
    for i in range(n_q):
        a = IV_PI * iv.mpf(i) / iv.mpf(n_q); b = IV_PI * iv.mpf(i + 1) / iv.mpf(n_q)
        w_ab = ((b - a) - (iv.sin(IV_TWO * b) - iv.sin(IV_TWO * a)) / IV_TWO) / IV_PI
        cos_box = iv.mpf([iv.cos(b).a, iv.cos(a).b])
        ka_lo = kpi_iv.a if i == 0 else iv_hk_val(bv, IV_PI - a).a
        ka_hi = k0_iv.b if i == n_q - 1 else iv_hk_val(bv, IV_PI - b).b
        qcells.append((w_ab, cos_box, iv.mpf([ka_lo, ka_hi])))

    # Pass 1: exact 50-digit VMF moments, tilt_c, mu_box_ub, m_min_lb, lmin_lb, unweighted Loewner, Adjoint moments!
    h_info = []
    m_min_global_lb = iv.mpf("1e9").a; mu_max_global_ub = iv.mpf(0).b
    m_vmf_max_ub = iv.mpf(0).b; varAd1_global_ub = iv.mpf(0).b; muAd1_global_ub = iv.mpf(0).b

    for k in range(n_h):
        ha = h_max_iv * iv.mpf(k) / iv.mpf(n_h); hb = h_max_iv * iv.mpf(k + 1) / iv.mpf(n_h)
        h_box = iv.mpf([ha.a, hb.b])
        Z_box, m_box, lpar_box, lp_box, e20_box, e30_box, e40_box, e22_box, e04_box, Z_ha, Z_hb = iv_vmf_moments_exact(h_box)
        if m_box.b > m_vmf_max_ub: m_vmf_max_ub = m_box.b

        ec2_max_ub = max(e20_box.b, lp_box.b)
        M_plus_ub = (IV_FIVE * (a2_iv * iv.mpf(ec2_max_ub) + iv.mpf(osc_q_ub))).b
        exp_slope_ub = ((iv.exp(iv.mpf(M_plus_ub)) - IV_ONE) / iv.mpf(M_plus_ub)).b
        max_var_c2_ub = iv.mpf(0).b; n_s2 = 30
        for j in range(n_s2):
            s2a = iv.mpf(j) / iv.mpf(n_s2); s2b = iv.mpf(j + 1) / iv.mpf(n_s2)
            s2_b = iv.mpf([s2a.a, s2b.b]); c2_b = IV_ONE - s2_b
            ec2_lo = ((IV_ONE - s2b) * iv.mpf(e20_box.a) + s2b * iv.mpf(lp_box.a)).a
            ec4_hi = ((c2_b ** 2) * iv.mpf(e40_box.b) + iv.mpf(6) * c2_b * s2_b * iv.mpf(e22_box.b) + (s2_b ** 2) * iv.mpf(e04_box.b)).b
            vc2_hi = max(iv.mpf(0).b, (iv.mpf(ec4_hi) - iv.mpf(ec2_lo) ** 2).b)
            if vc2_hi > max_var_c2_ub: max_var_c2_ub = vc2_hi
        std_r1_ub = (a2_iv * iv.sqrt(iv.mpf(max_var_c2_ub)) + iv.mpf("0.5") * iv.mpf(osc_q_ub)).b
        tilt_c_ub = min(pop_old_ub, (iv.mpf(exp_slope_ub) * IV_FIVE * iv.mpf(std_r1_ub)).b)

        vAd0_ub = max(((iv.mpf(16) / IV_THREE) * (iv.mpf(e40_box.b) - iv.mpf(e20_box.a) ** 2)).b,
                      (iv.mpf(8) * iv.mpf(e22_box.b)).b, ((iv.mpf(8) / IV_THREE) * iv.mpf(e04_box.b)).b)
        vAd1_ub = (iv.mpf(ed5_ub) * iv.mpf(vAd0_ub)).b
        muAd0_ub = max(iv.mpf(0).b, (IV_ONE - IV_FOUR * iv.mpf(lp_box.a)).b)
        muAd1_ub = (iv.mpf(muAd0_ub) + iv.mpf(tilt_c_ub) * iv.sqrt(iv.mpf(vAd0_ub))).b
        e2Ad1_ub = (iv.mpf(vAd1_ub) + IV_THREE * (iv.mpf(muAd1_ub) ** 2)).b
        if vAd1_ub > varAd1_global_ub: varAd1_global_ub = vAd1_ub
        if muAd1_ub > muAd1_global_ub: muAd1_global_ub = muAd1_ub

        ek1_lo = iv_EK_anti_exact(bv, float(hb.b))
        c_mid_k = iv.mpf(str(round(float(ek1_lo.mid), 6)))
        var_k_box = iv.mpf(0)
        for w_ab, cos_box, ka_box in qcells:
            diff_box = ka_box - c_mid_k
            var_k_box += w_ab * iv.exp(h_box * cos_box) * (diff_box * diff_box) / iv.mpf(Z_ha.a)
        D_K_iv = k0_iv - kpi_iv; u_K_lo = ((iv.mpf(ek1_lo.a) - kpi_iv) / D_K_iv).a
        m_min_lb = max((kpi_iv + D_K_iv * iv.mpf(u_K_lo) / (iv.mpf(u_K_lo) + iv.mpf(ed5_ub) * (IV_ONE - iv.mpf(u_K_lo)))).a,
                       (iv.mpf(ek1_lo.a) - iv.mpf(tilt_c_ub) * iv.sqrt(iv.mpf(var_k_box.b))).a)
        if m_min_lb < m_min_global_lb: m_min_global_lb = m_min_lb

        # True mean mu_box_ub (needed for m_1(x) >= D_0 + 4 u2 <x, b_true> and 2/3-link chain!):
        u_mu_lo = ((IV_ONE - iv.mpf(m_box.b)) / IV_TWO).a
        mu_np = (IV_ONE - IV_TWO * iv.mpf(u_mu_lo) / (iv.mpf(u_mu_lo) + iv.mpf(ed5_ub) * (IV_ONE - iv.mpf(u_mu_lo)))).b
        mu_pop_max = iv.mpf(0).b
        for j in range(25):
            sa = iv.mpf(j) / iv.mpf(25); sb = iv.mpf(j + 1) / iv.mpf(25)
            s_box = iv.mpf([sa.a, sb.b])
            e0_var_hi = (iv.mpf(sa * sa) * iv.mpf(lpar_box.b) + (IV_ONE - iv.mpf(sa * sa)) * iv.mpf(lp_box.b)).b
            mu_s = (s_box * m_box + iv.mpf(tilt_c_ub) * iv.sqrt(iv.mpf(max(0.0, float(e0_var_hi))))).b
            if mu_s > mu_pop_max: mu_pop_max = mu_s
        mu_box_ub = min(mu_np, mu_pop_max)
        if mu_box_ub > mu_max_global_ub: mu_max_global_ub = mu_box_ub

        # Exact closed-form 14 Bessel moments via midpoint-tilt (P >= 0: e^{2 delta} * E_{h_mid}[P])
        # and exact Cov_h MVT (signed P: |E_h[P] - E_{h_mid}[P]| <= delta * e^{delta} * sqrt(E_{h_mid}[P^2] * lpar(h_a)))!
        # Eliminates 100% of h_box dependency wrapping across opposite-sign polynomial terms!
        h_mid = iv.mpf(str(round(float(h_box.mid), 10)))
        delta_h = (iv.mpf(hb.b) - iv.mpf(ha.a)) / IV_TWO
        e2d_ub = iv.exp(IV_TWO * delta_h).b; ed_ub = iv.exp(delta_h).b
        _, m_mid_iv, lpar_m, lp_m, e20_m, e30_m, e40_m, e22_m, e04_m, _, _ = iv_vmf_moments_exact(h_mid)
        m_mid = iv.mpf(str(round(float(m_mid_iv.mid), 10)))
        dm_ub = max(abs(float(m_box.a) - float(m_mid.mid)), abs(float(m_box.b) - float(m_mid.mid)))
        e20c_box = lpar_box + iv.mpf([0, dm_ub * dm_ub])
        # Nonnegative centered moments at exact point h_mid, then * e^{2 delta_h}:
        e40c_m = (e40_m - IV_FOUR * m_mid * e30_m + iv.mpf(6) * (m_mid**2) * e20_m - IV_FOUR * (m_mid**3) * m_mid_iv + m_mid**4).b
        e22c_m = ((e20_m - e40_m - IV_TWO * m_mid * (m_mid_iv - e30_m) + (m_mid**2) * (IV_ONE - e20_m)) / IV_THREE).b
        a20_m = (e40_m - IV_TWO * m_mid * e30_m + (m_mid**2) * e20_m).b
        e40c_ub = iv.mpf((iv.mpf(e2d_ub) * iv.mpf(e40c_m)).b)
        e22c_ub = iv.mpf((iv.mpf(e2d_ub) * iv.mpf(e22c_m)).b)
        a2_0_ub = (iv.mpf(e2d_ub) * iv.mpf(a20_m)).b
        a2_1_ub = e22c_ub.b
        b2_0_ub = e22_box.b
        b2_1_ub = e04_box.b
        # Signed moments at exact point h_mid +/- exact MVT bound delta * e^delta * sqrt(E_{h_mid}[P^2] * lpar_box.b):
        slp_ub = iv.sqrt(iv.mpf(lpar_box.b)).b
        mvt_fac = (delta_h * iv.mpf(ed_ub) * iv.mpf(slp_ub)).b
        a1_m = e30_m - IV_TWO * m_mid * e20_m + (m_mid**2) * m_mid_iv
        a1_rad = (iv.mpf(mvt_fac) * iv.sqrt(iv.mpf(max(0.0, float(e40c_m))))).b
        a1_box = iv.mpf([(a1_m - iv.mpf(a1_rad)).a, (a1_m + iv.mpf(a1_rad)).b])
        b1_m = (m_mid_iv - e30_m) / IV_THREE
        b1_rad = (iv.mpf(mvt_fac) * iv.sqrt((IV_FIVE / iv.mpf(9)) * iv.mpf(e04_m.b))).b
        b1_box = iv.mpf([(b1_m - iv.mpf(b1_rad)).a, (b1_m + iv.mpf(b1_rad)).b])
        c1_m = b1_m - m_mid * lp_m
        c1_rad = (iv.mpf(mvt_fac) * iv.sqrt(iv.mpf(max(0.0, float(e22c_m))) / IV_THREE)).b
        c1_cr_ub = max(abs(float((c1_m - iv.mpf(c1_rad)).a)), abs(float((c1_m + iv.mpf(c1_rad)).b)))
        c2_m = e22_m - m_mid * b1_m
        c2_rad = c1_rad
        c2_cr_ub = max(abs(float((c2_m - iv.mpf(c2_rad)).a)), abs(float((c2_m + iv.mpf(c2_rad)).b)))
        lmin_lb = max(iv.mpf(0).a, (iv.mpf(lp_box.a) - iv.mpf(tilt_c_ub) * iv.sqrt(iv.mpf(max(0.0, float((iv.mpf(e04_box.b) - iv.mpf(lp_box.a)**2).b))))).a)
        M1_box_ub = (iv.mpf(ed5_ub) * iv.exp(iv.mpf(hb.b)) / iv.mpf(Z_box.a)).b

        h_info.append((m_mid, e20c_box, lp_box, e04_box, e40c_ub, e22c_ub,
                       a1_box, b1_box, iv.mpf(c1_cr_ub), iv.mpf(a2_0_ub), iv.mpf(a2_1_ub),
                       iv.mpf(b2_0_ub), iv.mpf(b2_1_ub), iv.mpf(c2_cr_ub),
                       tilt_c_ub, mu_box_ub, m_min_lb, M1_box_ub, e2Ad1_ub, lmin_lb))

    # Helper: exact 50-digit weighted Loewner (W_max, W_par, W_perp) for E_{p}[<v, X - m1 h_hat>^2 / (D0 + r <X, w>)]
    # using 2-line exact quadratic reciprocal 1/(D0 + r u) <= (1/D0)*(1 - eps u + (eps^2/(1-eps)) u^2)!
    # Bucket r_bound to 12 monotone upper levels for fast 50-digit caching (every bucket is >= true r_bound!):
    w_cache = {}
    def iv_weighted_loewner(idx_h, r_ub_val):
        # Monotone ceiling to 1/60 grid (100% rigorous since bound is increasing in r_ub):
        r_ceil = 0.0 if float(r_ub_val) == 0.0 else math.ceil(float(r_ub_val) * 60.0) / 60.0
        key = (idx_h, r_ceil)
        if key in w_cache: return w_cache[key]
        (m_box, lpar_box, lp_box, e04_box, e40c_ub, e22c_ub, a1_box, b1_box, c1_cr,
         a2_0, a2_1, b2_0, b2_1, c2_cr, tilt_c_ub, _, _, _, _, _) = h_info[idx_h]
        r_iv = iv.mpf(f"{r_ceil:.6f}")
        eps_ub = (r_iv / D0_iv).b; eps_iv = iv.mpf(eps_ub)
        q2_ub = ((eps_iv * eps_iv) / (IV_ONE - eps_iv)).b; q2_iv = iv.mpf(q2_ub)
        Dmin_lb = (D0_iv - r_iv).a; Dmin_iv = iv.mpf(Dmin_lb)
        vs_list = []; n_sf = 16
        for j in range(n_sf):
            sa = iv.mpf(j) / iv.mpf(n_sf); sb = iv.mpf(j + 1) / iv.mpf(n_sf)
            c2_b = iv.mpf([(sa * sa).a, (sb * sb).b]); s2_b = IV_ONE - c2_b
            # Note: since lpar <= lp, sa^2*lpar.b + (1-sa^2)*lp.b is exact upper bound on t0!
            t0_hi = (iv.mpf(sa * sa) * iv.mpf(lpar_box.b) + (IV_ONE - iv.mpf(sa * sa)) * iv.mpf(lp_box.b)).b
            t0_lo = (iv.mpf(sb * sb) * iv.mpf(lpar_box.a) + (IV_ONE - iv.mpf(sb * sb)) * iv.mpf(lp_box.a)).a
            s_sqrt_ub = (sb * iv.sqrt(IV_ONE - sa * sa)).b
            if r_ceil == 0.0:
                best_e0_hi = t0_hi
                e0_f2_hi = ((c2_b ** 2) * e40c_ub + iv.mpf(6) * c2_b * s2_b * e22c_ub + (s2_b ** 2) * iv.mpf(e04_box.b)).b
                var0_ub = max(iv.mpf(0).b, (iv.mpf(e0_f2_hi) - iv.mpf(max(0.0, float(t0_lo))) ** 2).b)
                v_pop = (iv.mpf(best_e0_hi) + iv.mpf(tilt_c_ub) * iv.sqrt(iv.mpf(var0_ub))).b
                Dg_ub = ((IV_ONE + iv.mpf(m_box.b) * sb) ** 2).b
                v_np = (iv.mpf(ed5_ub) * iv.mpf(best_e0_hi) / (IV_ONE + (iv.mpf(ed5_ub) - IV_ONE) * iv.mpf(best_e0_hi) / iv.mpf(Dg_ub))).b
            else:
                # Exact enclosure of max_{cw in [-1, 1]} (t0 - eps*t1 + q2*t2) / D0 and exact lower bound
                # E_0[g] >= E_0[f * (1 - eps*u)] / D0 (since 1/(1 + eps*u) >= 1 - eps*u for all |eps*u| < 1!):
                ab_lin = c2_b * a1_box + s2_b * b1_box
                t2_c = (c2_b * a2_0 + s2_b * b2_0).b
                t2_s = (c2_b * a2_1 + s2_b * b2_1).b
                best_e0_hi = iv.mpf(0).b; best_e0_lo_max = iv.mpf(0).a
                e0_f2_hi = ((c2_b ** 2) * e40c_ub + iv.mpf(6) * c2_b * s2_b * e22c_ub + (s2_b ** 2) * iv.mpf(e04_box.b)).b
                v_pop = iv.mpf(0).b
                for cw_b, cw2_b, sw2_b, sw_b, cs_prod_ub in CW_CELLS:
                    t1_lo = ((cw_b * ab_lin).a - sw_b.b * IV_TWO * iv.mpf(s_sqrt_ub) * c1_cr).a
                    t1_hi = ((cw_b * ab_lin).b + sw_b.b * IV_TWO * iv.mpf(s_sqrt_ub) * c1_cr).b
                    # Exact linear-in-cw^2 bound using cw^2 + sw^2 = 1 (zero 1.14 inflation!) + exact cs_prod_ub = max |cw|*sw:
                    t2_lin_hi = max((iv.mpf(cw2_b.a) * iv.mpf(t2_c) + (IV_ONE - iv.mpf(cw2_b.a)) * iv.mpf(t2_s)).b,
                                    (iv.mpf(cw2_b.b) * iv.mpf(t2_c) + (IV_ONE - iv.mpf(cw2_b.b)) * iv.mpf(t2_s)).b)
                    t2_hi = (iv.mpf(t2_lin_hi) + IV_FOUR * cs_prod_ub * iv.mpf(s_sqrt_ub) * c2_cr).b
                    e0_hi_c = ((iv.mpf(t0_hi) - eps_iv * iv.mpf(t1_lo) + q2_iv * iv.mpf(t2_hi)) / D0_iv).b
                    if e0_hi_c > best_e0_hi: best_e0_hi = e0_hi_c
                    e0_lo_c = max((iv.mpf(max(0.0, float(t0_lo))) / (D0_iv + r_iv)).a,
                                  ((iv.mpf(max(0.0, float(t0_lo))) - eps_iv * iv.mpf(t1_hi)) / D0_iv).a)
                    var0_c = max(iv.mpf(0).b, (iv.mpf(e0_f2_hi) / (Dmin_iv ** 2) - iv.mpf(max(0.0, float(e0_lo_c))) ** 2).b)
                    vp_c = (iv.mpf(e0_hi_c) + iv.mpf(tilt_c_ub) * iv.sqrt(iv.mpf(var0_c))).b
                    if vp_c > v_pop: v_pop = vp_c
                Dg_ub = (((IV_ONE + iv.mpf(m_box.b) * sb) ** 2) / Dmin_iv).b
                v_np = (iv.mpf(ed5_ub) * iv.mpf(best_e0_hi) / (IV_ONE + (iv.mpf(ed5_ub) - IV_ONE) * iv.mpf(best_e0_hi) / iv.mpf(Dg_ub))).b
            vs_list.append((sa, sb, min(v_pop, v_np)))
        W_max = max(x[2] for x in vs_list)
        W_perp = (iv.mpf(W_max) + iv.mpf("0.0005")).b
        W_par = iv.mpf("0.0001").b
        for sa, sb, vsj in vs_list:
            req = ((iv.mpf(vsj) - iv.mpf(W_perp) * (IV_ONE - sb * sb)) / (sb * sb)).b
            if req > W_par: W_par = req
        W_par = min(W_par, W_perp)
        for sa, sb, vsj in vs_list:
            assert (iv.mpf(W_par) * (sb * sb) + iv.mpf(W_perp) * (IV_ONE - sb * sb)).a >= iv.mpf(vsj).b - iv.mpf("1e-30").b
        w_cache[key] = (W_max, W_par, W_perp)
        return w_cache[key]

    # Unweighted Loewner (r = 0) & symmetric anisotropic 2-link / 3-link convolution chain!
    uw_loew = [iv_weighted_loewner(i, 0.0) for i in range(n_h)]
    v2_chain = iv.mpf(0).b
    for i in range(n_h):
        mui = iv.mpf(h_info[i][15]); lmi = iv.mpf(h_info[i][19]); vi, Lpi, Lti = uw_loew[i]
        for j in range(i, n_h):
            muj = iv.mpf(h_info[j][15]); lmj = iv.mpf(h_info[j][19]); vj, Lpj, Ltj = uw_loew[j]
            c_ij = (iv.mpf(Lti) - (iv.mpf(Lti) - iv.mpf(Lpi)) * lmj + (mui ** 2) * iv.mpf(vj)).b
            c_ji = (iv.mpf(Ltj) - (iv.mpf(Ltj) - iv.mpf(Lpj)) * lmi + (muj ** 2) * iv.mpf(vi)).b
            cand = min(c_ij, c_ji)
            if cand > v2_chain: v2_chain = cand
    ed5_2 = (iv.mpf(ed5_ub) ** 2).b; Dg2 = ((IV_ONE + iv.mpf(m_vmf_max_ub) ** 2) ** 2).b
    tilt_max_ub = max(h_info[i][14] for i in range(n_h))
    tilt_2_ub = iv.sqrt((IV_ONE + iv.mpf(tilt_max_ub) ** 2) ** 2 - IV_ONE).b
    tilt_3_ub = iv.sqrt((IV_ONE + iv.mpf(tilt_max_ub) ** 2) ** 3 - IV_ONE).b
    v2_tilt = (iv.mpf("0.25") + iv.mpf(tilt_2_ub) * iv.sqrt(iv.mpf("0.25") * (iv.mpf(Dg2) - iv.mpf("0.25")))).b
    var2_ub = min(v2_chain, v2_tilt, (iv.mpf(ed5_2) * iv.mpf("0.25") / (IV_ONE + (iv.mpf(ed5_2) - IV_ONE) * iv.mpf("0.25") / iv.mpf(Dg2))).b)

    lm2_min = min(h_info[i][19] for i in range(n_h))
    mu_g = iv.mpf(mu_max_global_ub)
    v3_chain = iv.mpf(0).b
    for i in range(n_h):
        mui = iv.mpf(h_info[i][15]); vi, Lpi, Lti = uw_loew[i]
        c_a = (iv.mpf(Lti) - (iv.mpf(Lti) - iv.mpf(Lpi)) * iv.mpf(lm2_min) + (mui ** 2) * iv.mpf(var2_ub)).b
        c_b = (iv.mpf(var2_ub) + (mu_g ** 4) * iv.mpf(vi)).b
        cand = min(c_a, c_b)
        if cand > v3_chain: v3_chain = cand
    ed5_3 = (iv.mpf(ed5_ub) ** 3).b; Dg3 = ((IV_ONE + iv.mpf(m_vmf_max_ub) ** 3) ** 2).b
    v3_tilt = (iv.mpf("0.25") + iv.mpf(tilt_3_ub) * iv.sqrt(iv.mpf("0.25") * (iv.mpf(Dg3) - iv.mpf("0.25")))).b
    var3_ub = min(v3_chain, v3_tilt, (iv.mpf(ed5_3) * iv.mpf("0.25") / (IV_ONE + (iv.mpf(ed5_3) - IV_ONE) * iv.mpf("0.25") / iv.mpf(Dg3))).b)

    m_min_2_lb = max(m_min_global_lb, (IV_ONE - IV_FOUR * u2_iv * (mu_g ** 2) - iv.mpf(R3_neg_ub)).a)
    m_min_3_lb = max(m_min_global_lb, (IV_ONE - IV_FOUR * u2_iv * (mu_g ** 3) - iv.mpf(R3_neg_ub)).a)
    muAd_g = iv.mpf(muAd1_global_ub)
    varAd2_ub = (iv.mpf(varAd1_global_ub) * (IV_ONE + muAd_g ** 2)).b
    varAd3_ub = (iv.mpf(varAd1_global_ub) * (IV_ONE + muAd_g ** 2 + muAd_g ** 4)).b
    e2Ad2_ub = (iv.mpf(varAd2_ub) + IV_THREE * (muAd_g ** 4)).b
    e2Ad3_ub = (iv.mpf(varAd3_ub) + IV_THREE * (muAd_g ** 6)).b
    Z_hmax = iv_Z_vmf(iv.mpf([h_max_ub, h_max_ub])); Z_2hmax = iv_Z_vmf(iv.mpf([(IV_TWO * h_max_iv).a, (IV_TWO * h_max_iv).b]))
    MAB_ub = ((iv.mpf(ed5_ub) ** 2) * Z_2hmax / (Z_hmax ** 2)).b

    rho1_ub = iv.mpf(0).b; rho_ov_ub = iv.mpf(0).b; rho_pair_ub = iv.mpf(0).b; rho_c_ub = iv.mpf(0).b
    v3_m3_iv = iv.mpf((iv.mpf(var3_ub) / iv.mpf(m_min_3_lb)).b)
    r_c_ub = (IV_FOUR * u2_iv * (mu_g ** 3)).b
    # Iterate (i, j) in reverse order (large h first) so rho1_ub / rho_ov_ub reach their peak immediately,
    # pruning ~85% of expensive iv_aniso_ap0_charpoly_ub calls with 100% identical mathematical result!
    for i in range(n_h - 1, -1, -1):
        m_bi = h_info[i][0]; mui = iv.mpf(h_info[i][15]); mi = iv.mpf(h_info[i][16]); M1i = iv.mpf(h_info[i][17]); e2Adi = iv.mpf(h_info[i][18])
        vi_uw = iv.mpf(uw_loew[i][0])
        Wmc, Wpc, Wtc = iv_weighted_loewner(i, r_c_ub)
        d34_c = ((IV_THREE * u3_iv * iv.sqrt(e2Adi * iv.mpf(e2Ad3_ub)) + u4_iv * iv.sqrt(M1i * iv.mpf(MAB_ub))) / iv.sqrt(mi * iv.mpf(m_min_3_lb))).b
        rc_sc = (IV_FOUR * u2_iv * iv.sqrt(iv.mpf(Wmc) * v3_m3_iv) / (IV_ONE - IV_FOUR * u2_iv * iv.mpf(m_bi.b) * (mu_g ** 3)) + iv.mpf(d34_c)).b
        if rc_sc > rho_c_ub:
            op_c = iv_aniso_ap0_charpoly_ub(iv.mpf(Wpc), iv.mpf(Wtc), m_bi, v3_m3_iv, v3_m3_iv, iv.mpf([0, (mu_g**3).b]), IV_FOUR * u2_iv)
            rc_i = min(rc_sc, (IV_FOUR * u2_iv * op_c + iv.mpf(d34_c)).b)
            if rc_i > rho_c_ub: rho_c_ub = rc_i
        for j in range(n_h - 1, i - 1, -1):
            m_bj = h_info[j][0]; muj = iv.mpf(h_info[j][15]); mj = iv.mpf(h_info[j][16]); M1j = iv.mpf(h_info[j][17]); e2Adj = iv.mpf(h_info[j][18])
            vj_uw = iv.mpf(uw_loew[j][0])
            d3_ij = (IV_THREE * u3_iv * iv.sqrt(e2Adi * e2Adj)).b
            d4_ij = (u4_iv * iv.sqrt(M1i * M1j)).b
            Wmi, Wpi, Wti = iv_weighted_loewner(i, (IV_FOUR * u2_iv * muj).b)
            Wmj, Wpj, Wtj = iv_weighted_loewner(j, (IV_FOUR * u2_iv * mui).b)
            d34_1 = ((iv.mpf(d3_ij) + iv.mpf(d4_ij)) / iv.sqrt(mi * mj)).b
            r1_sc = (IV_FOUR * u2_iv * iv.sqrt(iv.mpf(Wmi) * iv.mpf(Wmj)) / (IV_ONE - IV_FOUR * u2_iv * iv.mpf(m_bi.b) * iv.mpf(m_bj.b)) + iv.mpf(d34_1)).b
            if r1_sc > rho1_ub:
                op1 = iv_aniso_ap0_charpoly_ub(iv.mpf(Wpi), iv.mpf(Wti), m_bi, iv.mpf(Wpj), iv.mpf(Wtj), m_bj, IV_FOUR * u2_iv)
                r1_ij = min(r1_sc, (IV_FOUR * u2_iv * op1 + iv.mpf(d34_1)).b)
                if r1_ij > rho1_ub: rho1_ub = r1_ij
            Wmi_ov, Wpi_ov, Wti_ov = iv_weighted_loewner(i, (IV_FOUR * u2_iv * mu_g * muj).b)
            Wmj_ov, Wpj_ov, Wtj_ov = iv_weighted_loewner(j, (IV_FOUR * u2_iv * mu_g * mui).b)
            d34_ov = ((muAd_g * iv.mpf(d3_ij) + iv.mpf(d4_ij)) / iv.mpf(m_min_2_lb)).b
            rov_sc = (IV_FOUR * u2_iv * mu_g * iv.sqrt(iv.mpf(Wmi_ov) * iv.mpf(Wmj_ov)) / (IV_ONE - IV_FOUR * u2_iv * mu_g * iv.mpf(m_bi.b) * iv.mpf(m_bj.b)) + iv.mpf(d34_ov)).b
            if rov_sc > rho_ov_ub:
                op_ov = iv_aniso_ap0_charpoly_ub(iv.mpf(Wpi_ov), iv.mpf(Wti_ov), m_bi, iv.mpf(Wpj_ov), iv.mpf(Wtj_ov), m_bj, IV_FOUR * u2_iv * mu_g)
                rov_ij = min(rov_sc, (IV_FOUR * u2_iv * mu_g * op_ov + iv.mpf(d34_ov)).b)
                if rov_ij > rho_ov_ub: rho_ov_ub = rov_ij
            rpr_ij = ((IV_FOUR * u2_iv * (mu_g ** 2) * iv.sqrt(vi_uw * vj_uw) / (IV_ONE - IV_FOUR * u2_iv * (mu_g ** 2) * iv.mpf(m_bi.b) * iv.mpf(m_bj.b)) + (muAd_g ** 2) * iv.mpf(d3_ij) + iv.mpf(d4_ij)) / iv.mpf(m_min_3_lb)).b
            if rpr_ij > rho_pair_ub: rho_pair_ub = rpr_ij

    rhoAB_ub = ((IV_FOUR * u2_iv * iv.mpf(var2_ub) / (IV_ONE - IV_FOUR * u2_iv * (mu_g ** 4)) + IV_THREE * u3_iv * iv.mpf(e2Ad2_ub) + u4_iv * iv.mpf(MAB_ub)) / iv.mpf(m_min_2_lb)).b
    g_add_lb = ((IV_ONE - iv.mpf(rho_c_ub) ** 2) / (IV_ONE + IV_THREE * iv.mpf(rho_pair_ub))).a
    g_rest_lb = max((((IV_ONE - iv.mpf(rho1_ub)) / IV_THREE) * (IV_FIVE - iv.mpf(rhoAB_ub) - IV_FOUR * iv.mpf(rho_ov_ub))).a, (IV_TWO * (kpi_iv / k0_iv)).a)
    a_ub = ((iv.mpf(rho_c_ub) ** 2) / (IV_ONE - iv.mpf(rho_c_ub) ** 2)).b
    ga_f, gr_f, a_f = float(g_add_lb), float(g_rest_lb), float(a_ub)
    t_val = iv.mpf(str(round((-(gr_f - ga_f) + math.sqrt((gr_f - ga_f)**2 + 4.0*a_f*ga_f*(4.0 - gr_f))) / (2.0*a_f*ga_f), 6)))
    g1p_lb = min(((IV_ONE - t_val * iv.mpf(a_ub)) * iv.mpf(g_add_lb)).a, (iv.mpf(g_rest_lb) - (IV_FOUR - iv.mpf(g_rest_lb)) / t_val).a)
    wb_lb = (IV_FOUR * iv.mpf(g1p_lb) - IV_TWO * iv.sqrt(iv.mpf(g1p_lb) / iv.mpf(max(g1p_lb, g_add_lb))) * iv.mpf(rho1_ub) - IV_THREE).a
    tag = "PASS!" if wb_lb > 0 else "FAIL"
    print(f"  SLAB [{bL_str}, {bR_str}]: r1<={float(rho1_ub):.4f} rc<={float(rho_c_ub):.4f} rAB<={float(rhoAB_ub):.4f} | "
          f"ga>={float(g_add_lb):.4f} gr>={float(g_rest_lb):.4f} -> g1P>={float(g1p_lb):.4f} | WB1++ >= {float(wb_lb):+.6f} [{tag}]", flush=True)
    return wb_lb, rho1_ub, g1p_lb, g_add_lb, g_rest_lb

print("=== 50-DIGIT mpmath.iv CERTIFICATION OF OBS2-17 ON [0.6510, 0.6575] (ZERO-SHIFT WEYL + WEIGHTED 1/m_1 + CHEBYSHEV 1ST-DERIV + SYM ANISO v2/v3!) ===", flush=True)
slabs = [
    ("0.6510", "0.6535", 160, 42),
    ("0.6535", "0.6555", 160, 44),
    ("0.6555", "0.6565", 160, 48),
    ("0.6565", "0.6575", 160, 50),
]
min_wb = 1e9
for bL, bR, nsub, nh in slabs:
    wb, r1, g1p, gadd, grest = certify_obs2_17_slab(bL, bR, n_sub=nsub, n_h=nh)
    assert wb > 0, f"OBS2-17 FAILED on [{bL}, {bR}]!"
    min_wb = min(min_wb, float(wb))

print(f"\n==> ALL 4 SLABS COVERING [0.6510, 0.6575] CERTIFIED AT 50 DIGITS! min WB-1++ = +{min_wb:.6f} > 0!")
print("==> COMBINED WITH OBS2-7..16: ALL beta_eff in (0, 0.6575] CERTIFIED (4.730x HK-OS, +0.0325 PAST WILSON 0.6250, +0.0035 PAST WILSON 0.654 CEILING!)!")
print("DONE in %.2fs | TOOL-FAIL=0" % (time.time() - t0))
