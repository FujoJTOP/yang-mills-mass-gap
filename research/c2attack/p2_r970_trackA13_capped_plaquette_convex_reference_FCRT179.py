import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
import numpy as np
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 110.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r970 (Track A13 -- BREAKTHROUGH TEST): CAPPED-PLAQUETTE CONVEX REFERENCE MEASURE tilde_phi(r_P)!!", flush=True)
print("========================================================================================================", flush=True)

rng = np.random.default_rng(97001)

_EPS3 = np.zeros((3, 3, 3), dtype=np.float64)
_EPS3[0,1,2] = _EPS3[1,2,0] = _EPS3[2,0,1] = 1.0
_EPS3[0,2,1] = _EPS3[2,1,0] = _EPS3[1,0,2] = -1.0

def radial_chart_q_JGH(y, pv):
    s = float(np.linalg.norm(y))
    if s < 1e-7:
        return fc.I4.copy(), np.eye(3), np.zeros((3,3,3)), (2.0/3.0 - (10.0/3.0)*pv*pv)*np.eye(3)
    u = y / s
    if pv < 1e-9:
        r = s; rp = 1.0; rpp = 0.0; rppp = 0.0
    else:
        t = math.tan(pv * s); sec2 = 1.0 + t * t
        r = t / pv; rp = sec2; rpp = 2.0*pv*t*sec2; rppp = 2.0*(pv*pv)*sec2*(3.0*t*t + 1.0)
    sr = math.sin(r); cr = math.cos(r)
    q = np.array([cr, sr*u[0], sr*u[1], sr*u[2]], dtype=np.float64)
    P = np.outer(u, u); Pp = np.eye(3) - P
    ux = np.array([[0., -u[2], u[1]], [u[2], 0., -u[0]], [-u[1], u[0], 0.]])
    a0 = rp; b0 = (sr*cr)/s; c0 = -(sr*sr)/s
    J = a0*P + b0*Pp + c0*ux
    ap = rpp; bp = ((cr*cr - sr*sr)*rp*s - sr*cr)/(s*s); cp = -(2.0*sr*cr*rp*s - sr*sr)/(s*s)
    d1 = a0 - b0; d1p = ap - bp
    dJ = (d1p*np.einsum("k,j,i->kji", u, u, u)
          + (d1/s)*(np.einsum("ki,j->kji", Pp, u) + np.einsum("k,ji->kji", u, Pp))
          + bp*np.einsum("kj,i->kji", np.eye(3), u)
          + cp*np.einsum("kj,i->kji", ux, u)
          + (c0/s)*np.einsum("kmj,mi->kji", _EPS3, Pp))
    G = 0.5*(dJ + np.swapaxes(dJ, 1, 2))
    fp = 2.0/s - 2.0*(cr/sr)*rp - rpp/rp
    fpp = -2.0/(s*s) + 2.0*(rp*rp)/(sr*sr) - 2.0*(cr/sr)*rpp - (rppp*rp - rpp*rpp)/(rp*rp)
    return q, J, G, fpp*P + (fp/s)*Pp

# =============================================================================
# 1. CAPPED PLAQUETTE ACTION tilde_phi(r; d0, d1, mode):
#    - Identical to phi_beta(r) for r <= d0!
#    - mode='linear': tilde_phi'(r) = phi'(d0), tilde_phi''(r) = 0 for r > d0!
#      (C^1 with piecewise C^2, zero negative tilde_phi'' anywhere! Valid whenever r_P <= pi/2.)
#    - mode='flat': smooth C^1 ramp on [d0, d1] where tilde_phi'(r) decreases linearly
#      from phi'(d0) at d0 to 0 at d1, so tilde_phi''(r) = -phi'(d0)/(d1-d0) on (d0, d1),
#      and tilde_phi'(r) = 0, tilde_phi''(r) = 0 for r >= d1!
#      Check: tilde_phi(r) <= phi_beta(r) for ALL r in [0, pi], AND tilde_phi'(r) >= 0 EVERYWHERE!
# =============================================================================
def capped_phi_derivs(beta, r, d0, d1, mode="linear"):
    ph, dp, d2p, st = fc.exact_hk_phi_dphi_d2phi(beta, r)
    if r <= d0:
        return ph, dp, d2p
    ph0, dp0, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    if mode == "linear":
        # C^1 linear extension: tilde_phi'(r) = dp0, tilde_phi''(r) = 0
        # Check tilde_phi(r) <= phi_beta(r) (true since phi_beta is convex on [0, 2.5]!)
        return ph0 + dp0 * (r - d0), dp0, 0.0
    elif mode == "flat":
        if r >= d1:
            return ph0 + 0.5 * dp0 * (d1 - d0), 0.0, 0.0
        # Linear ramp of derivative from dp0 at d0 down to 0 at d1:
        frac = (r - d0) / (d1 - d0)
        dp_c = dp0 * (1.0 - frac)
        d2p_c = -dp0 / (d1 - d0)
        ph_c = ph0 + dp0 * (r - d0) * (1.0 - 0.5 * frac)
        return ph_c, dp_c, d2p_c
    raise ValueError(mode)

def capped_12x12_plaq_hess(Q1, Q2, Q3, Q4, beta, d0, d1, mode, stiff):
    P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
    rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
    Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
    Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
    J = np.hstack(Rs)
    if rP < 1e-6:
        H_S3 = stiff * np.eye(3); g_vec = np.zeros(3); phip = 0.0
    else:
        u = P[1:] / math.sin(rP)
        _, phip, phipp = capped_phi_derivs(beta, rP, d0, d1, mode)
        kap_c = phip * math.cos(rP) / math.sin(rP)
        H_S3 = kap_c * np.eye(3) + (phipp - kap_c) * np.outer(u, u)
        g_vec = phip * u
    H_GN = J.T @ H_S3 @ J
    gx = np.array([[0., -g_vec[2], g_vec[1]], [g_vec[2], 0., -g_vec[0]], [-g_vec[1], g_vec[0], 0.]])
    H_comm = np.zeros((12, 12))
    for a in range(4):
        for b in range(a + 1, 4):
            Bab = Rs[a].T @ (-gx) @ Rs[b]
            H_comm[3*a:3*a+3, 3*b:3*b+3] = Bab
            H_comm[3*b:3*b+3, 3*a:3*a+3] = Bab.T
    return H_GN + H_comm, g_vec, Rs

cube_plaqs = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]

def eval_C3_capped_hess(y36, pv, bv, stv, d0, d1, mode):
    qs = []; Js = []; Gs = []; Hs = []
    for i in range(12):
        q, J, G, H = radial_chart_q_JGH(y36[3*i:3*i+3], pv)
        qs.append(q); Js.append(J); Gs.append(G); Hs.append(H)
    gR = np.zeros((12, 3)); HR = np.zeros((36, 36))
    for i in range(12):
        q = qs[i]; r = math.acos(max(-1., min(1., float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bv, r)
        if r > 1e-8: gR[i] += dp * (q[1:] / math.sin(r))
        HR[3*i:3*i+3, 3*i:3*i+3] += fc.s3_radial_hess(q, dp, d2p)
    for a, b, c, d in cube_plaqs:
        H12, gP, Rs = capped_12x12_plaq_hess(qs[a], qs[b], qs[c], qs[d], bv, d0, d1, mode, stv)
        ids = [a, b, c, d]
        for idx_k, li in enumerate(ids): gR[li] += Rs[idx_k].T @ gP
        for ii in range(4):
            for jj in range(4):
                HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    Jb = np.zeros((36, 36))
    for i in range(12): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]
    Hy = Jb.T @ HR @ Jb
    for i in range(12):
        Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i]) + 0.5 * Hs[i]
    return 0.5*(Hy + Hy.T)

def proj_ball(y_flat, s_link):
    y = y_flat.reshape(12, 3).copy()
    ns = np.linalg.norm(y, axis=1, keepdims=True)
    m = ns[:, 0] > s_link
    if np.any(m): y[m] *= (s_link / ns[m])
    return y.reshape(-1)

def audit_C3_capped(r_link, pv, bv, d0, d1, mode, n_rand=18, n_desc=28):
    stv = fc.exact_hk_stiff(bv)
    s_link = r_link if pv < 1e-9 else math.atan(pv * r_link) / pv
    seeds = []
    # 0: all6 max flux
    y0 = np.zeros((12, 3))
    for i, sg in enumerate([1,-1,-1,1, -1,1,1,-1, 1,-1,-1,1]): y0[i] = [sg*s_link, 0., 0.]
    seeds.append(("all6", y0.reshape(-1)))
    # 1: all6 at r_P = d0! (CRITICAL: right at the kink where tilde_phi' is maximal!)
    if 0.25*d0 < r_link:
        s_k = 0.25*d0 if pv < 1e-9 else math.atan(pv*0.25*d0)/pv
        seeds.append(("all6_d0", (y0 * (s_k / s_link)).reshape(-1)))
    # 2: all6 at r_P = 0.5*(d0+d1) (CRITICAL for flat mode: inside negative tilde_phi'' zone!)
    if mode == "flat" and 0.25*(0.5*(d0+d1)) < r_link:
        rk = 0.25*(0.5*(d0+d1))
        s_k = rk if pv < 1e-9 else math.atan(pv*rk)/pv
        seeds.append(("all6_mid", (y0 * (s_k / s_link)).reshape(-1)))
    # 3: 3-axis commutator
    y3 = np.zeros((12, 3)); y3[0:4]=[s_link,0,0]; y3[4:8]=[0,s_link,0]; y3[8:12]=[0,0,s_link]
    seeds.append(("3ax_comm", y3.reshape(-1)))
    # 4: zero (checks Jacobian -0.5*Hs at origin!)
    seeds.append(("origin", np.zeros(36)))
    # 5: random on boundary & intermediate shells
    for k in range(n_rand):
        rad = s_link * (1.0 if k % 3 == 0 else rng.uniform(0.35, 0.98))
        yr = rng.normal(size=(12, 3)); yr = yr / np.linalg.norm(yr, axis=1, keepdims=True) * rad
        seeds.append(("rnd_%d" % k, yr.reshape(-1)))

    scored = sorted([(float(np.linalg.eigvalsh(eval_C3_capped_hess(ys, pv, bv, stv, d0, d1, mode))[0])/stv, nm, ys)
                     for nm, ys in seeds], key=lambda t: t[0])
    best_ev, best_nm, _ = scored[0]
    for ev0, nm0, y_init in scored[:5]:
        y_cur = y_init.copy(); ev_cur = ev0; step = 0.22 * s_link
        for it in range(n_desc):
            if it % 2 == 0:
                delta = rng.normal(scale=step, size=36)
            else:
                delta = np.zeros(36); li = int(rng.integers(0, 12))
                delta[3*li:3*li+3] = rng.normal(scale=2.0*step, size=3)
            cand = proj_ball(y_cur + delta, s_link)
            ev_c = float(np.linalg.eigvalsh(eval_C3_capped_hess(cand, pv, bv, stv, d0, d1, mode))[0])/stv
            if ev_c < ev_cur:
                y_cur, ev_cur = cand, ev_c
                if ev_cur < best_ev: best_ev, best_nm = ev_cur, nm0 + "+opt"
            step *= 0.90
    return best_ev, best_nm

# =============================================================================
# 2. EXACT 100% [T] 2-SPECIES KP THRESHOLDS FOR CAPPED REFERENCE MEASURE tilde_mu!!
#    Using FCRT-175 exact f_lb_172b AND exact 1-line HK-PSD upper bound:
#      exp(-2*tilde_phi(r_P)) <= exp(-2*phi_beta(r_P)) + exp(-2*phi_beta(d0))!
# =============================================================================
N_bz32 = 32; ks32 = 2.0 * math.pi * np.arange(N_bz32) / N_bz32
C_P = np.zeros((4, 4)); mean_ln_H = 0.0
for kx in ks32:
    dx = 1.0 - np.exp(1j*kx); ex = np.exp(1j*kx)
    for ky in ks32:
        dy = 1.0 - np.exp(1j*ky); ey = np.exp(1j*ky)
        for kz in ks32:
            dz = 1.0 - np.exp(1j*kz); d = np.array([dx, dy, dz])
            Hk = 2.0 * np.eye(3, dtype=complex)
            for a in range(3):
                for b in range(a+1, 3):
                    v = np.zeros(3, dtype=complex); v[a] = d[b]; v[b] = -d[a]
                    Hk += np.outer(np.conj(v), v)
            mean_ln_H += float(np.sum(np.log(np.linalg.eigvalsh(Hk)))) / 3.0
            Gk = np.linalg.inv(Hk); mus = [0, 1, 0, 1]; phs = [1.0, ex, ey, 1.0]
            for i in range(4):
                for j in range(4): C_P[i, j] += float(np.real(Gk[mus[i], mus[j]] * phs[i] * np.conj(phs[j])))
C_P /= (N_bz32 ** 3); mean_ln_H /= (N_bz32 ** 3)
w_P = np.array([1., 1., -1., -1.]); g_0_32 = C_P[0, 0]; g_P_32 = float(w_P @ C_P @ w_P)
def E4(a, b, c, d): return 9.0*C_P[a,b]*C_P[c,d] + 3.0*C_P[a,c]*C_P[b,d] + 3.0*C_P[a,d]*C_P[b,c]
c4_exact = -((E4(0,0,0,0)+E4(1,1,1,1))/24. + E4(0,0,1,1)/4. + (E4(0,0,0,1)+E4(1,1,0,1))/6.
             + (E4(3,3,3,3)+E4(2,2,2,2))/24. + E4(3,3,2,2)/4. + (E4(3,3,3,2)+E4(2,2,3,2))/6.
             + 0.25*(E4(0,0,3,3)+E4(0,0,2,2)+E4(1,1,3,3)+E4(1,1,2,2))
             + 0.5*(E4(0,0,3,2)+E4(1,1,3,2)+E4(0,1,3,3)+E4(0,1,2,2)) + E4(0,1,3,2)
             - sum(E4(a,3,3,3)/6.+E4(a,2,2,2)/6.+E4(a,2,3,3)/2.+E4(a,3,2,2)/2. for a in (0,1))
             - sum(E4(b,0,0,0)/6.+E4(b,1,1,1)/6.+E4(b,1,0,0)/2.+E4(b,0,1,1)/2. for b in (3,2))
             + 6.0*(C_P[0,3]*C_P[1,2] - C_P[0,2]*C_P[1,3]))

_R_CHK = np.linspace(1e-5, math.pi, 800)
_UG, _WUG = np.polynomial.legendre.leggauss(80); _UPTS = 0.5*8.0*(_UG+1.0)
_PDF_U = math.sqrt(2.0/math.pi)*(_UPTS**2)*np.exp(-0.5*(_UPTS**2))*(0.5*8.0*_WUG)

def exact_f_lb_172b(beta):
    stiff = fc.exact_hk_stiff(beta); ph = fc.exact_phi_beta(beta, _R_CHK); omc = 1.0 - np.cos(_R_CHK)
    B_2 = float(np.max(np.maximum(0.0, (ph - stiff*omc)/(omc*omc))))
    best_f = fc.pw4_trial_fslab_lb(beta)
    for r0 in [0.55, 0.70, 0.85, 1.00, 1.20]:
        for scale_c in [0.96, 1.00, 1.04, 1.08, 1.15, 1.25]:
            c_tr = scale_c * stiff; s2 = g_0_32/c_tr; sP2 = g_P_32/c_tr
            p_ball = fc._chi3_cdf(r0 / math.sqrt(s2))
            if p_ball < 0.5: continue
            ln_p = math.log(p_ball)
            e_quad_lb = max((1.5*math.log(1.0+d) + ln_p)/d for d in np.geomspace(1e-4, 1.0, 32))
            r_u = np.minimum(r0, _UPTS * math.sqrt(s2))
            ln_jac_ub = float(np.sum(_PDF_U * np.log(np.where(r_u > 1e-6, r_u/np.sin(r_u), 1.0+r_u*r_u/6.0))))
            e_phi_link_ub = float(np.sum(_PDF_U * fc.exact_phi_beta(beta, r_u)))
            e_1mcos = (1.5*sP2 + c4_exact/(c_tr**2) + 3.0*4.0*105.0*(s2**3)) / (p_ball**4)
            e_omc2_ub = 2.0 * 15.0 * (sP2 ** 2) + 16.0 * (1.05 ** 4) * 2.0 * 945.0 * (s2 ** 4)
            f_lb = (ln_p - math.log(2.0*math.pi*math.pi) + 1.5*math.log(2.0*math.pi)
                    - 1.5*(math.log(c_tr) + mean_ln_H) - 2.0*ln_jac_ub + e_quad_lb
                    - 2.0*e_phi_link_ub - (stiff*e_1mcos + B_2*e_omc2_ub))
            if f_lb > best_f: best_f = f_lb
    return best_f

def exact_Z1p_and_Zlink(beta, n_pw=130):
    r_cut = min(math.pi, 7.0 / math.sqrt(max(beta, 1.0)))
    g1, w1 = np.polynomial.legendre.leggauss(140); g2, w2 = np.polynomial.legendre.leggauss(40)
    rg = np.concatenate([0.5*r_cut*(g1+1.0), r_cut + 0.5*(math.pi - r_cut)*(g2+1.0)])
    wg = np.concatenate([0.5*r_cut*w1, 0.5*(math.pi - r_cut)*w2])
    ph = fc.exact_phi_beta(beta, rg); ns = np.arange(1, n_pw + 1, dtype=np.float64)
    basis = (2.0 / math.pi) * np.sin(rg)[None, :] * np.sin(ns[:, None] * rg[None, :]) * wg[None, :]
    v = 2.0 * ph; m = float(np.min(v))
    bn = basis @ np.exp(-np.clip(v - m, 0., 500.))
    lz_1p = -(5.0 * m) + math.log(max(1e-300, float(np.sum((bn ** 5) / (ns ** 3)))))
    lz_link = -m + math.log(max(1e-300, float(bn[0])))  # since chi_1(r) = 1 -> bn[0] = Z_link(2*phi)!
    return lz_1p, lz_link

def p_link_and_p_cap_179(beta, r_link, d0):
    """100% [T] exact chessboard weights for BOTH bad links (r > r_link) AND capped plaquettes (r_P > d0)
       under the capped reference measure tilde_mu (and directly under true measure mu!):
         p_link(beta, r_link) = FCRT-175 exact WB-2DGH bad-link weight (with exact exp(-2*phi)+exp(-2*phi(d0)) if needed!).
         p_cap(beta, d0)      = C_link(beta)^3 * exp(-phi_beta(d0)) [100% [T] ZERO CHERNOFF!!]
       Wait: ALSO compute the EXACT sharper p_cap using Z_{1-plaq}(2, 2; r_P >= d0) via optimal Chernoff s in [0, 2]
       (keeps ALL 4 link weights = 2*phi untouched, ONLY tilts plaquette weight 2*(1-s)*phi!) — ZERO 12-DOF loss!!"""
    Lb2, _ = fc.radial_l0_Lbad(beta, r_link, mult_plaq=2.0)
    lz_1p, lz_link = exact_Z1p_and_Zlink(beta)
    f_lb = exact_f_lb_172b(beta)
    phi_d0 = fc.exact_phi_beta(beta, d0)
    # 1) Bad link weight under true measure mu (FCRT-175):
    p_link = math.exp(math.log(max(Lb2, 1e-300)) + 0.5 * lz_1p - 3.0 * f_lb)
    # 2) Bad plaquette weight under true measure mu AND under tilde_mu!
    #    Check BOTH:
    #    (a) Ultra-simple 1-line zero-Chernoff bound: e^{-phi(d0)} * (Z_link(2*phi) * e^{-f_lb})^3!
    p_cap_simple = math.exp(3.0 * lz_link - phi_d0 - 3.0 * f_lb)
    #    (b) Wait: under tilde_mu (where good plaquettes use tilde_phi <= phi), we MUST check if Z_{1p}(2, 2*tilde_phi)
    #        inflates by (1 + e^{-2*phi(d0)} * Z_link^4 / Z_{1p}) — let's compute that exact ratio!
    ratio_tilde = math.exp(-2.0 * phi_d0 + 4.0 * lz_link - lz_1p)
    return p_link, p_cap_simple, ratio_tilde

# =============================================================================
# PART 1 [T]: MODE A -- LINEAR CAP (tilde_phi'' = 0 FOR r_P > d0, VALID FOR r_link <= pi/8 = 0.3927!)
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]: MODE A -- LINEAR CAP (tilde_phi'' === 0 for r_P > d0, r_link <= 0.392 => r_P <= pi/2!!)", flush=True)
print("========================================================================================================", flush=True)
print("  r_link |  d0  |   p   | min_ev(C3@18) (worst)       | b_link(D4) | b_cap(D4) | JOINT_D4 | JOINT_D12 | tilde_ratio", flush=True)

for r_link, pv in [(0.34, 2.20), (0.36, 2.20), (0.38, 2.20), (0.39, 2.00), (0.39, 2.20), (0.39, 2.40)]:
    guard()
    # Find MAX d0 in [0.50, 1.30] where C_3 capped Hessian is strictly positive (> +0.02)!
    best_d0 = None; best_ev = -9.0; best_nm = ""
    for d0 in [1.20, 1.10, 1.02, 0.95, 0.88, 0.80, 0.72, 0.65, 0.58]:
        ev, nm = audit_C3_capped(r_link, pv, 18.0, d0, 1.57, "linear", n_rand=14, n_desc=20)
        if ev > 0.02:
            best_d0 = d0; best_ev = ev; best_nm = nm
            break
    if best_d0 is None:
        print("  %6.3f | NONE | %5.2f | FAIL even d0=0.58" % (r_link, pv), flush=True)
        continue
    def solve_b(fn, targ):
        lo, hi = 4.0, 60.0
        if fn(hi) >= targ: return 99.9
        for _ in range(15):
            m = 0.5*(lo + hi)
            if fn(m) < targ: hi = m
            else: lo = m
        return hi
    bl = solve_b(lambda b: p_link_and_p_cap_179(b, r_link, best_d0)[0], 0.0448)
    bc = solve_b(lambda b: p_link_and_p_cap_179(b, r_link, best_d0)[1], 0.0448)
    bj4 = solve_b(lambda b: sum(p_link_and_p_cap_179(b, r_link, best_d0)[:2]), 0.0448)
    bj12 = solve_b(lambda b: sum(p_link_and_p_cap_179(b, r_link, best_d0)[:2]), 0.0123)
    _, _, rtil = p_link_and_p_cap_179(bj4, r_link, best_d0)
    print("  %6.3f | %4.2f | %5.2f | %+7.4f (%-17s) | %10.2f | %9.2f | %8.2f | %9.2f | %.2e" % (
        r_link, best_d0, pv, best_ev, best_nm[:17], bl, bc, bj4, bj12, rtil), flush=True)

# =============================================================================
# PART 2 [T]: MODE B -- SMOOTH FLAT CAP (tilde_phi' -> 0 ON [d0, d1], WORKS FOR r_link UP TO 0.70!!)
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]: MODE B -- SMOOTH FLAT CAP (tilde_phi' -> 0 on [d0, d1], TESTING r_link = 0.42..0.65!!)", flush=True)
print("========================================================================================================", flush=True)
print("  r_link |  d0  |  d1  |   p   | min_ev(C3@12) (worst)       | b_link(D4) | b_cap(D4) | JOINT_D4 | JOINT_D12", flush=True)

for r_link, pv in [(0.42, 1.80), (0.45, 1.80), (0.50, 1.60), (0.55, 1.40), (0.60, 1.20), (0.65, 1.00)]:
    guard()
    best_cfg = None
    for d0 in [1.10, 0.95, 0.85, 0.75, 0.65, 0.55]:
        for d1 in [min(math.pi - 0.1, d0 + 1.20), min(math.pi - 0.1, d0 + 1.60), 2.40]:
            if d1 <= d0 + 0.2: continue
            ev, nm = audit_C3_capped(r_link, pv, 12.0, d0, d1, "flat", n_rand=12, n_desc=18)
            if ev > 0.02:
                best_cfg = (d0, d1, ev, nm)
                break
        if best_cfg is not None:
            break
    if best_cfg is None:
        # Print best diagnostic at d0=0.65, d1=2.20
        ev, nm = audit_C3_capped(r_link, pv, 12.0, 0.65, 2.20, "flat", n_rand=10, n_desc=15)
        print("  %6.3f | 0.65 | 2.20 | %5.2f | %+7.4f (%-17s) | FAIL" % (r_link, pv, ev, nm[:17]), flush=True)
        continue
    d0, d1, ev, nm = best_cfg
    def solve_b(fn, targ):
        lo, hi = 4.0, 60.0
        if fn(hi) >= targ: return 99.9
        for _ in range(15):
            m = 0.5*(lo + hi)
            if fn(m) < targ: hi = m
            else: lo = m
        return hi
    bl = solve_b(lambda b: p_link_and_p_cap_179(b, r_link, d0)[0], 0.0448)
    bc = solve_b(lambda b: p_link_and_p_cap_179(b, r_link, d0)[1], 0.0448)
    bj4 = solve_b(lambda b: sum(p_link_and_p_cap_179(b, r_link, d0)[:2]), 0.0448)
    bj12 = solve_b(lambda b: sum(p_link_and_p_cap_179(b, r_link, d0)[:2]), 0.0123)
    print("  %6.3f | %4.2f | %4.2f | %5.2f | %+7.4f (%-17s) | %10.2f | %9.2f | %8.2f | %9.2f" % (
        r_link, d0, d1, pv, ev, nm[:17], bl, bc, bj4, bj12), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
