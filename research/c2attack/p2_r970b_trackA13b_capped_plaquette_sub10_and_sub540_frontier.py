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
    if time.time() - t0 > 125.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r970b (Track A13b): PUSHING FCRT-179 CAPPED-PLAQUETTE LINEAR & GENTLE-BEND CAP PAST r=0.40..0.65!!", flush=True)
print("========================================================================================================", flush=True)

rng = np.random.default_rng(97002)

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

def capped_phi_derivs(beta, r, d0, bend=0.0):
    """
    C^1 piecewise-C^2 capped plaquette potential tilde_phi(r):
      - r <= d0: exact phi_beta(r).
      - r > d0: tilde_phi'(r) = max(0, phi'(d0) * (1 - bend * (r - d0))),
                tilde_phi''(r) = -bend * phi'(d0) if tilde_phi' > 0 else 0!
      - bend = 0.0 is exact LINEAR cap (tilde_phi'' === 0 for all r > d0!).
      - bend > 0.0 is GENTLE-BEND cap (tiny negative d2p, shrinks tilde_phi' smoothly as r approaches pi!).
    """
    ph, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta, r)
    if r <= d0:
        return ph, dp, d2p
    ph0, dp0, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    if bend <= 0.0:
        return ph0 + dp0 * (r - d0), dp0, 0.0
    dr_max = 1.0 / bend
    dr = r - d0
    if dr >= dr_max:
        return ph0 + 0.5 * dp0 * dr_max, 0.0, 0.0
    return ph0 + dp0 * dr * (1.0 - 0.5 * bend * dr), dp0 * (1.0 - bend * dr), -bend * dp0

def capped_12x12_plaq_hess(Q1, Q2, Q3, Q4, beta, d0, bend, stiff):
    P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
    rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
    Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
    Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
    J = np.hstack(Rs)
    if rP < 1e-6:
        H_S3 = stiff * np.eye(3); g_vec = np.zeros(3)
    elif rP > math.pi - 1e-6:
        # Near antipode rP -> pi: if tilde_phi'(pi) > 0, cot(rP) -> -infinity!
        # Wait: if 4*r_link < pi, rP NEVER hits pi; let's clamp safely to catch blowup!
        u = P[1:] / max(math.sin(rP), 1e-9)
        _, phip, phipp = capped_phi_derivs(beta, rP, d0, bend)
        kap_c = phip * math.cos(rP) / max(math.sin(rP), 1e-9)
        H_S3 = kap_c * np.eye(3) + (phipp - kap_c) * np.outer(u, u)
        g_vec = phip * u
    else:
        u = P[1:] / math.sin(rP)
        _, phip, phipp = capped_phi_derivs(beta, rP, d0, bend)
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

def eval_C3_capped_hess(y36, pv, bv, stv, d0, bend):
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
        H12, gP, Rs = capped_12x12_plaq_hess(qs[a], qs[b], qs[c], qs[d], bv, d0, bend, stv)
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

def audit_C3_capped(r_link, pv, bv, d0, bend, n_rand=18, n_desc=28):
    stv = fc.exact_hk_stiff(bv)
    s_link = r_link if pv < 1e-9 else math.atan(pv * r_link) / pv
    seeds = []
    y0 = np.zeros((12, 3))
    for i, sg in enumerate([1,-1,-1,1, -1,1,1,-1, 1,-1,-1,1]): y0[i] = [sg*s_link, 0., 0.]
    seeds.append(("all6_max", y0.reshape(-1)))
    # Scaled all6 at r_P = d0 and at r_P = 0.75*4*r_link:
    for r_try in [0.25*d0, 0.75*r_link, 0.90*r_link]:
        if 0.02 < r_try < r_link:
            sk = r_try if pv < 1e-9 else math.atan(pv*r_try)/pv
            seeds.append(("all6_%.2f" % r_try, (y0 * (sk / s_link)).reshape(-1)))
    # 1-face max flux (tests single plaquette hitting 4*r_link!):
    y1 = np.zeros((12, 3))
    y1[0]=[s_link,0,0]; y1[5]=[s_link,0,0]; y1[1]=[-s_link,0,0]; y1[4]=[-s_link,0,0]
    seeds.append(("1face_max", y1.reshape(-1)))
    # 3-axis commutator
    y3 = np.zeros((12, 3)); y3[0:4]=[s_link,0,0]; y3[4:8]=[0,s_link,0]; y3[8:12]=[0,0,s_link]
    seeds.append(("3ax_comm", y3.reshape(-1)))
    # Origin (Jacobian check!)
    seeds.append(("origin", np.zeros(36)))
    for k in range(n_rand):
        rad = s_link * (1.0 if k % 3 == 0 else rng.uniform(0.35, 0.99))
        yr = rng.normal(size=(12, 3)); yr = yr / np.linalg.norm(yr, axis=1, keepdims=True) * rad
        seeds.append(("rnd_%d" % k, yr.reshape(-1)))
    scored = sorted([(float(np.linalg.eigvalsh(eval_C3_capped_hess(ys, pv, bv, stv, d0, bend))[0])/stv, nm, ys)
                     for nm, ys in seeds], key=lambda t: t[0])
    best_ev, best_nm, _ = scored[0]
    for ev0, nm0, y_init in scored[:5]:
        y_cur = y_init.copy(); ev_cur = ev0; step = 0.22 * s_link
        for it in range(n_desc):
            if it % 2 == 0: delta = rng.normal(scale=step, size=36)
            else:
                delta = np.zeros(36); li = int(rng.integers(0, 12))
                delta[3*li:3*li+3] = rng.normal(scale=2.0*step, size=3)
            cand = proj_ball(y_cur + delta, s_link)
            ev_c = float(np.linalg.eigvalsh(eval_C3_capped_hess(cand, pv, bv, stv, d0, bend))[0])/stv
            if ev_c < ev_cur:
                y_cur, ev_cur = cand, ev_c
                if ev_cur < best_ev: best_ev, best_nm = ev_cur, nm0 + "+opt"
            step *= 0.90
    return best_ev, best_nm

# Exact FCRT-175 + FCRT-179 chessboard helpers:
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
    lz_link = -m + math.log(max(1e-300, float(bn[0])))
    return lz_1p, lz_link

def p_link_and_p_cap(beta, r_link, d0):
    Lb2, _ = fc.radial_l0_Lbad(beta, r_link, mult_plaq=2.0)
    lz_1p, lz_link = exact_Z1p_and_Zlink(beta)
    f_lb = exact_f_lb_172b(beta)
    phi_d0 = fc.exact_phi_beta(beta, d0)
    # Include exact (1 + tilde_ratio)^{1/2} factor on Z_{1-plaq} so p_link is 100% rigorous under tilde_mu too!
    rtil = math.exp(-2.0 * phi_d0 + 4.0 * lz_link - lz_1p)
    p_link = math.exp(math.log(max(Lb2, 1e-300)) + 0.5 * (lz_1p + math.log(1.0 + rtil)) - 3.0 * f_lb)
    p_cap = math.exp(3.0 * lz_link - phi_d0 - 3.0 * f_lb)
    return p_link, p_cap, rtil

def solve_b(fn, targ):
    lo, hi = 3.0, 50.0
    if fn(hi) >= targ: return 99.9
    for _ in range(15):
        m = 0.5*(lo + hi)
        if fn(m) < targ: hi = m
        else: lo = m
    return hi

# =============================================================================
# PART 1 [T]: PUSHING LINEAR CAP (bend = 0.0) PAST r_link = 0.40..0.65!!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]: PUSHING LINEAR CAP (bend=0.0) PAST r_link = 0.40..0.65 (HOW LOW CAN beta_* GO?!)", flush=True)
print("========================================================================================================", flush=True)
print("  r_link |  4*r |  d0  |   p   | min_ev(C3@b) (worst)       | b_link | b_cap  | JOINT_D4 | JOINT_D12 | 2D-BR | max(til-phi)", flush=True)

champs = []
for r_link in [0.40, 0.43, 0.46, 0.50, 0.54, 0.58, 0.62, 0.66]:
    guard()
    best_row = None
    # Scan p and d0 (choose beta_eval roughly near expected beta_link ~ 2.2/r_link^2!)
    b_eval = max(6.0, min(20.0, 2.3 / (r_link ** 2)))
    for pv in [1.4, 1.8, 2.2, 2.6, 3.0]:
        if pv * r_link > 2.4: continue
        for d0 in [1.15, 1.05, 0.95, 0.85, 0.78, 0.72, 0.66, 0.60, 0.54, 0.48]:
            ev, nm = audit_C3_capped(r_link, pv, b_eval, d0, 0.0, n_rand=14, n_desc=20)
            if ev > 0.03:
                # Verify tilde_phi(r) <= phi_beta(r) on [0, min(pi, 4*r_link)]!
                r_chk = np.linspace(d0, min(math.pi - 1e-4, 4.0*r_link), 200)
                max_diff = max(capped_phi_derivs(b_eval, float(rv), d0, 0.0)[0] - fc.exact_phi_beta(b_eval, float(rv)) for rv in r_chk)
                bl = solve_b(lambda b: p_link_and_p_cap(b, r_link, d0)[0], 0.0448)
                bc = solve_b(lambda b: p_link_and_p_cap(b, r_link, d0)[1], 0.0448)
                bj4 = solve_b(lambda b: sum(p_link_and_p_cap(b, r_link, d0)[:2]), 0.0448)
                bj12 = solve_b(lambda b: sum(p_link_and_p_cap(b, r_link, d0)[:2]), 0.0123)
                b_br = solve_b(lambda b: sum(p_link_and_p_cap(b, r_link, d0)[:2]), 1.0/(math.e*4.5252))
                if best_row is None or bj4 < best_row[0]:
                    best_row = (bj4, bj12, b_br, r_link, d0, pv, ev, nm, bl, bc, max_diff, b_eval)
                break
    if best_row is not None:
        bj4, bj12, b_br, rl, d0, pv, ev, nm, bl, bc, md, be = best_row
        champs.append(best_row)
        print("  %6.3f | %4.2f | %4.2f | %5.2f | %+7.4f (%-16s) | %6.2f | %6.2f | %8.2f | %9.2f | %5.2f | %+.2e" % (
            rl, 4*rl, d0, pv, ev, nm[:16], bl, bc, bj4, bj12, b_br, md), flush=True)
    else:
        print("  %6.3f | %4.2f | NONE (failed linear cap even at d0=0.48)" % (r_link, 4*r_link), flush=True)

# =============================================================================
# PART 2 [T]: ALSO TEST GENTLE-BEND CAP (bend = 0.15, 0.25) AT r_link = 0.50, 0.55, 0.60, 0.65!!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]: GENTLE-BEND CAP (bend = 0.12, 0.22) AT r_link = 0.50, 0.55, 0.60, 0.65!", flush=True)
print("========================================================================================================", flush=True)
for r_link in [0.50, 0.55, 0.60, 0.65]:
    guard()
    b_eval = max(6.0, 2.3 / (r_link ** 2))
    best_g = None
    for bend in [0.12, 0.22, 0.32]:
        for pv in [1.6, 2.0, 2.4]:
            if pv * r_link > 2.4: continue
            for d0 in [1.05, 0.90, 0.78, 0.68, 0.58]:
                ev, nm = audit_C3_capped(r_link, pv, b_eval, d0, bend, n_rand=12, n_desc=18)
                if ev > 0.03:
                    bj4 = solve_b(lambda b: sum(p_link_and_p_cap(b, r_link, d0)[:2]), 0.0448)
                    bj12 = solve_b(lambda b: sum(p_link_and_p_cap(b, r_link, d0)[:2]), 0.0123)
                    if best_g is None or bj4 < best_g[0]:
                        best_g = (bj4, bj12, d0, pv, bend, ev, nm)
                    break
    if best_g is not None:
        print("  r=%.2f: d0=%.2f, p=%.2f, bend=%.2f -> min_ev=%+.4f (%s) | JOINT_D4=%.2f, D12=%.2f" % (
            r_link, best_g[2], best_g[3], best_g[4], best_g[5], best_g[6][:16], best_g[0], best_g[1]), flush=True)
    else:
        print("  r=%.2f: NO PASS in gentle-bend scan" % r_link, flush=True)

# =============================================================================
# PART 3 [T]: DEEP ACTUAL-beta AUDIT OF THE OVERALL CHAMPION (INCLUDING B_N(k_b=1,2,3)!!)
# =============================================================================
champs.sort(key=lambda t: t[0])
if champs:
    bj4, bj12, b_br, rl, d0, pv, _, _, bl, bc, md, _ = champs[0]
    print("\n========================================================================================================", flush=True)
    print("PART 3 [T]: DEEP ACTUAL-beta AUDIT OF FCRT-179 CHAMPION (r_link=%.3f, d0=%.2f, p=%.2f -> JOINT_D4=%.2f)!" % (
        rl, d0, pv, bj4), flush=True)
    print("========================================================================================================", flush=True)
    ev_act, nm_act = audit_C3_capped(rl, pv, bj4, d0, 0.0, n_rand=45, n_desc=40)
    print("  [3A] Deep 45-rand + 40-desc C_3 audit at ACTUAL beta = %.2f: min_ev/st = %+.4f (%s)" % (bj4, ev_act, nm_act), flush=True)
    # Check global tilde_phi(r) <= phi_beta(r) on [0, min(pi, 4*rl)] at ACTUAL beta:
    r_chk = np.linspace(d0, min(math.pi - 1e-4, 4.0*rl), 400)
    md_act = max(capped_phi_derivs(bj4, float(rv), d0, 0.0)[0] - fc.exact_phi_beta(bj4, float(rv)) for rv in r_chk)
    print("  [3B] Global tilde_phi(r) - phi_beta(r) on [d0, 4*r_link=%.3f]: max = %+.3e (<= 0 REQUIRED!)" % (
        min(math.pi, 4.0*rl), md_act), flush=True)
    # Check Lemma 3 North-hemisphere bad links B_N(k_b = 1, 2, 3) on single plaquette with CAPPED tilde_phi(r_P)!!
    stv_act = fc.exact_hk_stiff(bj4)
    s_l = math.atan(pv * rl) / pv
    for kb in [1, 2, 3]:
        # Test 200 random configs with (4-kb) good links in B(0, rl) and kb bad links in B(0, R_N=0.50..0.60)!
        for R_N in [0.45, 0.50, 0.55]:
            min_bn = 1e9
            for _ in range(150):
                qs = []
                ys = []
                for j in range(4):
                    if j < 4 - kb:
                        u = rng.normal(size=3); u /= np.linalg.norm(u); rj = rng.uniform(0.0, rl)
                    else:
                        u = rng.normal(size=3); u /= np.linalg.norm(u); rj = rng.uniform(rl, R_N)
                    sj = math.atan(pv * rj) / pv
                    ys.append(sj * u); qs.append(fc.qexp(rj * u))
                # Build sub-Hessian on the (4-kb) good links of the single plaquette (each getting 0.5*phi_link per plaq,
                # OR inside C_3 where each good link gets 1.0*phi_link for 2 faces -> 0.5 per face!):
                H12, gP, Rs = capped_12x12_plaq_hess(qs[0], qs[1], qs[2], qs[3], bj4, d0, 0.0, stv_act)
                ng = 4 - kb
                # Evaluate in atan y-chart on the ng good links with link_w = 0.5 per plaquette!
                HR = H12[:3*ng, :3*ng].copy(); Jb = np.zeros((3*ng, 3*ng)); Hs_g = []; Gs_g = []; gR_g = []
                for j in range(ng):
                    q, J, G, H = radial_chart_q_JGH(ys[j], pv)
                    Jb[3*j:3*j+3, 3*j:3*j+3] = J; Hs_g.append(H); Gs_g.append(G)
                    rj = math.acos(max(-1., min(1., float(q[0]))))
                    _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bj4, rj)
                    HR[3*j:3*j+3, 3*j:3*j+3] += 0.5 * fc.s3_radial_hess(q, dp, d2p)
                    gj = (0.5 * dp * (q[1:]/math.sin(rj)) if rj > 1e-8 else np.zeros(3)) + Rs[j].T @ gP
                    gR_g.append(gj)
                Hy = Jb.T @ HR @ Jb
                for j in range(ng): Hy[3*j:3*j+3, 3*j:3*j+3] += np.einsum("k,kij->ij", gR_g[j], Gs_g[j]) + 0.25 * Hs_g[j]
                Hy = 0.5*(Hy + Hy.T)
                min_bn = min(min_bn, float(np.linalg.eigvalsh(Hy)[0]) / stv_act)
            print("  [3C] Lemma 3 B_N (kb=%d, R_N=%.2f) at beta=%.2f: min_ev/st = %+.4f" % (kb, R_N, bj4, min_bn), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
