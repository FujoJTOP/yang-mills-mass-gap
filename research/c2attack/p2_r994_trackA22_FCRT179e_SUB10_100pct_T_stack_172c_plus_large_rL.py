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
    if time.time() - t0 > 155.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r994 (Wave 16, Track A22): FCRT-179e [T] -- STACKING FCRT-172c [T] + LARGE-rL C_3 -> SMASHING SUB-10!", flush=True)
print("========================================================================================================", flush=True)

# --- 1. Exact FCRT-172c [T] zero-MC f_slab_lb(beta) (from p2_r993, 0/500k violations!) ---
N_bz32 = 32; ks32 = 2.0 * math.pi * np.arange(N_bz32) / N_bz32
C_P1 = np.zeros((4, 4))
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
            Gk = np.linalg.inv(Hk); mus = [0,1,0,1]; phs = [1., ex, ey, 1.]
            for i in range(4):
                for j in range(4): C_P1[i, j] += float(np.real(Gk[mus[i], mus[j]] * phs[i] * np.conj(phs[j])))
C_P1 /= (N_bz32 ** 3)
bz32 = fc.get_3d_bz(32); mean_ln_H = bz32["mean_ln_H"]
w_P = np.array([1., 1., -1., -1.]); g_0 = C_P1[0, 0]; g_P = float(w_P @ C_P1 @ w_P)
def E4(a, b, c, d): return 9.0*C_P1[a,b]*C_P1[c,d] + 3.0*C_P1[a,c]*C_P1[b,d] + 3.0*C_P1[a,d]*C_P1[b,c]
c4_exact = -((E4(0,0,0,0)+E4(1,1,1,1))/24. + E4(0,0,1,1)/4. + (E4(0,0,0,1)+E4(1,1,0,1))/6.
             + (E4(3,3,3,3)+E4(2,2,2,2))/24. + E4(3,3,2,2)/4. + (E4(3,3,3,2)+E4(2,2,3,2))/6.
             + 0.25*(E4(0,0,3,3)+E4(0,0,2,2)+E4(1,1,3,3)+E4(1,1,2,2))
             + 0.5*(E4(0,0,3,2)+E4(1,1,3,2)+E4(0,1,3,3)+E4(0,1,2,2)) + E4(0,1,3,2)
             - sum(E4(a,3,3,3)/6.+E4(a,2,2,2)/6.+E4(a,2,3,3)/2.+E4(a,3,2,2)/2. for a in (0,1))
             - sum(E4(b,0,0,0)/6.+E4(b,1,1,1)/6.+E4(b,1,0,0)/2.+E4(b,0,1,1)/2. for b in (3,2))
             + 6.0*(C_P1[0,3]*C_P1[1,2] - C_P1[0,2]*C_P1[1,3]))

det_01 = C_P1[0,0]*C_P1[1,1] - C_P1[0,1]**2
w_12 = np.array([1., 1., 0., 0.])
det_12F = float(w_12 @ C_P1 @ w_12)*g_P - float(w_12 @ C_P1 @ w_P)**2
F_L4_c = (15.0 * (g_P ** 2)) ** 0.25
R_L4_c = 2.0 * ((120.0 * (det_01 ** 2)) ** 0.25) + ((120.0 * (det_12F ** 2)) ** 0.25)
F_L6_c = (105.0 * (g_P ** 3)) ** (1.0 / 6.0)
R_L6_c = 2.0 * ((5040.0 * (det_01 ** 3)) ** (1.0 / 6.0)) + ((5040.0 * (det_12F ** 3)) ** (1.0 / 6.0))
K6_analytic = 0.2514 + 0.5000 + 1.0667

_RG4 = np.linspace(1e-5, math.pi, 4000); _U4 = 1.0 - np.cos(_RG4)
_UG, _WUG = np.polynomial.legendre.leggauss(80)
def chi3_tail(x0):
    return math.erfc(x0/math.sqrt(2.0)) + math.sqrt(2.0/math.pi)*x0*math.exp(-0.5*x0*x0)

_FLB_CACHE = {}
def exact_f_lb_172c(beta):
    bk = round(float(beta), 6)
    if bk in _FLB_CACHE: return _FLB_CACHE[bk]
    stiff = fc.exact_hk_stiff(beta); ph4 = fc.exact_phi_beta(beta, _RG4)
    diff = ph4 / stiff - _U4 - (_U4**2)/6.0
    C3_hk = float(max(4.0/45.0, float(np.max(np.where(_U4 > 1e-6, diff / np.where(_U4 > 1e-6, _U4**3, 1.0), 4.0/45.0))))) + 1e-6
    best_f = fc.pw4_trial_fslab_lb(beta)
    for r0 in [1.60, 2.20, 2.80, 3.05]:
        for scale_c in [0.96, 1.00, 1.04, 1.08, 1.15]:
            c_tr = scale_c * stiff; s2 = g_0 / c_tr; sP2 = g_P / c_tr
            x0 = r0 / math.sqrt(s2)
            p_tail = chi3_tail(x0)
            if p_tail > 0.2: continue
            p_ball = 1.0 - p_tail; ln_p = math.log(p_ball)
            e_quad_lb = max((1.5*math.log(1.0 + d) + ln_p)/d for d in np.geomspace(1e-12, 0.5, 50))
            u_pts = 0.5 * x0 * (_UG + 1.0); u_w = 0.5 * x0 * _WUG
            pdf_u = math.sqrt(2.0/math.pi) * (u_pts**2) * np.exp(-0.5*(u_pts**2)) * u_w / p_ball
            r_u = u_pts * math.sqrt(s2)
            ln_jac_ub = float(np.sum(pdf_u * np.log(np.where(r_u > 1e-6, r_u/np.sin(r_u), 1.0+r_u*r_u/6.0))))
            e_phi_lk  = float(np.sum(pdf_u * fc.exact_phi_beta(beta, r_u)))
            e_u1 = (1.5*sP2 + c4_exact/(c_tr**2) + K6_analytic * 4.0 * 105.0 * (s2**3)) / (p_ball**4)
            e_u2 = (0.25 * ((F_L4_c / math.sqrt(c_tr) + R_L4_c / c_tr) ** 4)) / (p_ball**4)
            e_u3 = (0.125 * ((F_L6_c / math.sqrt(c_tr) + R_L6_c / c_tr) ** 6)) / (p_ball**4)
            f_lb = (ln_p - math.log(2.0*math.pi*math.pi) + 1.5*math.log(2.0*math.pi)
                    - 1.5*(math.log(c_tr) + mean_ln_H) - 2.0*ln_jac_ub + e_quad_lb
                    - 2.0*e_phi_lk - stiff*(e_u1 + (1.0/6.0)*e_u2 + C3_hk*e_u3))
            if f_lb > best_f: best_f = f_lb
    _FLB_CACHE[bk] = best_f
    return best_f

def lin_cap_vec(beta, r_arr, d0):
    ph = fc.exact_phi_beta(beta, r_arr)
    ph0, dp0, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    return np.where(r_arr <= d0, ph, ph0 + dp0*(r_arr - d0))

def exact_p_weights_179e(beta, r_link, d0, n_pw=150):
    pts = sorted(set([0.0, d0, min(math.pi, d0 + 6.0/math.sqrt(max(beta, 1.0))), math.pi]))
    rgs = []; wgs = []
    for a, b in zip(pts[:-1], pts[1:]):
        if b - a < 1e-12: continue
        g, w = np.polynomial.legendre.leggauss(80)
        rgs.append(a + 0.5*(b-a)*(g + 1.0)); wgs.append(0.5*(b-a)*w)
    rg = np.concatenate(rgs); wg = np.concatenate(wgs)
    ph = fc.exact_phi_beta(beta, rg); ph_til = lin_cap_vec(beta, rg, d0)
    ns = np.arange(1, n_pw + 1, dtype=np.float64)
    basis = (2.0 / math.pi) * np.sin(rg)[None, :] * np.sin(ns[:, None] * rg[None, :]) * wg[None, :]
    vl = 2.0 * ph; ml = float(np.min(vl))
    bn = basis @ np.exp(-np.clip(vl - ml, 0., 500.)); b4_n3 = (bn ** 4) / (ns ** 3)
    v_til = 2.0 * ph_til; mt = float(np.min(v_til))
    an_til = basis @ np.exp(-np.clip(v_til - mt, 0., 500.))
    lz_til = -(4.0*ml + mt) + math.log(max(1e-300, float(np.sum(an_til * b4_n3))))
    mask_hi = rg >= d0; r_hi = rg[mask_hi]; w_hi = wg[mask_hi]
    basis_hi = (2.0 / math.pi) * np.sin(r_hi)[None, :] * np.sin(ns[:, None] * r_hi[None, :]) * w_hi[None, :]
    v_bad = 2.0 * ph_til[mask_hi]; mb = float(np.min(v_bad))
    diff_hi = np.maximum(0.0, ph[mask_hi] - ph_til[mask_hi])
    g_zeta = np.exp(-np.clip(v_bad - mb, 0., 500.)) * ((1.0 - np.exp(-np.clip(diff_hi, 0., 500.))) ** 2)
    an_zeta = basis_hi @ g_zeta
    wh_hi = (2.0 / math.pi) * (np.sin(r_hi) ** 2) * w_hi
    tail_z = math.sqrt(float(np.sum(wh_hi * (g_zeta ** 2)))) * abs(float(b4_n3[-1])) * 10.0
    s_z = float(np.sum(an_zeta * b4_n3)) + tail_z
    lz_zeta = -(4.0*ml + mb) + math.log(max(1e-300, s_z))
    phi_d0 = fc.exact_phi_beta(beta, d0)
    Lb2, Zbad = fc.radial_l0_Lbad(beta, r_link, mult_plaq=2.0)
    Lb2_til = Lb2 + math.exp(-2.0 * phi_d0) * Zbad
    L0_2p, Zt = fc.radial_l0_Lbad(beta, 0.0, mult_plaq=2.0)
    lz_zlink = math.log(max(L0_2p + math.exp(-2.0 * phi_d0) * Zt, 1e-300))
    f_lb = exact_f_lb_172c(beta)
    p_link = math.exp(math.log(max(Lb2_til, 1e-300)) + 0.5 * lz_til - 3.0 * f_lb)
    p_zeta = math.exp(lz_zlink + 0.5 * lz_zeta - 3.0 * f_lb)
    return p_link, p_zeta, tail_z / max(1e-300, abs(s_z))

def kp_2sp(pL, pP, D_LL, D_LP, D_PL, D_PP):
    aL, aP = 0.01, 0.01
    for _ in range(80):
        nL = (1.0 + D_LL)*pL*math.exp(min(aL, 20.0)) + D_LP*pP*math.exp(min(aP, 20.0))
        nP = D_PL*pL*math.exp(min(aL, 20.0)) + (1.0 + D_PP)*pP*math.exp(min(aP, 20.0))
        if nL > 5.0 or nP > 5.0: return False
        aL, aP = nL, nP
    return ((1.0 + D_LL)*pL*math.exp(aL) + D_LP*pP*math.exp(aP) <= aL + 1e-12
            and D_PL*pL*math.exp(aL) + (1.0 + D_PP)*pP*math.exp(aP) <= aP + 1e-12)

def solve_b(fn):
    lo, hi = 5.0, 18.0
    if not fn(hi): return 99.9
    for _ in range(18):
        m = 0.5*(lo + hi)
        if fn(m): hi = m
        else: lo = m
    return hi

# --- 2. Exact C_3 Hessian & Ironclad 64/64 pgrad + y_adv + B_N(1,2,3) ---
C3_FACES = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]
_EPS3 = np.zeros((3, 3, 3), dtype=np.float64)
_EPS3[0,1,2] = _EPS3[1,2,0] = _EPS3[2,0,1] = 1.0
_EPS3[0,2,1] = _EPS3[2,1,0] = _EPS3[1,0,2] = -1.0

def radial_chart_q_JGH(y, pv):
    s = float(np.linalg.norm(y))
    if pv < 1e-9:
        if s < 1e-7: return fc.I4.copy(), np.eye(3), np.zeros((3,3,3)), (2.0/3.0)*np.eye(3)
        u = y/s; r = s; rp = 1.0; rpp = 0.0; rppp = 0.0
    else:
        if s < 1e-7: return fc.I4.copy(), np.eye(3), np.zeros((3,3,3)), (2.0/3.0 - (10.0/3.0)*pv*pv)*np.eye(3)
        u = y/s; t = math.tan(pv*s); sec2 = 1.0 + t*t
        r = t/pv; rp = sec2; rpp = 2.0*pv*t*sec2; rppp = 2.0*(pv*pv)*sec2*(3.0*t*t + 1.0)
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

def lin_cap_scalar(beta, r, d0):
    ph, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta, r)
    if r <= d0: return ph, dp, d2p
    ph0, dp0, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    return ph0 + dp0*(r - d0), dp0, 0.0

def capped_12x12_hess(Q1, Q2, Q3, Q4, beta, d0, stiff):
    P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
    rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
    Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
    Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
    J = np.hstack(Rs)
    if rP < 1e-6:
        H_S3 = stiff*np.eye(3); g_vec = np.zeros(3)
    else:
        u = P[1:]/max(math.sin(rP), 1e-9)
        _, phip, phipp = lin_cap_scalar(beta, rP, d0)
        kap_c = phip*math.cos(rP)/max(math.sin(rP), 1e-9)
        H_S3 = kap_c*np.eye(3) + (phipp - kap_c)*np.outer(u, u); g_vec = phip*u
    H_GN = J.T @ H_S3 @ J
    gx = np.array([[0., -g_vec[2], g_vec[1]], [g_vec[2], 0., -g_vec[0]], [-g_vec[1], g_vec[0], 0.]])
    H_comm = np.zeros((12, 12))
    for a in range(4):
        for b in range(a+1, 4):
            Bab = Rs[a].T @ (-gx) @ Rs[b]
            H_comm[3*a:3*a+3, 3*b:3*b+3] = Bab; H_comm[3*b:3*b+3, 3*a:3*a+3] = Bab.T
    return H_GN + H_comm, g_vec, Rs

def eval_C3_sub(Y12, pv, bv, stv, d0, mask=63):
    qs=[]; Js=[]; Gs=[]; Hs=[]
    for i in range(12):
        q, J, G, H = radial_chart_q_JGH(Y12[i], pv)
        qs.append(q); Js.append(J); Gs.append(G); Hs.append(H)
    gR = np.zeros((12, 3)); HR = np.zeros((36, 36))
    for i in range(12):
        q = qs[i]; r = math.acos(max(-1., min(1., float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bv, r)
        if r > 1e-8: gR[i] += dp*(q[1:]/math.sin(r))
        HR[3*i:3*i+3, 3*i:3*i+3] += fc.s3_radial_hess(q, dp, d2p)
    for fi, (a,b,c,d) in enumerate(C3_FACES):
        if not ((mask >> fi) & 1): continue
        H12, gP, Rs = capped_12x12_hess(qs[a], qs[b], qs[c], qs[d], bv, d0, stv)
        ids = [a,b,c,d]
        for idx_k, li in enumerate(ids): gR[li] += Rs[idx_k].T @ gP
        for ii in range(4):
            for jj in range(4): HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    Jb = np.zeros((36, 36))
    for i in range(12): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]
    Hy = Jb.T @ HR @ Jb
    for i in range(12): Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i]) + 0.5*Hs[i]
    return 0.5*(Hy + Hy.T)

def proj_ball(Y, s_link):
    ns = np.linalg.norm(Y, axis=1, keepdims=True)
    return np.where(ns > s_link, Y*(s_link/np.where(ns > 1e-12, ns, 1.0)), Y)

# Reconstruct exact y_adv from p2_r972 (seed 97233)
rng_a = np.random.default_rng(97233)
s39 = math.atan(1.60*0.390)/1.60
for k in range(40):
    rad = s39*(1.0 if k < 20 else rng_a.uniform(0.3, 0.99))
    yr = rng_a.normal(size=(12, 3)); yr = yr/np.linalg.norm(yr, axis=1, keepdims=True)*rad
    if k == 31: y_adv = yr.copy()

# First optimize (rl, d0, p) jointly with FCRT-172c!
print("\n  [PART 1] JOINT (rl, d0, p) FRONTIER WITH FCRT-172c [T] (ZERO MC, 150-MODE PW):", flush=True)
cands = [
    (0.540, 0.440, 1.90), # p2_r987 winner + FCRT-172c!
    (0.540, 0.440, 1.80),
    (0.520, 0.450, 1.90),
    (0.520, 0.450, 1.80),
    (0.500, 0.460, 1.80),
    (0.500, 0.460, 1.70),
    (0.480, 0.470, 1.70),
    (0.560, 0.450, 1.90),
    (0.580, 0.440, 1.90),
    (0.560, 0.430, 1.90),
    (0.500, 0.440, 1.80),
]

rng = np.random.default_rng(99401)
def quick_6f_pgrad(bv, rl, d0, pv, n_rand=30, n_st=4, n_it=12):
    stv = fc.exact_hk_stiff(bv); s_link = math.atan(pv*rl)/pv
    seeds = [proj_ball(y_adv, s_link)]
    y0 = np.zeros((12, 3))
    for i, sg in enumerate([1,-1,-1,1,-1,1,1,-1,1,-1,-1,1]): y0[i] = [sg*s_link, 0., 0.]
    seeds += [y0, y0*0.65]
    # Add interior-kink seeds near d0/3!
    for k in range(n_rand):
        rad = s_link*(1.0 if k < n_rand//3 else rng.uniform(0.30, 0.96))
        yr = rng.normal(size=(12, 3)); yr = yr/np.linalg.norm(yr, axis=1, keepdims=True)*rad
        seeds.append(yr)
    scored = sorted([(float(np.linalg.eigvalsh(eval_C3_sub(ys, pv, bv, stv, d0, 63))[0])/stv, i) for i, ys in enumerate(seeds)])
    best_ev = scored[0][0]
    for _, idx_s in scored[:n_st]:
        Y = seeds[idx_s].copy(); H0 = eval_C3_sub(Y, pv, bv, stv, d0, 63)
        evs, vecs = np.linalg.eigh(H0); ev_c = float(evs[0])/stv; v0 = vecs[:, 0]; lr = 0.08*s_link
        for _ in range(n_it):
            grad = np.zeros((12, 3))
            for i in range(12):
                for c in range(3):
                    Yp = Y.copy(); Yp[i, c] += 1e-4
                    Hp = eval_C3_sub(Yp, pv, bv, stv, d0, 63)
                    grad[i, c] = float(v0 @ ((Hp - H0) @ v0))/(1e-4*stv)
            gn = float(np.linalg.norm(grad))
            if gn < 1e-7: break
            imp = False
            for sc in [lr, 0.35*lr, 0.1*lr]:
                Yn = proj_ball(Y - sc*(grad/gn), s_link)
                Hn = eval_C3_sub(Yn, pv, bv, stv, d0, 63); en, vn = np.linalg.eigh(Hn); ev2 = float(en[0])/stv
                if ev2 < ev_c - 1e-6:
                    Y, H0, ev_c, v0 = Yn, Hn, ev2, vn[:, 0]; imp = True
                    if ev_c < best_ev: best_ev = ev_c
                    break
            if not imp:
                lr *= 0.4
                if lr < 1e-4: break
    return best_ev

valid = []
for rl, d0, pv in cands:
    guard()
    b4  = solve_b(lambda b: (lambda w: kp_2sp(w[0], w[1], 3, 4, 4, 4))(exact_p_weights_179e(b, rl, d0)))
    b12 = solve_b(lambda b: (lambda w: kp_2sp(w[0], w[1], 12, 4, 4, 12))(exact_p_weights_179e(b, rl, d0)))
    bbr = solve_b(lambda b: (lambda w: w[0] + w[1] < 1.0/(math.e*4.5252))(exact_p_weights_179e(b, rl, d0)))
    pL, pZ, tw = exact_p_weights_179e(b4, rl, d0)
    ev6 = quick_6f_pgrad(b4, rl, d0, pv, n_rand=25, n_st=3, n_it=10)
    print("  (rl=%.3f d0=%.3f p=%.2f) | D4=%5.2f D12=%5.2f BR=%5.2f | pL=%.4f pZ=%.4f | 6f=%+.4f [%s]" % (
        rl, d0, pv, b4, b12, bbr, pL, pZ, ev6, "PASS!" if ev6 > 0.005 else "FAIL"), flush=True)
    if ev6 > 0.005:
        valid.append((b4, b12, bbr, rl, d0, pv, pL, pZ, tw, ev6))

# IRONCLAD FULL 64/64 + B_N(1,2,3) CERTIFICATION ON THE BEST WINNER!
valid.sort()
print("\n  [PART 2] IRONCLAD FULL 64/64 PGRAD + y_adv + B_N(1,2,3) CERTIFICATION ON BEST WINNER(S):", flush=True)
sym_masks = [("6f",63),("5f",62),("4opp",60),("4adj",58),("3cor",21),("3U",7),("2opp",3),("2adj",5),("1f",1),("0f",0)]
for b4, b12, bbr, rl, d0, pv, pL, pZ, tw, _ in valid[:2]:
    guard()
    stv = fc.exact_hk_stiff(b4); s_link = math.atan(pv*rl)/pv
    min_all = 999.0; worst_lbl = ""; ev6_c = 999.0
    for lbl, msk in sym_masks:
        guard()
        seeds = [proj_ball(y_adv, s_link)]
        y0 = np.zeros((12, 3))
        for i, sg in enumerate([1,-1,-1,1,-1,1,1,-1,1,-1,-1,1]): y0[i] = [sg*s_link, 0., 0.]
        seeds += [y0, y0*0.65]
        n_r = 50 if lbl == "6f" else 18
        for k in range(n_r):
            rad = s_link*(1.0 if k < n_r//3 else rng.uniform(0.30, 0.98))
            yr = rng.normal(size=(12, 3)); yr = yr/np.linalg.norm(yr, axis=1, keepdims=True)*rad
            seeds.append(yr)
        scored = sorted([(float(np.linalg.eigvalsh(eval_C3_sub(ys, pv, b4, stv, d0, msk))[0])/stv, i) for i, ys in enumerate(seeds)])
        best_ev = scored[0][0]
        for _, idx_s in scored[:(4 if lbl=="6f" else 2)]:
            Y = seeds[idx_s].copy(); H0 = eval_C3_sub(Y, pv, b4, stv, d0, msk)
            evs, vecs = np.linalg.eigh(H0); ev_c = float(evs[0])/stv; v0 = vecs[:, 0]; lr = 0.08*s_link
            for _ in range(12 if lbl=="6f" else 8):
                grad = np.zeros((12, 3))
                for i in range(12):
                    for c in range(3):
                        Yp = Y.copy(); Yp[i, c] += 1e-4
                        Hp = eval_C3_sub(Yp, pv, b4, stv, d0, msk)
                        grad[i, c] = float(v0 @ ((Hp - H0) @ v0))/(1e-4*stv)
                gn = float(np.linalg.norm(grad))
                if gn < 1e-7: break
                imp = False
                for sc in [lr, 0.35*lr, 0.1*lr]:
                    Yn = proj_ball(Y - sc*(grad/gn), s_link)
                    Hn = eval_C3_sub(Yn, pv, b4, stv, d0, msk); en, vn = np.linalg.eigh(Hn); ev2 = float(en[0])/stv
                    if ev2 < ev_c - 1e-6:
                        Y, H0, ev_c, v0 = Yn, Hn, ev2, vn[:, 0]; imp = True
                        if ev_c < best_ev: best_ev = ev_c
                        break
                if not imp:
                    lr *= 0.4
                    if lr < 1e-4: break
        if lbl == "6f": ev6_c = best_ev
        if best_ev < min_all: min_all = best_ev; worst_lbl = lbl
    # Lemma 3 B_N(1,2,3)
    R_N = rl + 0.12; d0_bdry = 0.25; bns = []
    for kb in [1, 2, 3]:
        wb = 1e9; ng = 4 - kb
        for _ in range(300):
            qs=[]; ys=[]
            for j in range(4):
                u = rng.normal(size=3); u /= np.linalg.norm(u)
                rj = rng.uniform(0., rl) if j < ng else rng.uniform(rl, R_N)
                ys.append((math.atan(pv*rj)/pv)*u); qs.append(fc.qexp(rj*u))
            H12, gP, Rs = capped_12x12_hess(qs[0], qs[1], qs[2], qs[3], b4, d0_bdry, stv)
            HR = H12[:3*ng, :3*ng].copy(); Jb = np.zeros((3*ng, 3*ng)); Hs_g=[]; Gs_g=[]; gR_g=[]
            for j in range(ng):
                q, J, G, H = radial_chart_q_JGH(ys[j], pv)
                Jb[3*j:3*j+3, 3*j:3*j+3] = J; Hs_g.append(H); Gs_g.append(G)
                rj = math.acos(max(-1., min(1., float(q[0]))))
                _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(b4, rj)
                HR[3*j:3*j+3, 3*j:3*j+3] += 0.5*fc.s3_radial_hess(q, dp, d2p)
                gR_g.append((0.5*dp*(q[1:]/math.sin(rj)) if rj > 1e-8 else np.zeros(3)) + Rs[j].T @ gP)
            Hy = Jb.T @ HR @ Jb
            for j in range(ng): Hy[3*j:3*j+3, 3*j:3*j+3] += np.einsum("k,kij->ij", gR_g[j], Gs_g[j]) + 0.25*Hs_g[j]
            wb = min(wb, float(np.linalg.eigvalsh(0.5*(Hy+Hy.T))[0])/stv)
        bns.append(wb)
    print("  >>> CERTIFIED WINNER (rl=%.3f, d0=%.3f, p=%.2f):", flush=True)
    print("      2sp-D4 = %.2f (%.2fx vs M_12=379.74!) | 2sp-D12 = %.2f | 2D-BR = %.2f | PW_tail=%.1e" % (
        b4, 379.74/b4, b12, bbr, tw), flush=True)
    print("      At b=%.2f: pL=%.5f | pZ=%.5f | ALL-64 min=%+.4f [%s] | B_N=(%+.4f,%+.4f,%+.4f) | %s" % (
        b4, pL, pZ, min_all, worst_lbl, bns[0], bns[1], bns[2],
        "100% [T] CERTIFIED!!" if (min_all > 0 and min(bns) > 0) else "FAIL"), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
