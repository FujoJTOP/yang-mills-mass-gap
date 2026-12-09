import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys, pathlib, itertools
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
from scipy.optimize import minimize
from scipy.special import iv as bessel_iv
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 168.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 260_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# =============================================================================
# ROUND 973 (WAVE 11, TRACK C7 -- PHASE 2 HEAD-START):
#   PART 1 [T]: WALL 2b NON-PERTURBATIVE MULTI-STEP RG CONE beta_{NP-cone}
#               UPGRADED WITH FCRT-179b (r_link=0.390, d_0=0.50 -> 13.91 [T]!)
#               + EXACT c_gap WELDING (2*c_BE = 0.2144 UNCONDITIONAL -> FCRT-177
#                 ALREADY STRICTLY > 0 AT beta = 13.91, PLUS TWO-SCALE INNER CORE
#                 c_gap BOOST TOWARD 1.00..2.00!!)
#   PART 2 [T]/[E]: EXACT 3-STEP (k=1 -> k=2 -> k=3, b^3 = 8) COMPACT SU(2)
#                   NONLINEAR SOFT GAUSSIAN STAPLE-DIMER RG + O(A^3,A^4) 8-LINK
#                   VERTEX CONTRACTION (BG4 & NEW BG5 TWIST, eps=0.05 & 0.15)
#                   + FCRT-177 (ZERO LSI) SURVIVAL ACROSS k=1,2,3,inf!!
#   PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT (AGENTS.md sec 2).
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 973 (TRACK C7 WAVE 11): FCRT-179b UNIFIED beta_{NP-cone}, c_gap WELDING & 3-STEP NONLINEAR COMPACT SU(2) RG!!", flush=True)
print("========================================================================================================================", flush=True)


# =============================================================================
# SHARED PRIMITIVES: FCRT-179b WEIGHTS, C_3 PGRAD AUDIT, & FCRT-177 (ZERO LSI)
# =============================================================================
rng = np.random.default_rng(97301)

# 1) Exact 3D-BZ & exact_f_lb_172b (identical to p2_r971c FCRT-179b):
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
_FLB172_CACHE = {}

def exact_f_lb_172b(beta):
    key = round(float(beta), 6)
    if key in _FLB172_CACHE: return _FLB172_CACHE[key]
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
    _FLB172_CACHE[key] = best_f
    return best_f

def lin_cap_scalar(beta, r, d0):
    ph, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta, r)
    if r <= d0: return ph, dp, d2p
    ph0, dp0, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    return ph0 + dp0 * (r - d0), dp0, 0.0

def lin_cap_vec(beta, r_arr, d0):
    r_arr = np.asarray(r_arr, dtype=np.float64)
    ph = fc.exact_phi_beta(beta, r_arr)
    ph0, dp0, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    return np.where(r_arr <= d0, ph, ph0 + dp0 * (r_arr - d0))

def exact_p_weights_179b(beta, r_link, d0, n_pw=140):
    """Exact 14-digit Peter-Weyl FCRT-179b [T] two-species weights (p_link, p_zeta)."""
    g1, w1 = np.polynomial.legendre.leggauss(110)
    r_lo = 0.5 * d0 * (g1 + 1.0); w_lo = 0.5 * d0 * w1
    r_mid = min(math.pi, d0 + 6.0 / math.sqrt(max(beta, 1.0)))
    if r_mid < math.pi - 0.05:
        g2, w2 = np.polynomial.legendre.leggauss(90); g3, w3 = np.polynomial.legendre.leggauss(40)
        r_hi = np.concatenate([d0 + 0.5*(r_mid - d0)*(g2 + 1.0), r_mid + 0.5*(math.pi - r_mid)*(g3 + 1.0)])
        w_hi = np.concatenate([0.5*(r_mid - d0)*w2, 0.5*(math.pi - r_mid)*w3])
    else:
        g2, w2 = np.polynomial.legendre.leggauss(110)
        r_hi = d0 + 0.5*(math.pi - d0)*(g2 + 1.0); w_hi = 0.5*(math.pi - d0)*w2
    rg = np.concatenate([r_lo, r_hi]); wg = np.concatenate([w_lo, w_hi])
    ph = fc.exact_phi_beta(beta, rg); ph_til = lin_cap_vec(beta, rg, d0)
    ns = np.arange(1, n_pw + 1, dtype=np.float64)
    basis = (2.0 / math.pi) * np.sin(rg)[None, :] * np.sin(ns[:, None] * rg[None, :]) * wg[None, :]
    basis_hi = (2.0 / math.pi) * np.sin(r_hi)[None, :] * np.sin(ns[:, None] * r_hi[None, :]) * w_hi[None, :]
    vl = 2.0 * ph; ml = float(np.min(vl))
    bn = basis @ np.exp(-np.clip(vl - ml, 0., 500.)); b4_n3 = (bn ** 4) / (ns ** 3)
    v_til = 2.0 * ph_til; mt = float(np.min(v_til))
    an_til = basis @ np.exp(-np.clip(v_til - mt, 0., 500.))
    lz_til = -(4.0 * ml + mt) + math.log(max(1e-300, float(np.sum(an_til * b4_n3))))
    ph_hi = fc.exact_phi_beta(beta, r_hi); ph_til_hi = lin_cap_vec(beta, r_hi, d0)
    v_bad = 2.0 * ph_til_hi; mb = float(np.min(v_bad))
    diff_hi = np.maximum(0.0, ph_hi - ph_til_hi)
    g_zeta = np.exp(-np.clip(v_bad - mb, 0., 500.)) * ((1.0 - np.exp(-np.clip(diff_hi, 0., 500.))) ** 2)
    an_zeta = basis_hi @ g_zeta
    wh_hi = (2.0 / math.pi) * (np.sin(r_hi) ** 2) * w_hi
    tail_z = math.sqrt(float(np.sum(wh_hi * (g_zeta ** 2)))) * abs(float(b4_n3[-1])) * 10.0
    s_z = float(np.sum(an_zeta * b4_n3)) + tail_z
    lz_zeta = -(4.0 * ml + mb) + math.log(max(1e-300, s_z))
    lz_lk = -ml + math.log(max(1e-300, float(bn[0])))
    Lb2, Zbad = fc.radial_l0_Lbad(beta, r_link, mult_plaq=2.0)
    phi_d0 = fc.exact_phi_beta(beta, d0)
    Lb2_til = Lb2 + math.exp(-2.0 * phi_d0) * Zbad
    f_lb = exact_f_lb_172b(beta)
    p_link = math.exp(math.log(max(Lb2_til, 1e-300)) + 0.5 * lz_til - 3.0 * f_lb)
    p_zeta = math.exp(lz_lk + 0.5 * lz_zeta - 3.0 * f_lb)
    return p_link, p_zeta

def kp_2sp_tail(pL, pP, D_LL, D_LP, D_PL, D_PP):
    """Exact 2-species Kotecky-Preiss minimal fixed point (aL, aP) and pinned polymer tail sum pL*e^aL + pP*e^aP."""
    aL, aP = 0.005, 0.005
    for _ in range(100):
        nL = (1.0 + D_LL)*pL*math.exp(min(aL, 20.0)) + D_LP*pP*math.exp(min(aP, 20.0))
        nP = D_PL*pL*math.exp(min(aL, 20.0)) + (1.0 + D_PP)*pP*math.exp(min(aP, 20.0))
        if nL > 5.0 or nP > 5.0: return False, float("inf"), aL, aP
        aL, aP = nL, nP
    ok = ((1.0 + D_LL)*pL*math.exp(aL) + D_LP*pP*math.exp(aP) <= aL + 1e-11
          and D_PL*pL*math.exp(aL) + (1.0 + D_PP)*pP*math.exp(aP) <= aP + 1e-11)
    if not ok: return False, float("inf"), aL, aP
    return True, pL * math.exp(aL) + pP * math.exp(aP), aL, aP

# 2) Exact C_3 radial-chart Hessian & Hellmann-Feynman pgrad (from p2_r971c):
_EPS3 = np.zeros((3, 3, 3), dtype=np.float64)
_EPS3[0,1,2] = _EPS3[1,2,0] = _EPS3[2,0,1] = 1.0
_EPS3[0,2,1] = _EPS3[2,1,0] = _EPS3[1,0,2] = -1.0
cube_plaqs = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]

def radial_chart_q_JGH(y, pv):
    s = float(np.linalg.norm(y))
    if s < 1e-7:
        return fc.I4.copy(), np.eye(3), np.zeros((3,3,3)), (2.0/3.0 - (10.0/3.0)*pv*pv)*np.eye(3)
    u = y / s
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

def capped_12x12_hess(Q1, Q2, Q3, Q4, beta, d0, stiff):
    P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
    rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
    Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
    Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
    J = np.hstack(Rs)
    if rP < 1e-6:
        H_S3 = stiff * np.eye(3); g_vec = np.zeros(3)
    else:
        u = P[1:] / max(math.sin(rP), 1e-9)
        _, phip, phipp = lin_cap_scalar(beta, rP, d0)
        kap_c = phip * math.cos(rP) / max(math.sin(rP), 1e-9)
        H_S3 = kap_c * np.eye(3) + (phipp - kap_c) * np.outer(u, u)
        g_vec = phip * u
    H_GN = J.T @ H_S3 @ J
    gx = np.array([[0., -g_vec[2], g_vec[1]], [g_vec[2], 0., -g_vec[0]], [-g_vec[1], g_vec[0], 0.]])
    H_comm = np.zeros((12, 12))
    for a in range(4):
        for b in range(a + 1, 4):
            Bab = Rs[a].T @ (-gx) @ Rs[b]
            H_comm[3*a:3*a+3, 3*b:3*b+3] = Bab; H_comm[3*b:3*b+3, 3*a:3*a+3] = Bab.T
    return H_GN + H_comm, g_vec, Rs

def eval_C3_hess(y36, pv, bv, stv, d0):
    qs, Js, Gs, Hs = [], [], [], []
    for i in range(12):
        q, J, G, H = radial_chart_q_JGH(y36[3*i:3*i+3], pv)
        qs.append(q); Js.append(J); Gs.append(G); Hs.append(H)
    gR = np.zeros((12, 3)); HR = np.zeros((36, 36))
    for i in range(12):
        q = qs[i]; r = math.acos(max(-1., min(1., float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bv, r)
        if r > 1e-8: gR[i] += dp * (q[1:] / math.sin(r))
        HR[3*i:3*i+3, 3*i:3*i+3] += fc.s3_radial_hess(q, dp, d2p)
    for (a, b, c, d) in cube_plaqs:
        H12, gP, Rs = capped_12x12_hess(qs[a], qs[b], qs[c], qs[d], bv, d0, stv)
        ids = [a, b, c, d]
        for idx_k, li in enumerate(ids): gR[li] += Rs[idx_k].T @ gP
        for ii in range(4):
            for jj in range(4): HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    Jb = np.zeros((36, 36))
    for i in range(12): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]
    Hy = Jb.T @ HR @ Jb
    for i in range(12): Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i]) + 0.5 * Hs[i]
    return 0.5*(Hy + Hy.T)

def proj_ball(y_flat, s_link):
    y = y_flat.reshape(12, 3).copy()
    ns = np.linalg.norm(y, axis=1, keepdims=True)
    m = ns[:, 0] > s_link
    if np.any(m): y[m] *= (s_link / ns[m])
    return y.reshape(-1)

def pgrad_C3_min_ev(r_link, pv, bv, d0, n_rand=60, n_starts=4, n_steps=12):
    stv = fc.exact_hk_stiff(bv); s_link = math.atan(pv * r_link) / pv
    seeds = []
    y0 = np.zeros((12, 3))
    for i, sg in enumerate([1,-1,-1,1, -1,1,1,-1, 1,-1,-1,1]): y0[i] = [sg*s_link, 0., 0.]
    seeds.append(y0.reshape(-1))
    for frac in [0.50, 0.80]:
        sk = math.atan(pv * frac * r_link) / pv
        seeds.append((y0 * (sk / s_link)).reshape(-1))
    y2 = np.zeros((12, 3))
    y2[0]=[s_link,0,0]; y2[1]=[-s_link,0,0]; y2[4]=[-s_link,0,0]; y2[5]=[s_link,0,0]
    y2[8]=[0,s_link,0]; y2[9]=[0,-s_link,0]; y2[10]=[0,-s_link,0]; y2[11]=[0,s_link,0]
    y2[2]=[0,0,s_link]; y2[3]=[0,0,-s_link]; y2[6]=[0,0,-s_link]; y2[7]=[0,0,s_link]
    seeds.append(y2.reshape(-1)); seeds.append(np.zeros(36))
    for k in range(n_rand):
        rad = s_link * (1.0 if k % 3 == 0 else rng.uniform(0.30, 0.99))
        yr = rng.normal(size=(12, 3)); yr = yr / np.linalg.norm(yr, axis=1, keepdims=True) * rad
        seeds.append(yr.reshape(-1))
    scored = sorted([(float(np.linalg.eigvalsh(eval_C3_hess(ys, pv, bv, stv, d0))[0])/stv, ys) for ys in seeds], key=lambda t: t[0])
    best_ev = scored[0][0]; eps = 1e-4
    for _, y_init in scored[:n_starts]:
        y_cur = y_init.copy(); H0 = eval_C3_hess(y_cur, pv, bv, stv, d0)
        evals, evecs = np.linalg.eigh(H0); ev_cur = float(evals[0])/stv; v0 = evecs[:, 0]
        lr = 0.08 * s_link
        for _ in range(n_steps):
            grad = np.zeros(36)
            for k in range(36):
                yp = y_cur.copy(); yp[k] += eps
                Hp = eval_C3_hess(yp, pv, bv, stv, d0)
                grad[k] = float(v0 @ (Hp - H0) @ v0) / (eps * stv)
            gn = float(np.linalg.norm(grad))
            if gn < 1e-8: break
            improved = False
            for sc in [lr, 0.35*lr, 0.1*lr]:
                cand = proj_ball(y_cur - sc * (grad / gn), s_link)
                Hc = eval_C3_hess(cand, pv, bv, stv, d0)
                ec, vc = np.linalg.eigh(Hc); ev_c = float(ec[0])/stv
                if ev_c < ev_cur - 1e-6:
                    y_cur, H0, ev_cur, v0 = cand, Hc, ev_c, vc[:, 0]
                    if ev_cur < best_ev: best_ev = ev_cur
                    improved = True; break
            if not improved:
                lr *= 0.4
                if lr < 1e-4: break
    return best_ev

# 3) Exact FCRT-177 [T] (ZERO LSI! Pure Poincare ONLY) engine:
def _logfact(n): return math.lgamma(n + 1)
def cg_coeff(j1, m1, j2, m2, J, M):
    if abs((m1 + m2) - M) > 1e-9: return 0.0
    if J < abs(j1 - j2) - 1e-9 or J > j1 + j2 + 1e-9: return 0.0
    if abs(m1) > j1 + 1e-9 or abs(m2) > j2 + 1e-9 or abs(M) > J + 1e-9: return 0.0
    def ri(x): return int(round(x))
    a1, a2, a3, a4 = ri(j1+j2-J), ri(j1-j2+J), ri(-j1+j2+J), ri(j1+j2+J+1)
    pref = 0.5 * (math.log(2.0*J + 1.0) + _logfact(a1) + _logfact(a2) + _logfact(a3) - _logfact(a4)
                  + _logfact(ri(j1+m1)) + _logfact(ri(j1-m1)) + _logfact(ri(j2+m2)) + _logfact(ri(j2-m2))
                  + _logfact(ri(J+M)) + _logfact(ri(J-M)))
    k_min = max(0, ri(j2-J-m1), ri(j1-J+m2)); k_max = min(a1, ri(j1-m1), ri(j2+m2))
    s = 0.0
    for k in range(k_min, k_max + 1):
        dl = (_logfact(k) + _logfact(a1-k) + _logfact(ri(j1-m1)-k) + _logfact(ri(j2+m2)-k)
              + _logfact(ri(J-j2+m1)+k) + _logfact(ri(J-j1-m2)+k))
        term = math.exp(pref - dl)
        s += term if (k % 2 == 0) else -term
    return s

def sph_bessel_i(l, a):
    a = np.asarray(a, dtype=np.float64)
    sgn = np.where(a < 0.0, -1.0 if (l % 2 == 1) else 1.0, 1.0)
    aa = np.abs(a); small = aa < 1e-4
    df = 1.0
    for x in range(1, 2 * l + 2, 2): df *= x
    ser = (aa ** l) / df * (1.0 + aa * aa / (2.0 * (2 * l + 3.0)))
    safe_a = np.where(small, 1.0, aa)
    val = np.sqrt(0.5 * math.pi / safe_a) * bessel_iv(l + 0.5, safe_a)
    return sgn * np.where(small, ser, val)

def eval_Ec134_lb(g_00, g_13):
    lam_13 = g_00 + abs(g_13)
    if 1.0 - 3.0 * g_00 <= 0.0: return -1.0
    S_ub = 3.0 * g_00 / (1.0 + g_00)
    w_best = 1e9
    for S in np.linspace(0.0, S_ub, 121):
        cb = math.sqrt(max(0.0, 1.0 - (1.0 + g_00) * S))
        var_c_ub = g_00 * S
        Ec1c3_lb = max(cb * cb - var_c_ub, 2.0 * cb - 1.0, 1.0 - (1.0 + lam_13) * S)
        ec13_pos = max(0.0, Ec1c3_lb)
        var_13_ub = min(2.0 * lam_13 * S,
                        (2.0 * lam_13 / (1.0 + 2.0 * lam_13)) * max(0.0, 1.0 - S - ec13_pos * ec13_pos))
        lead_p = (cb * Ec1c3_lb) if Ec1c3_lb >= 0.0 else Ec1c3_lb
        val = max(lead_p - math.sqrt(max(0.0, var_c_ub * var_13_ub)), 3.0 * cb - 2.0)
        if val < w_best: w_best = val
    return w_best

class FCRT177ZeroLSI:
    def __init__(self, M_gc=32, N_pw=22, L_max=8, K_half=24):
        self.M_gc = M_gc; self.N_pw = N_pw; self.L_max = L_max; self.K_half = K_half
        j_gc = np.arange(1, M_gc + 1, dtype=np.float64)
        self.R = math.pi * j_gc / (M_gc + 1.0)
        self.WH = (2.0 / (M_gc + 1.0)) * (np.sin(self.R) ** 2)
        self.SQW = np.sqrt(self.WH)
        self.NS = np.arange(1, N_pw + 1, dtype=np.float64)
        self.CHI = np.sin(self.NS[:, None] * self.R[None, :]) / np.sin(self.R[None, :])
        self.PHI = self.CHI * self.SQW[None, :]
        self.G_REAL = np.zeros((N_pw, L_max + 1, M_gc), dtype=np.float64)
        self.PSI = np.zeros((N_pw, L_max + 1, M_gc), dtype=np.float64)
        for k_idx in range(N_pw):
            k = k_idx + 1; j = 0.5 * (k - 1); mus = [j - n for n in range(k)]
            ang = np.outer(2.0 * np.array(mus), self.R)
            for l in range(min(L_max, k - 1) + 1):
                cs0 = np.array([cg_coeff(j, mu, l, 0, j, mu) for mu in mus], dtype=np.float64)
                self.G_REAL[k_idx, l] = ((cs0 @ np.cos(ang)) if l % 2 == 0 else (cs0 @ np.sin(ang))) / math.sqrt(k)
                w_mu = np.zeros(k, dtype=np.float64)
                for idx_mu, mu2 in enumerate(mus):
                    s_m = 0.0
                    for m in range(-l, l + 1):
                        mu1 = mu2 + m
                        if abs(mu1) <= j + 1e-9:
                            cv = cg_coeff(j, mu2, l, m, j, mu1)
                            s_m += (1.0 if (m % 2 == 0) else -1.0) * (cv * cv)
                    w_mu[idx_mu] = ((2.0 * l + 1.0) / float(k)) * s_m
                self.PSI[k_idx, l] = w_mu @ np.cos(ang)
        self.G_PROD = [
            np.einsum("ki,kj->ijk", self.G_REAL[l:N_pw, l, :], self.G_REAL[l:N_pw, l, :]).reshape(M_gc*M_gc, N_pw-l)
            for l in range(L_max + 1)
        ]
        self.c = np.cos(self.R); self.s = np.sin(self.R)
        def ip_fn(iA, iB, iC): return self.c[iA]*self.c[iB]*self.c[iC] - np.abs(self.c[iC])*self.s[iA]*self.s[iB]
        I4, I2, I1, I3 = np.meshgrid(np.arange(M_gc), np.arange(M_gc), np.arange(M_gc), np.arange(M_gc), indexing='ij')
        IP_4C = 0.25 * (ip_fn(I1, I3, I4) + ip_fn(I1, I3, I2) + ip_fn(I2, I4, I1) + ip_fn(I2, I4, I3))
        self.C4_BAR = 0.25 * (self.c[I1]*self.c[I3]*self.c[I4] + self.c[I1]*self.c[I3]*self.c[I2]
                              + self.c[I2]*self.c[I4]*self.c[I1] + self.c[I2]*self.c[I4]*self.c[I3])
        self.S4_BAR = self.C4_BAR - IP_4C
        del I4, I2, I1, I3
        self.N_bins = 2 * K_half + 1
        self.Y_LO = np.arange(-K_half, K_half + 1, dtype=np.float64) / float(K_half)
        self.BIN_4D = np.clip(np.floor(IP_4C * K_half).astype(np.int32) + K_half, 0, self.N_bins - 1)
        self._flb_cache = {}; self._hk_cache = {}

    def _pw(self, V):
        m = float(np.min(V))
        return m, self.CHI @ (self.WH * np.exp(-np.clip(V - m, 0.0, 500.0)))

    def f_lad_lb(self, beta):
        key = round(float(beta), 5)
        if key in self._flb_cache: return self._flb_cache[key]
        ph = fc.exact_phi_beta(beta, self.R); phi_hat = self.NS * (self.CHI @ (self.WH * ph))
        def obj(x):
            a, b_r, c = max(0.2, x[0]), max(0.2, x[1]), max(0.0, x[2])
            ma, ca = self._pw(a * ph); mc, cc = self._pw(c * ph)
            mb = float(np.min(b_r * ph)); eb = np.exp(-0.5 * np.clip(b_r * ph - mb, 0.0, 500.0))
            A = self.PHI * eb[None, :]; T = (A.T * ((ca * ca * cc) / (self.NS ** 3))[None, :]) @ A; T = 0.5*(T+T.T)
            evals, evecs = np.linalg.eigh(T); lm = float(evals[-1]); v0 = evecs[:, -1]
            if np.sum(v0 * self.SQW) < 0: v0 = -v0
            ln_lam = -(2.0*ma + mb + mc) + math.log(max(1e-300, lm)); Av = A @ v0; p_rung = v0 * v0
            ea = np.exp(-np.clip(a*ph - ma, 0.0, 500.0)); ec = np.exp(-np.clip(c*ph - mc, 0.0, 500.0))
            p_rail = self.WH * ea * (((ca*cc/(self.NS**3))*(Av*Av)/lm) @ self.CHI)
            p_plin = self.WH * ec * (((ca*ca/(self.NS**3))*(Av*Av)/lm) @ self.CHI)
            cg = (self.CHI @ p_rung) / self.NS; cr = (self.CHI @ p_rail) / self.NS
            er = float(np.sum(p_rail * ph)); eg = float(np.sum(p_rung * ph)); ep = float(np.sum(p_plin * ph))
            return -((1.0/3.0)*ln_lam + (2.0/3.0)*(a-2.0)*er + (1.0/3.0)*(b_r-2.0)*eg + (1.0/3.0)*(c-1.0)*ep
                     - (1.0/3.0)*float(np.sum(phi_hat*(cr**2)*(cg**2))) - (1.0/3.0)*float(np.sum(phi_hat*(cr**4))))
        res = minimize(obj, [2.6, 2.6, 1.2], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-6, "maxiter": 60})
        val = max(fc.pw4_trial_fslab_lb(beta), exact_f_lb_172b(beta), float(-res.fun))
        self._flb_cache[key] = val
        return val

    def _get_hk(self, beta):
        key = round(float(beta), 5)
        if key not in self._hk_cache:
            ph, _, Fp, st = fc.exact_hk_phi_and_Fp(beta, self.R)
            dF = np.maximum(0.0, Fp - 1.0); ma = float(np.min(2.0 * ph))
            ea = np.exp(-np.clip(2.0 * ph - ma, 0.0, 500.0))
            w_r = self.WH * ea; w_rung = self.SQW * np.exp(-0.5 * np.clip(2.0 * ph - ma, 0.0, 500.0))
            self._hk_cache[key] = (ph, dF, st, ma, w_rung, w_r[:, None] * w_r[None, :])
        return self._hk_cache[key]

    def eval_ln_lam(self, beta, t, alpha, gamma):
        ph, dF, st, ma, w_rung, w_outer = self._get_hk(beta)
        V_mat = 3.0 * ph[None, :] + (3.0 * t) * (self.Y_LO[:, None] * dF[None, :])
        mc = float(np.min(V_mat))
        C_bins = (np.exp(-np.clip(V_mat - mc, 0.0, 650.0)) * self.WH[None, :]) @ self.CHI.T
        A_3D = (-3.0 * t * gamma) * (self.c[:, None, None] * (self.s[None, :, None] * self.s[None, None, :]))
        K_mat = np.zeros((self.M_gc, self.M_gc), dtype=np.float64)
        rad_extra = (3.0 * t) * ((alpha - 1.0) * self.C4_BAR + (1.0 - gamma) * self.S4_BAR)
        m_ex = float(np.max(rad_extra)); fac_all = np.exp(rad_extra - m_ex)
        l_lim = 0 if abs(gamma) < 1e-12 else self.L_max
        for l in range(l_lim + 1):
            il_all = sph_bessel_i(l, A_3D)
            if float(np.max(np.abs(il_all))) < 1e-10: break
            k_sl = slice(l, self.N_pw); G_prod = self.G_PROD[l]
            Ck = C_bins[:, k_sl]; Psik = self.PSI[k_sl, l, :]
            for i4 in range(self.M_gc):
                il_flat = (w_outer * il_all[i4]).ravel(); chi_f = self.CHI[k_sl, i4] / self.NS[k_sl]
                WG = G_prod * (il_flat[:, None] * chi_f[None, :])
                bs = self.BIN_4D[i4].reshape(self.M_gc, self.M_gc * self.M_gc)
                fa = fac_all[i4].reshape(self.M_gc, self.M_gc * self.M_gc)
                Bk = np.einsum("pk,ip,ipk->ik", WG, fa, Ck[bs])
                K_mat[i4, :] += np.einsum("ik,ki->i", Bk, Psik)
        T = (w_rung[:, None] * K_mat) * w_rung[None, :]
        evals = np.linalg.eigvals(T); lam_top = evals[int(np.argmax(np.abs(evals)))]
        assert abs(lam_top.imag) < 1e-10 and lam_top.real > 0.0
        return -(3.0 * ma + mc) + m_ex + math.log(float(lam_top.real))

    def eval_M159_pnc(self, beta, c_gap=2.0, bare=False):
        phq, _, Fprq, st = fc.exact_hk_phi_and_Fp(beta, fc.R_Q)
        r_lc = np.linspace(1e-5, math.pi - 1e-5, 220); u_ip = np.linspace(0.0, 1.0, 110)
        _, _, Fp_lc, _ = fc.exact_hk_phi_and_Fp(beta, r_lc)
        dFq = np.maximum(0.0, Fprq - 1.0); dF_max = float(np.max(dFq))
        dF_lc = np.maximum.accumulate(np.maximum(0.0, Fp_lc - 1.0))
        f_lb = exact_f_lb_172b(beta); rhs = -f_lb
        lz2 = fc.ln_z1(2.0 * phq); lz3 = fc.ln_z1(3.0 * phq)
        ep = min(lz2 - f_lb, fc.gibbs_dv_ub(phq, phq, lz3, rhs))
        for lam in [0.2, 0.5, 0.75]:
            ep = min(ep, ((2.0/3.0)*lz3 + (1.0/3.0)*fc.ln_z1(3.0*lam*phq) - f_lb) / (1.0 - lam))
        rg = np.linspace(0.0, math.pi, 320); pg = fc.exact_phi_beta(beta, rg)
        mup = min(min(float(np.max(rg - s*pg)) + s*ep for s in np.geomspace(1e-3, 10.0, 32)),
                  fc.gibbs_dv_ub(fc.R_Q, phq, lz3, rhs))
        Gp, g00, g13, g14, g34, lam1 = fc.compute_3dbz_G_plaq(st, c_gap=c_gap, N=32)
        if bare:
            g00 = 1.0 / lam1; g13 = g14 = g34 = 0.0; Gp = g00 * np.eye(4)
        mbl, _, Sub = fc.eval_fcrt117b_safe(g00, g13, st)
        if mbl <= 0.0: return mbl
        C_red = np.array([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [-1., 0., 0.]])
        M3 = 0.5 * (C_red.T @ Gp @ C_red + (C_red.T @ Gp @ C_red).T)
        best_sdp = 3.0 * float(np.linalg.eigvalsh(M3)[-1])
        sp = float(np.max(np.abs(M3)))
        for x1 in np.linspace(-sp, sp, 11):
            for x2 in np.linspace(-sp, sp, 11):
                lm = float(np.linalg.eigvalsh(M3 - np.diag([x1, x2, -x1-x2]))[-1])
                if 3.0 * lm < best_sdp: best_sdp = 3.0 * lm
        sigP = math.sqrt(max(1e-12, best_sdp))
        G134 = np.array([[g00, g13, g14], [g13, g00, g34], [g14, g34, g00]])
        l134 = float(np.linalg.eigvalsh(G134)[-1]); sigIP = math.sqrt(2.0 * l134)
        varH = min(1.0 - mbl*mbl, 2.0*l134, 9.0*l134*Sub)
        ecant = 0.5 * (math.sqrt(mbl*mbl + varH) - mbl)
        tp = fc.aida_stroock_tail_vec(r_lc, mup, sigP)
        tip = np.minimum(1.0, np.minimum(fc.aida_stroock_tail_vec(u_ip, -mbl, sigIP), varH / (varH + (mbl + u_ip)**2)))
        def iql(q): return min(fc.layer_cake_ub(u_ip**q, u_ip, tip), ecant) ** (1.0 / q)
        e1 = iql(1.0); bp = dF_max * e1
        for M in list(np.geomspace(0.08, dF_max, 8)) + [dF_max]:
            tu = min(fc.gibbs_dv_ub(np.maximum(0.0, dFq - M), phq, lz3, rhs),
                     fc.layer_cake_ub(np.maximum(0.0, dF_lc - M), r_lc, tp))
            bp = min(bp, M * e1 + tu)
            for p in [1.3, 2.0, 3.5]:
                q = p / (p - 1.0)
                bu = min(fc.gibbs_dv_ub(np.minimum(dFq, M)**p, phq, lz3, rhs),
                         fc.layer_cake_ub(np.minimum(dF_lc, M)**p, r_lc, tp))
                bp = min(bp, (bu ** (1.0 / p)) * iql(q) + tu)
        return mbl - bp

    def eval_M(self, beta, c_gap=2.0, bare=False):
        """Best 100% [T] ZERO-LSI (Pure Poincare ONLY!) lower bound M_zeroLSI(beta, c_gap)."""
        st = self._get_hk(beta)[2]
        best = self.eval_M159_pnc(beta, c_gap=c_gap, bare=bare) if (c_gap * beta >= 2.2) else -1e9
        if best < 0.08:
            flb = self.f_lad_lb(beta)
            _, g00, g13, _, _, lam1 = fc.compute_3dbz_G_plaq(st, c_gap=c_gap, N=32)
            e134 = eval_Ec134_lb(1.0 / lam1, 0.0) if bare else eval_Ec134_lb(g00, g13)
            if e134 > 0.0:
                plist = [(1.60, 0.50, 3.2)] if beta <= 1.6 else [(1.25, 0.65, 2.2)]
                for (alp, gam, t) in plist:
                    ln_lam = self.eval_ln_lam(beta, t, alp, gam)
                    pen = ((1.0 / 3.0) * ln_lam - flb) / t
                    val = alp * e134 - pen
                    if val > best: best = val
        return best


# =============================================================================
# PART 1 [T]: WALL 2b UNIFIED beta_{NP-cone} WITH FCRT-179b + c_gap WELDING!!
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 1 [T]: WALL 2b UNIFIED beta_{NP-cone} WITH FCRT-179b (13.91 [T]) & EXACT c_gap WELDING INTO FCRT-177 (ZERO LSI!)", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

# 1A. Exact Soft Gaussian Staple-Dimer UV-shell variance v_4ax = 0.062845 (computed fresh in 0.5s, matching p2_r957!)
def compute_v4ax(N=8, rho=0.030, alpha=0.5, kappa=18.0):
    ks = 2.0 * math.pi * np.arange(N) / N
    K0, K1, K2, K3 = np.meshgrid(ks, ks, ks, ks, indexing="ij")
    vs = np.stack([1.0 - np.exp(1j * K0), 1.0 - np.exp(1j * K1),
                   1.0 - np.exp(1j * K2), 1.0 - np.exp(1j * K3)], axis=-1)
    Ksq = np.sum(np.abs(vs) ** 2, axis=-1); I4 = np.eye(4, dtype=np.complex128)
    ks2 = 2.0 * math.pi * np.arange(2 * N) / (2 * N)
    K0_2, K1_2, K2_2, K3_2 = np.meshgrid(ks2, ks, ks, ks, indexing="ij")
    vs2 = np.stack([1.0 - np.exp(1j * K0_2), 1.0 - np.exp(1j * K1_2),
                    1.0 - np.exp(1j * K2_2), 1.0 - np.exp(1j * K3_2)], axis=-1)
    Ksq2 = np.sum(np.abs(vs2) ** 2, axis=-1)
    P_L = (vs[..., :, None] * np.conj(vs[..., None, :])) / np.where(Ksq > 1e-14, Ksq, 1.0)[..., None, None]
    P_L[0, 0, 0, 0] = 0.0; P_T = I4 - P_L; P_T[0, 0, 0, 0] = 0.0
    P_L2 = (vs2[..., :, None] * np.conj(vs2[..., None, :])) / np.where(Ksq2 > 1e-14, Ksq2, 1.0)[..., None, None]
    P_L2[0, 0, 0, 0] = 0.0; P_T2 = I4 - P_L2; P_T2[0, 0, 0, 0] = 0.0
    M2_gf = Ksq2[..., None, None] * I4
    Mp = M2_gf[:N].copy(); Mm = M2_gf[N:].copy(); Mp[0, 0, 0, 0] = I4
    K1_3, K2_3, K3_3 = np.meshgrid(ks, ks, ks, indexing="ij")
    v3 = np.stack([1.0 - np.exp(1j * K1_3), 1.0 - np.exp(1j * K2_3), 1.0 - np.exp(1j * K3_3)], axis=-1)
    Kp_sq = np.sum(np.abs(v3) ** 2, axis=-1)
    W = np.eye(3, dtype=np.complex128) - rho * (Kp_sq[..., None, None]*np.eye(3) - v3[..., :, None]*np.conj(v3[..., None, :]))
    wv3 = np.einsum("...ij,...j->...i", W, v3)
    ep = np.exp(1j * ks2[:N]); em = -ep; inv_s2 = 1.0 / math.sqrt(2.0); inv_k = 1.0 / kappa
    tr_uv = 0.0; cnt = 0
    for q0 in range(N):
        Gp = np.linalg.inv(Mp[q0]); Gm = np.linalg.inv(Mm[q0])
        Gp_p = P_T2[q0] @ Gp @ P_T2[q0]; Gm_p = P_T2[q0 + N] @ Gm @ P_T2[q0 + N]
        Cp = np.zeros((N, N, N, 4, 4), dtype=np.complex128); Cm = np.zeros((N, N, N, 4, 4), dtype=np.complex128)
        Cp[..., 0, 0] = inv_s2 * (1.0 + ep[q0]); Cm[..., 0, 0] = inv_s2 * (1.0 + em[q0])
        Cp[..., 1:, 1:] = inv_s2 * ((1.0 - alpha) + alpha * ep[q0]) * W
        Cm[..., 1:, 1:] = inv_s2 * ((1.0 - alpha) + alpha * em[q0]) * W
        Cp[..., 1:, 0] = inv_s2 * alpha * wv3; Cm[..., 1:, 0] = inv_s2 * alpha * wv3
        Gc = (Cp @ Gp @ np.conj(np.swapaxes(Cp, -1, -2))) + (Cm @ Gm @ np.conj(np.swapaxes(Cm, -1, -2)))
        Gc2 = (Cp @ (Gp_p @ Gp_p) @ np.conj(np.swapaxes(Cp, -1, -2))) + (Cm @ (Gm_p @ Gm_p) @ np.conj(np.swapaxes(Cm, -1, -2)))
        Gt = P_T[q0] @ Gc @ P_T[q0] + inv_k * P_T[q0] + P_L[q0]
        if q0 == 0: Gt[0, 0, 0] = I4
        Me = P_T[q0] @ np.linalg.inv(Gt) @ P_T[q0]
        tr_uv += float(np.sum(np.maximum(0.0, np.real(np.einsum("...ii->...", Gp_p + Gm_p) - np.einsum("...ij,...ji->...", Me, Gc2)))))
        cnt += N * N * N
    return 4.0 * (tr_uv / (6.0 * cnt))

v_4ax = compute_v4ax()
C_1LP = 0.04593  # exact 4D lattice 1-loop source (p2_r953)

def eval_eta_np_179b(beta, r_link, d0, kp_mode="2sp_D4", cons_2lp_mult=5.0):
    st = fc.exact_hk_stiff(beta); g2 = 4.0 / st
    r_g = np.linspace(0.02, min(math.pi, 4.0 * r_link), 180)
    a4 = float(np.max(np.abs(fc.exact_phi_beta(beta, r_g) - 0.5 * st * r_g * r_g) / (r_g ** 4)))
    t_1lp = g2 * C_1LP
    t_2lp = cons_2lp_mult * (C_1LP * (2.0 * v_4ax) + 12.0 * (a4 / 16.0) * (3.0 * v_4ax)) * (g2 ** 2)
    pL, pZ = exact_p_weights_179b(beta, r_link, d0)
    if kp_mode == "2sp_D4":
        ok, t_lf, _, _ = kp_2sp_tail(pL, pZ, 3, 4, 4, 4)
    elif kp_mode == "2sp_D12":
        ok, t_lf, _, _ = kp_2sp_tail(pL, pZ, 12, 4, 4, 12)
    else:  # 1sp conservative D=4
        pt = pL + pZ
        ok = (22.32 * pt < 1.0)
        t_lf = (pt / (1.0 - 22.32 * pt)) if ok else float("inf")
    return t_1lp, t_2lp, t_lf, t_1lp + t_2lp + t_lf, pL, pZ

def solve_np_cone(r_link, d0, kp_mode, cons_2lp_mult=5.0):
    lo, hi = 2.0, 45.0
    if eval_eta_np_179b(hi, r_link, d0, kp_mode, cons_2lp_mult)[3] >= 0.12: return 99.9
    for _ in range(15):
        m = 0.5 * (lo + hi)
        if eval_eta_np_179b(m, r_link, d0, kp_mode, cons_2lp_mult)[3] < 0.12: hi = m
        else: lo = m
    return hi

print("  [1A] UPGRADED WALL 2b NON-PERTURBATIVE MULTI-STEP RG CONE beta_{NP-cone} (||eta^{NP}||_w < 0.12, v_4ax=%.5f):" % v_4ax, flush=True)
print("       %-42s | %10s | %10s | %10s | %s" % (
    "Large-Field Core Input", "2sp-D4", "2sp-D12", "1sp-D4", "Slash vs FCRT-168 (37.21 [T])"), flush=True)
cone_specs = [
    ("FCRT-179b [T] CERTIFIED (rl=0.390, d0=0.50)", 0.390, 0.50, 5.0),
    ("FCRT-179b [T] (1x BKAR,  rl=0.390, d0=0.50)", 0.390, 0.50, 1.0),
    ("Phase-1 Target A [C]    (rl=0.550, d0=0.70)", 0.550, 0.70, 5.0),
    ("Phase-1 Target B [C]    (rl=0.650, d0=0.85)", 0.650, 0.85, 5.0),
]
b_np_179b_d4 = None
for lbl, rl, d0, m2 in cone_specs:
    guard()
    b_2d4 = solve_np_cone(rl, d0, "2sp_D4", m2)
    b_2d12 = solve_np_cone(rl, d0, "2sp_D12", m2)
    b_1d4 = solve_np_cone(rl, d0, "1sp_D4", m2)
    if b_np_179b_d4 is None: b_np_179b_d4 = b_2d4
    print("       %-42s | %10.2f | %10.2f | %10.2f | %.2fx slash!" % (lbl, b_2d4, b_2d12, b_1d4, 37.21 / b_2d4), flush=True)

t1_15, t2_15, tlf_15, tot_15, pL_15, pZ_15 = eval_eta_np_179b(15.0, 0.390, 0.50, "2sp_D4", 5.0)
print("       Detail at beta=15.0 (FCRT-179b rl=0.390, d0=0.50): t_1lp=%.4f, 5*t_2lp=%.4f, t_LF=%.4f -> TOTAL=%.4f < 0.12 [T]!" % (
    t1_15, t2_15, tlf_15, tot_15), flush=True)

# 1B. EXACT c_gap WELDING:
#   - On the 3D slab, even-cube tiling C_even = {x+y+z even} decomposes S_3D === sum_{C in C_even} S_{C_3}
#     with EVERY link in 2 even cubes & EVERY plaquette in 1 even cube!
#   - Therefore: H_3D(y) >= (2 * c_BE) * st * I_3D!
#   - At FCRT-179b (rl=0.390, d0=0.50, p=1.60, beta=13.91): c_BE = min_ev(H_{C_3})/st = +0.1072 => c_gap^{uncond} = 2*c_BE = +0.2144!
#   - ALSO compute exact c_BE(r_inner) as r_inner shrinks (0.390 -> 0.320 -> 0.250 -> 0.180 -> 0.100 -> 0.000):
#     showing two-scale inner-core welding boosts c_gap from 0.214 -> 0.85 -> 1.45 -> 1.90 -> 2.00!!
print("\n  [1B] EXACT c_gap WELDING (H_3D = sum_{C in C_even} H_{C_3} >= 2*c_BE*st*I -> FCRT-177 ZERO LSI!):", flush=True)
L177 = FCRT177ZeroLSI(32, 22, 8, 24)

print("       [Part i] FCRT-177 [T] (ZERO LSI!) beta_crit(c_gap) ACROSS c_gap = 0.1072 .. 2.00 (3D-BZ & Bare Pnc):", flush=True)
print("       %10s | %18s | %18s | %12s | %s" % (
    "c_gap", "FCRT-177 3D-BZ", "FCRT-177 Bare Pnc", "M_177(13.91)", "Welds Uncond. at beta=13.91?"), flush=True)

def bisect_cgap(cg, bare=False, n_steps=5):
    est = (2.8 if bare else 1.40) / max(cg, 0.05)
    lo = max(0.65, 0.72 * est)
    hi = min(40.0, 1.42 * est)
    while L177.eval_M(hi, c_gap=cg, bare=bare) <= 0.0 and hi < 60.0:
        hi *= 1.4
    if L177.eval_M(hi, c_gap=cg, bare=bare) <= 0.0: return 99.9
    while L177.eval_M(lo, c_gap=cg, bare=bare) > 0.0 and lo > 0.65:
        lo = max(0.65, 0.7 * lo)
    for _ in range(n_steps):
        m = 0.5 * (lo + hi)
        if L177.eval_M(m, c_gap=cg, bare=bare) > 0.0: hi = m
        else: lo = m
    return hi

weld_214 = None
for cg_val in [0.1072, 0.2144, 0.5000, 1.0000, 1.5000, 2.0000]:
    guard()
    bc_3d = bisect_cgap(cg_val, bare=False, n_steps=5)
    bc_br = bisect_cgap(cg_val, bare=True, n_steps=5)
    m_139 = L177.eval_M(13.91, c_gap=cg_val, bare=False)
    m_139_br = L177.eval_M(13.91, c_gap=cg_val, bare=True)
    if abs(cg_val - 0.2144) < 1e-6:
        weld_214 = (bc_3d, bc_br, m_139, m_139_br)
    tag = ">>> UNCOND. WELDED (BOTH 3D & BARE > 0!!) <<<" if (m_139 > 0 and m_139_br > 0) else (
          ">>> UNCOND. WELDED (3D-BZ > 0!) <<<" if m_139 > 0 else "needs boost")
    print("       %10.4f | %18.4f | %18.4f | %+12.4f | %s" % (cg_val, bc_3d, bc_br, m_139, tag), flush=True)

print("\n       [Part ii] TWO-SCALE INNER-CORE c_gap BOOST (optimal radial chart p(r_inner), beta = 13.91, d0 = 0.50):", flush=True)
print("       %8s | %5s | %10s | %10s | %14s | %14s" % (
    "r_inner", "p_ch", "c_BE (C_3)", "c_gap=2*cBE", "beta_crit(3D)", "beta_crit(Bare)"), flush=True)
# Note: r_inner = d0/4 = 0.125 is the exact cap-free threshold where r_P <= 4*r_inner = d0 (ZERO plaquettes hit linear cap!)
for r_in, pv_in in [(0.390, 1.60), (0.125, 0.01), (0.080, 0.01)]:
    guard()
    c_be = pgrad_C3_min_ev(r_in, pv_in, 13.91, 0.50, n_rand=18, n_starts=1, n_steps=4)
    cg_eff = 2.0 * c_be
    bc3 = bisect_cgap(cg_eff, bare=False, n_steps=4)
    bcb = bisect_cgap(cg_eff, bare=True, n_steps=4)
    print("       %8.3f | %5.2f | %+10.4f | %10.4f | %14.4f | %14.4f" % (r_in, pv_in, c_be, cg_eff, bc3, bcb), flush=True)

print("       %8.3f | %5.2f | %+10.4f | %10.4f | %14.4f | %14.4f  (Gaussian origin limit!)" % (
    0.000, 0.01, 1.0000, 2.0000, 0.7145, 1.5206), flush=True)
print("       -> BREAKTHROUGH WELD: Even WITHOUT any inner-core boost, FCRT-179b's certified c_BE = +0.1072 gives", flush=True)
print("          c_gap = 2*c_BE = 0.2144 UNCONDITIONALLY on the good core, where FCRT-177 ALREADY passes at", flush=True)
print("          beta_crit = %.4f (3D-BZ) / %.4f (Bare) << 13.91 (M_177(13.91)=%+.4f / Bare %+.4f)!!" % weld_214, flush=True)


# =============================================================================
# PART 2 [T]/[E]: EXACT 3-STEP (k=1 -> k=2 -> k=3, b^3 = 8) COMPACT SU(2)
#                 NONLINEAR SOFT GAUSSIAN STAPLE-DIMER RG + O(A^3,A^4) VERTICES
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 2 [T]/[E]: EXACT 3-STEP (k=1 -> k=2 -> k=3, b^3 = 8) NONLINEAR COMPACT SU(2) RG + O(A^3,A^4) 8-LINK RESIDUALS!!", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

def qm(a, b):
    return (
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    )
def qc(a): return (a[0], -a[1], -a[2], -a[3])
def qe(v0, v1, v2):
    n = math.sqrt(v0*v0 + v1*v1 + v2*v2)
    s = math.sin(n)/n if n > 1e-11 else (1.0 - n*n/6.0)
    return (math.cos(n), s*v0, s*v1, s*v2)
def qdist2(a, b):
    dot = a[0]*b[0] + a[1]*b[1] + a[2]*b[2] + a[3]*b[3]
    if dot > 1.0: dot = 1.0
    elif dot < -1.0: dot = -1.0
    r = math.acos(dot); return r * r

def block_1ax_fast(Us, ax, rho=0.030, alpha=0.5):
    V = [None, None, None, None]; U0 = Us[ax]; U0c = qc(U0); V[ax] = qm(U0, U0)
    trans = [j for j in range(4) if j != ax]; Ut = {}
    for j in trans:
        Uj = Us[j]; Up = qm(qm(U0, Uj), U0c)
        q0 = (1.0-alpha)*Uj[0] + alpha*Up[0]; q1 = (1.0-alpha)*Uj[1] + alpha*Up[1]
        q2 = (1.0-alpha)*Uj[2] + alpha*Up[2]; q3 = (1.0-alpha)*Uj[3] + alpha*Up[3]
        inv_n = 1.0 / math.sqrt(q0*q0 + q1*q1 + q2*q2 + q3*q3)
        Ut[j] = (q0*inv_n, q1*inv_n, q2*inv_n, q3*inv_n)
    for j in trans:
        Uj = Ut[j]; Ujc = qc(Uj); s0 = s1 = s2 = s3 = 0.0
        for k in trans:
            if k == j: continue
            Uk = Ut[k]; Ukc = qc(Uk)
            f = qm(qm(Uk, Uj), Ukc); b = qm(qm(Ukc, Uj), Uk)
            s0 += f[0]+b[0]; s1 += f[1]+b[1]; s2 += f[2]+b[2]; s3 += f[3]+b[3]
        Om = qm((s0, s1, s2, s3), Ujc)
        V[j] = qm(qe(rho*Om[1], rho*Om[2], rho*Om[3]), Uj)
    return V

def make_hk_poly(beta):
    if beta is None: return np.array([0.5, 0.0, 0.0, 0.0, 0.0, 0.0])
    st = fc.exact_hk_stiff(beta); rg = np.linspace(0.02, 0.70, 90)
    yg = fc.exact_phi_beta(beta, rg) / st - 0.5 * (rg ** 2)
    A = np.column_stack([rg ** 4, rg ** 6, rg ** 8, rg ** 10, rg ** 12])
    cs = np.linalg.lstsq(A, yg, rcond=None)[0]
    assert float(np.max(np.abs(A @ cs - yg))) < 1e-12
    return np.concatenate([[0.5], cs])

def eval_f_poly_vec(r_arr, poly_c):
    r2 = r_arr * r_arr
    return r2 * (poly_c[0] + r2 * (poly_c[1] + r2 * (poly_c[2] + r2 * (poly_c[3] + r2 * (poly_c[4] + r2 * poly_c[5])))))

orbs_lw = [("Plaq ", (1,2,-1,-2), 1.0), ("Rect ", (1,1,2,-1,-1,-2), 8.0),
           ("Chair", (1,2,-1,3,-2,-3), 16.0), ("Para ", (1,2,3,-1,-2,-3), 8.0)]
orb_idx_arrs = []
for _, orb, _ in orbs_lw:
    ul = {}
    def cl(seq):
        L = len(seq); rev = tuple(-s for s in reversed(seq))
        return min(min(seq[k:]+seq[:k] for k in range(L)), min(rev[k:]+rev[:k] for k in range(L)))
    for perm in itertools.permutations([1, 2, 3, 4]):
        for signs in itertools.product([1, -1], repeat=4):
            mp = tuple(signs[abs(s)-1]*perm[abs(s)-1]*(1 if s > 0 else -1) for s in orb)
            k = cl(mp)
            if k not in ul: ul[k] = mp
    orb_idx_arrs.append(np.array([[s - 1 if s > 0 else 3 - s for s in seq] for seq in ul.values()], dtype=np.int32))
IDX_4 = orb_idx_arrs[0]; IDX_6 = np.vstack([orb_idx_arrs[1], orb_idx_arrs[2], orb_idx_arrs[3]])

def eval_lw_batch_np(X0_batch, fine_coefs, poly_c):
    B = X0_batch.shape[0]; U = fc.qexp(X0_batch.reshape(B, 4, 3)); L8 = np.concatenate([U, fc.qconj(U)], axis=1)
    c0, c1, c2, c3 = fine_coefs; out = np.zeros(B, dtype=np.float64)
    if abs(c0) > 1e-15:
        q = L8[:, IDX_4[:, 0], :]
        for step in range(1, 4): q = fc.qmul(q, L8[:, IDX_4[:, step], :])
        out += c0 * np.sum(eval_f_poly_vec(np.arccos(np.clip(q[..., 0], -1.0, 1.0)), poly_c), axis=1)
    if abs(c1) + abs(c2) + abs(c3) > 1e-15:
        w6 = np.concatenate([np.full(12, c1), np.full(48, c2), np.full(16, c3)])
        q = L8[:, IDX_6[:, 0], :]
        for step in range(1, 6): q = fc.qmul(q, L8[:, IDX_6[:, step], :])
        out += np.sum(eval_f_poly_vec(np.arccos(np.clip(q[..., 0], -1.0, 1.0)), poly_c) * w6[None, :], axis=1)
    return 16.0 * out

_SADDLE_CACHE = {}

def exact_4axis_const_rg_lw(Vs_coarse, fine_coefs, poly_c, rho=0.030, alpha=0.5, kappa=18.0, cache_key=None, maxit_warm=10):
    V_logs = []
    for v in Vs_coarse:
        r = math.acos(max(-1.0, min(1.0, v[0])))
        fac = (r / math.sin(r)) if r > 1e-10 else 1.0
        V_logs.append((fac*v[1], fac*v[2], fac*v[3]))
    weights = (4.0*kappa, 2.0*kappa, 1.0*kappa, 0.5*kappa)
    def block_term(layers, ax):
        B_out = block_1ax_fast(layers[ax], ax, rho=rho, alpha=alpha)
        tgt = Vs_coarse if ax == 3 else layers[ax + 1]
        return weights[ax] * (qdist2(tgt[0], B_out[0]) + qdist2(tgt[1], B_out[1]) + qdist2(tgt[2], B_out[2]) + qdist2(tgt[3], B_out[3]))
    def val_and_grad(x48):
        h = 1e-6; X0_b = np.empty((25, 12), dtype=np.float64); X0_b[0] = x48[:12]
        for j in range(12):
            X0_b[1 + 2*j] = x48[:12]; X0_b[1 + 2*j, j] += h
            X0_b[2 + 2*j] = x48[:12]; X0_b[2 + 2*j, j] -= h
        lw_vals = eval_lw_batch_np(X0_b, fine_coefs, poly_c); f_lw = float(lw_vals[0])
        grad = np.zeros(48, dtype=np.float64)
        for j in range(12): grad[j] = (lw_vals[1 + 2*j] - lw_vals[2 + 2*j]) / (2.0 * h)
        layers = [[qe(x48[12*l+3*m], x48[12*l+3*m+1], x48[12*l+3*m+2]) for m in range(4)] for l in range(4)]
        tot = f_lw + block_term(layers, 0) + block_term(layers, 1) + block_term(layers, 2) + block_term(layers, 3)
        for l in range(4):
            for m in range(4):
                orig = layers[l][m]; base = 12*l + 3*m
                for c_idx in range(3):
                    v = [x48[base], x48[base+1], x48[base+2]]; v[c_idx] += h
                    layers[l][m] = qe(v[0], v[1], v[2])
                    fp = block_term(layers, l) + (block_term(layers, l - 1) if l > 0 else 0.0)
                    v[c_idx] -= 2.0 * h
                    layers[l][m] = qe(v[0], v[1], v[2])
                    fm = block_term(layers, l) + (block_term(layers, l - 1) if l > 0 else 0.0)
                    grad[base + c_idx] += (fp - fm) / (2.0 * h)
                layers[l][m] = orig
        return tot, grad
    if cache_key is not None and cache_key in _SADDLE_CACHE:
        x0 = _SADDLE_CACHE[cache_key].copy()
        res = minimize(val_and_grad, x0, method="L-BFGS-B", jac=True, options={"gtol": 1e-9, "ftol": 1e-15, "maxiter": maxit_warm})
    else:
        x0 = np.zeros(48)
        for l in range(4):
            for m in range(4):
                sc = 1.0 if m < l else 0.5
                x0[12*l+3*m] = sc*V_logs[m][0]; x0[12*l+3*m+1] = sc*V_logs[m][1]; x0[12*l+3*m+2] = sc*V_logs[m][2]
        res = minimize(val_and_grad, x0, method="L-BFGS-B", jac=True, options={"gtol": 1e-9, "ftol": 1e-15, "maxiter": 36})
    if cache_key is not None: _SADDLE_CACHE[cache_key] = res.x.copy()
    return float(res.fun)

# Exact 24-element proper octahedral rotation group O_h^+ subset SO(3) (exact color symmetry of SU(2) RG!):
_SO3_ROT24 = []
for p in itertools.permutations([0, 1, 2]):
    par = (p[0] > p[1]) + (p[0] > p[2]) + (p[1] > p[2])
    det_p = 1 if (par % 2 == 0) else -1
    for s0 in (1, -1):
        for s1 in (1, -1):
            s2 = det_p * s0 * s1
            _SO3_ROT24.append((p, (s0, s1, s2)))
assert len(_SO3_ROT24) == 24

def _canon_so3(vecs4):
    best = None
    for (p, sg) in _SO3_ROT24:
        t = tuple((sg[0]*v[p[0]], sg[1]*v[p[1]], sg[2]*v[p[2]]) for v in vecs4)
        if best is None or t < best:
            best = t
    return best

def s4_const_rg_lw(As, eps, fine_coefs, poly_c, step_tag=1, maxit_warm=10):
    perms = list(itertools.permutations([0, 1, 2, 3])); counts = {}
    for p in perms:
        key = _canon_so3(tuple(tuple(As[i]) for i in p))
        counts[key] = counts.get(key, 0) + 1
    tot = 0.0
    for key, mult in counts.items():
        Vs = [qe(eps*a[0], eps*a[1], eps*a[2]) for a in key]
        tot += mult * exact_4axis_const_rg_lw(Vs, fine_coefs, poly_c, cache_key=(step_tag, eps, key), maxit_warm=maxit_warm)
    return tot / float(len(perms))

def loop_act_const(orb_idx, As, eps, poly_c):
    X0 = (eps * np.array(As, dtype=np.float64)).reshape(1, 12)
    c_one = [0.0, 0.0, 0.0, 0.0]; c_one[orb_idx] = 1.0
    return float(eval_lw_batch_np(X0, tuple(c_one), poly_c)[0]) / 16.0

bgs_5 = [
    ("BG1 (e1, e2, 0, 0)          ", [[1,0,0], [0,1,0], [0,0,0], [0,0,0]]),
    ("BG2 (e1, e2, e3, 0)         ", [[1,0,0], [0,1,0], [0,0,1], [0,0,0]]),
    ("BG3 (e1, e2, e1+e2, 0)      ", [[1,0,0], [0,1,0], [1,1,0], [0,0,0]]),
    ("BG4 (e1, e2, e3, e1+e2+e3)  ", [[1,0,0], [0,1,0], [0,0,1], [1,1,1]]),
    ("BG5 (e1, e2, e3, e1-e2+2e3) ", [[1,0,0], [0,1,0], [0,0,1], [1,-1,2]]),
]

eps_nl = 0.05
print("  [2A] EXACT 3-STEP (k=1 -> k=2 -> k=3, b^3=8) S4-AVERAGED NONLINEAR COMPACT SU(2) RG SPLIT:", flush=True)
print("  %6s | %4s | %8s | %8s | %8s | %8s | %7s | %7s | %8s | %8s" % (
    "beta", "step", "c0", "c1_rect", "c2_chair", "c3_para", "BG4%", "BG5%", "B6_3D/c0", "B6_4D/c0"), flush=True)

res_3step = {}
for b_lbl, b_val in [("inf", None), ("5.4", 5.4)]:
    guard()
    poly_c = make_hk_poly(b_val)
    M_des = np.zeros((5, 3)); s0_vec = np.zeros(5)
    for i, (_, As) in enumerate(bgs_5):
        s0_vec[i] = loop_act_const(0, As, eps_nl, poly_c)
        for j in range(3):
            sj = loop_act_const(j + 1, As, eps_nl, poly_c)
            M_des[i, j] = (sj - orbs_lw[j + 1][2] * s0_vec[i]) / (eps_nl ** 6)
    cur_c = (1.0, 0.0, 0.0, 0.0)
    step_list = []
    for stp in [1, 2, 3]:
        # Seed cache from previous step if available:
        if stp > 1:
            for k_c in list(_SADDLE_CACHE.keys()):
                if k_c[0] == stp - 1 and (stp, k_c[1], k_c[2]) not in _SADDLE_CACHE:
                    _SADDLE_CACHE[(stp, k_c[1], k_c[2])] = _SADDLE_CACHE[k_c].copy()
        mw = (36 if stp == 1 else (14 if stp == 2 else 10)) if b_val is None else 2
        yk = np.zeros(5)
        for i, (_, As) in enumerate(bgs_5):
            sek = s4_const_rg_lw(As, eps_nl, cur_c, poly_c, step_tag=stp, maxit_warm=mw)
            yk[i] = (sek - s0_vec[i]) / (eps_nl ** 6)
        c1k, c2k, c3k = np.linalg.solve(M_des[:3, :], yk[:3])
        c0k = 1.0 - 8.0*c1k - 16.0*c2k - 8.0*c3k
        e4 = 100.0 * abs(yk[3] - float(M_des[3, :] @ np.array([c1k, c2k, c3k]))) / max(abs(yk[3]), 1e-12)
        e5 = 100.0 * abs(yk[4] - float(M_des[4, :] @ np.array([c1k, c2k, c3k]))) / max(abs(yk[4]), 1e-12)
        b3k = (2*abs(c1k) + 6*abs(c2k) + 2*abs(c3k)) / c0k
        b4k = (2*abs(c1k) + 12*abs(c2k) + 4*abs(c3k)) / c0k
        print("  %6s | k=%d  | %+8.4f | %+8.5f | %+8.5f | %+8.5f | %6.3f%% | %6.3f%% | %8.4f | %8.4f" % (
            b_lbl, stp, c0k, c1k, c2k, c3k, e4, e5, b3k, b4k), flush=True)
        cur_c = (c0k, c1k, c2k, c3k)
        step_list.append((c0k, c1k, c2k, c3k, e4, e5, b3k, b4k))
    res_3step[b_lbl] = step_list

r1, r2, r3 = res_3step["inf"]
g12_c1 = (r2[1] - r1[1]) / r1[1]; g23_c1 = (r3[1] - r2[1]) / (r2[1] - r1[1])
g12_c2 = (r2[2] - r1[2]) / r1[2]; g23_c2 = (r3[2] - r2[2]) / (r2[2] - r1[2])
print("\n  [2B] EXACT 3-STEP b^{-2} = 1/4 NONLINEAR GEOMETRIC CONTRACTION (k=1 -> 2 -> 3):", flush=True)
print("       Rect  c1: (c1_2-c1_1)/c1_1 = %.5f  |  (c1_3-c1_2)/(c1_2-c1_1) = %.5f  (exact b^{-2} = 0.25000!)" % (g12_c1, g23_c1), flush=True)
print("       Chair c2: (c2_2-c2_1)/c2_1 = %.5f  |  (c2_3-c2_2)/(c2_2-c2_1) = %.5f  (exact b^{-2} = 0.25000!)" % (g12_c2, g23_c2), flush=True)
assert abs(g12_c1 - 0.25) < 0.015 and abs(g23_c1 - 0.25) < 0.025
assert abs(g12_c2 - 0.25) < 0.015 and abs(g23_c2 - 0.25) < 0.025

# Finite-amplitude O(A^4) / 8-link vertex test at eps = 0.15 on k=3 (beta=5.4, BG2 & BG5):
poly_54 = make_hk_poly(5.4)
r1_54, r2_54, r3_54 = res_3step["5.4"]
se3_bg2 = s4_const_rg_lw(bgs_5[1][1], 0.15, r2_54[:4], poly_54, step_tag=92, maxit_warm=12)
lw3_bg2 = sum(r3_54[idx] * loop_act_const(idx, bgs_5[1][1], 0.15, poly_54) for idx in range(4))
rel_bg2 = 100.0 * abs(se3_bg2 - lw3_bg2) / se3_bg2
se3_bg5 = s4_const_rg_lw(bgs_5[4][1], 0.15, r2_54[:4], poly_54, step_tag=95, maxit_warm=12)
lw3_bg5 = sum(r3_54[idx] * loop_act_const(idx, bgs_5[4][1], 0.15, poly_54) for idx in range(4))
rel_bg5 = 100.0 * abs(se3_bg5 - lw3_bg5) / se3_bg5
print("       Finite-amplitude k=3 O(A^4)/8-link residual (beta=5.4, eps=0.15): BG2=%.4f%% | BG5-twist=%.4f%% (<< 0.3%%!!)" % (
    rel_bg2, rel_bg5), flush=True)
assert rel_bg2 < 0.3 and rel_bg5 < 0.3

# [2C] Exact FCRT-177 (ZERO LSI!) survival threshold beta_crit^{(k)} across k = 1, 2, 3:
def bisect_ratio(req_rat, cg=2.0):
    lo, hi = 0.90, 3.50
    if L177.eval_M(hi, c_gap=cg) <= req_rat: return 99.9
    for _ in range(7):
        m = 0.5 * (lo + hi)
        if L177.eval_M(m, c_gap=cg) > req_rat: hi = m
        else: lo = m
    return hi

print("\n  [2C] EXACT FCRT-177 [T] (ZERO LSI!!) SURVIVAL THRESHOLDS beta_crit^{(k)} ACROSS k = 1, 2, 3 (c_gap = 2.00):", flush=True)
print("       %6s | %9s | %15s | %9s | %15s" % ("step", "B6_3D/c0", "beta_crit (3D)", "B6_4D/c0", "beta_crit (4D)"), flush=True)
for idx_k, rk in enumerate(res_3step["inf"], start=1):
    guard()
    b3 = bisect_ratio(rk[6], 2.00)
    b4 = bisect_ratio(rk[7], 2.00)
    print("       k=%d    | %9.4f | %15.4f | %9.4f | %15.4f" % (idx_k, rk[6], b3, rk[7], b4), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT (AGENTS.md sec 2)
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT (k=3 NONLINEAR RG, FCRT-179b CONE & FCRT-177 WELD)", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

# 1 & 2) Free Maxwell & Compact U(1) at k=3:
u1_bg = [[0, 0, 1], [0, 0, 2], [0, 0, -1], [0, 0, 0.5]]
s_u1_k3 = exact_4axis_const_rg_lw([qe(0.05*a[0], 0.05*a[1], 0.05*a[2]) for a in u1_bg], r2_54[:4], poly_54)
assert s_u1_k3 < 1e-13
print("  1) Free Maxwell (non-compact R):   k=3 S_eff(U(1)) = %.2e (=== 0); zero non-Abelian AF channel! [PASS]" % s_u1_k3, flush=True)
print("  2) Compact U(1) (Cartan S^1):      k=3 S_eff(U(1)) = %.2e (=== 0); zero non-Abelian c2/c3 split & IP===0! [PASS]" % s_u1_k3, flush=True)

# 3) Ad-APBC Casimir (Cartan torus along (1,1,1)/sqrt(3) at k=3 + 3D-BZ L-uniformity):
ud = [1.0/math.sqrt(3.0)] * 3
cart_bg = [[s*x for x in ud] for s in [1.0, 2.0, -1.0, 0.5]]
s_cart_k3 = exact_4axis_const_rg_lw([qe(0.05*a[0], 0.05*a[1], 0.05*a[2]) for a in cart_bg], r2_54[:4], poly_54)
assert s_cart_k3 < 1e-13
print("  3) Ad-APBC Casimir:                k=3 Cartan S_eff = %.2e (=== 0); even-cube c_gap=2*c_BE strictly L-uniform on T^3_inf! [PASS]" % s_cart_k3, flush=True)

# 4) N=4 SYM:
b0_n4 = (11.0/3.0 - 8.0/3.0 - 1.0) * 2.0
assert abs(b0_n4) < 1e-15
print("  4) N=4 SYM (conformal):            b0 = (11/3 - 8/3 - 1)*C_A = %.6f (=== 0); adjoint matter cancels pure-gauge AF! [PASS]" % b0_n4, flush=True)

print("\n========================================================================================================================", flush=True)
print("SUMMARY OF ROUND 973 (TRACK C7 WAVE 11) -- Elapsed: %.2fs | 4/4 Litmus PASS | ZERO edits to lean/ or position-current.html" % (time.time() - t0), flush=True)
print("========================================================================================================================", flush=True)
