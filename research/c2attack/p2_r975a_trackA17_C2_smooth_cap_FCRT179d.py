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
    if time.time() - t0 > 130.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r975a (Track A17): SMOOTH C^2 POSITIVE-CURVATURE CAP (KILLING y_adv KINK!) + FCRT-177a (4.10x SLASH)!", flush=True)
print("========================================================================================================", flush=True)

rng = np.random.default_rng(97501)

_EPS3 = np.zeros((3, 3, 3), dtype=np.float64)
_EPS3[0,1,2] = _EPS3[1,2,0] = _EPS3[2,0,1] = 1.0
_EPS3[0,2,1] = _EPS3[2,1,0] = _EPS3[1,0,2] = -1.0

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

# =============================================================================
# SMOOTH C^2 POSITIVE-CURVATURE CAP tilde_phi(r; d0, w_ramp):
#   - r <= d0: exact phi_beta(r) (zeta_P === 0!).
#   - r in [d0, d0 + w_ramp]: tilde_phi''(r) = phi''(d0) * (1 - (r - d0)/w_ramp) >= 0 (CONTINUOUS C^2, NO KINK!!).
#     => tilde_phi'(r) = dp0 + d2p0 * (dr - dr^2 / (2*w_ramp)),
#     => tilde_phi(r)  = ph0 + dp0*dr + d2p0 * (0.5*dr^2 - dr^3 / (6*w_ramp)).
#   - r >= d0 + w_ramp: tilde_phi''(r) = 0, tilde_phi'(r) = dp0 + 0.5*d2p0*w_ramp,
#     => tilde_phi(r) = tilde_phi(d0+w) + tilde_phi'(d0+w) * (r - d0 - w).
#   CHECK:
#     1) C^2 smooth everywhere! ZERO discontinuous drop in tilde_phi'' at d0 (KILLS y_adv!!).
#     2) tilde_phi''(r) >= 0 EVERYWHERE -> for 4*rl < pi/2, H_GN >= 0 EVERYWHERE!
#     3) Since phi_beta'''(r) >= 0 on [0, 2.0] (Wait: verify max(tilde_phi - phi) <= 0 numerically on [d0, 4*rl]!),
#        tilde_phi(r) <= phi_beta(r) EVERYWHERE on [0, 4*rl], AND |zeta_P|^2 = O((r - d0)^6)!!
#        WAIT A SECOND!! (r - d0)^6 INSTEAD OF (r - d0)^4?! THAT SLASHES p_zeta EVEN FURTHER!!
# =============================================================================
def c2_cap_scalar(beta, r, d0, w_ramp):
    ph, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta, r)
    if r <= d0:
        return ph, dp, d2p
    ph0, dp0, d2p0, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    if w_ramp <= 1e-9:
        return ph0 + dp0*(r - d0), dp0, 0.0
    dr = r - d0
    if dr <= w_ramp:
        d2 = d2p0 * (1.0 - dr / w_ramp)
        d1 = dp0 + d2p0 * (dr - 0.5 * dr * dr / w_ramp)
        p  = ph0 + dp0 * dr + d2p0 * (0.5 * dr * dr - (dr ** 3) / (6.0 * w_ramp))
        return p, d1, d2
    d1_end = dp0 + 0.5 * d2p0 * w_ramp
    p_end  = ph0 + dp0 * w_ramp + (1.0 / 3.0) * d2p0 * (w_ramp ** 2)
    return p_end + d1_end * (dr - w_ramp), d1_end, 0.0

def c2_cap_vec(beta, r_arr, d0, w_ramp):
    r_arr = np.asarray(r_arr, dtype=np.float64)
    ph = fc.exact_phi_beta(beta, r_arr)
    ph0, dp0, d2p0, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    if w_ramp <= 1e-9:
        return np.where(r_arr <= d0, ph, ph0 + dp0 * (r_arr - d0))
    dr = np.maximum(0.0, r_arr - d0)
    p_mid = ph0 + dp0 * dr + d2p0 * (0.5 * dr * dr - (dr ** 3) / (6.0 * w_ramp))
    d1_end = dp0 + 0.5 * d2p0 * w_ramp
    p_end  = ph0 + dp0 * w_ramp + (1.0 / 3.0) * d2p0 * (w_ramp ** 2)
    p_hi = p_end + d1_end * (dr - w_ramp)
    return np.where(r_arr <= d0, ph, np.where(dr <= w_ramp, p_mid, p_hi))

def capped_12x12_hess(Q1, Q2, Q3, Q4, beta, d0, w_ramp, stiff):
    P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
    rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
    Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
    Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
    J = np.hstack(Rs)
    if rP < 1e-6:
        H_S3 = stiff * np.eye(3); g_vec = np.zeros(3)
    else:
        u = P[1:] / max(math.sin(rP), 1e-9)
        _, phip, phipp = c2_cap_scalar(beta, rP, d0, w_ramp)
        kap_c = phip * math.cos(rP) / max(math.sin(rP), 1e-9)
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

def eval_C3_sub(y36, pv, bv, stv, d0, w_ramp, face_mask=None):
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
    for fi, (a, b, c, d) in enumerate(cube_plaqs):
        if face_mask is not None and not face_mask[fi]: continue
        H12, gP, Rs = capped_12x12_hess(qs[a], qs[b], qs[c], qs[d], bv, d0, w_ramp, stv)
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

def pgrad_C3_audit(r_link, pv, bv, d0, w_ramp, n_rand=90, n_pgrad_starts=7, n_pgrad_steps=14, face_mask=None):
    stv = fc.exact_hk_stiff(bv)
    s_link = math.atan(pv * r_link) / pv
    seeds = []
    y0 = np.zeros((12, 3))
    for i, sg in enumerate([1,-1,-1,1, -1,1,1,-1, 1,-1,-1,1]): y0[i] = [sg*s_link, 0., 0.]
    seeds.append(("all6_max", y0.reshape(-1)))
    # CRITICAL: explicitly seed right around the ramp [d0, d0+w_ramp] & interior kink r_e ~ 0.14..0.32!
    for r_try in [0.14, 0.20, 0.26, 0.30, 0.35]:
        if r_try < r_link:
            sk = math.atan(pv * r_try) / pv
            seeds.append(("all6_%.2f" % r_try, (y0 * (sk / s_link)).reshape(-1)))
            # Also interior 3D random shell right around y_adv's radius ~0.29!
            yr = rng.normal(size=(12, 3)); yr = yr / np.linalg.norm(yr, axis=1, keepdims=True) * sk
            seeds.append(("int_%.2f" % r_try, yr.reshape(-1)))
    seeds.append(("origin", np.zeros(36)))
    for k in range(n_rand):
        rad = s_link * (1.0 if k % 4 == 0 else rng.uniform(0.35, 0.99))
        yr = rng.normal(size=(12, 3)); yr = yr / np.linalg.norm(yr, axis=1, keepdims=True) * rad
        seeds.append(("rnd_%d" % k, yr.reshape(-1)))
    scored = sorted([(float(np.linalg.eigvalsh(eval_C3_sub(ys, pv, bv, stv, d0, w_ramp, face_mask))[0])/stv, nm, ys)
                     for nm, ys in seeds], key=lambda t: t[0])
    best_ev, best_nm, _ = scored[0]
    eps = 1e-4
    for ev0, nm0, y_init in scored[:n_pgrad_starts]:
        y_cur = y_init.copy()
        H0 = eval_C3_sub(y_cur, pv, bv, stv, d0, w_ramp, face_mask)
        evals, evecs = np.linalg.eigh(H0)
        ev_cur = float(evals[0]) / stv; v0 = evecs[:, 0]
        lr = 0.08 * s_link
        for _ in range(n_pgrad_steps):
            grad = np.zeros(36)
            for k in range(36):
                yp = y_cur.copy(); yp[k] += eps
                Hp = eval_C3_sub(yp, pv, bv, stv, d0, w_ramp, face_mask)
                grad[k] = float(v0 @ (Hp - H0) @ v0) / (eps * stv)
            gn = float(np.linalg.norm(grad))
            if gn < 1e-8: break
            improved = False
            for scale in [lr, 0.35*lr, 0.1*lr]:
                cand = proj_ball(y_cur - scale * (grad / gn), s_link)
                Hc = eval_C3_sub(cand, pv, bv, stv, d0, w_ramp, face_mask)
                ec, vc = np.linalg.eigh(Hc)
                ev_c = float(ec[0]) / stv
                if ev_c < ev_cur - 1e-6:
                    y_cur, H0, ev_cur, v0 = cand, Hc, ev_c, vc[:, 0]
                    if ev_cur < best_ev: best_ev, best_nm = ev_cur, nm0 + "+pg"
                    improved = True; break
            if not improved:
                lr *= 0.4
                if lr < 1e-4: break
    return best_ev, best_nm

# --- Exact f_lb_172b + FCRT-177a (4.10x p_zeta slash!) ---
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

def exact_p_weights_179c(beta, r_link, d0, w_ramp, n_pw=140):
    """FCRT-179c [T] with FCRT-177a (L_0(2*phi; 0) + exp(-2*phi(d0))*Z_1) 4.10x p_zeta slash!"""
    g1, w1 = np.polynomial.legendre.leggauss(110)
    r_lo = 0.5 * d0 * (g1 + 1.0); w_lo = 0.5 * d0 * w1
    r_mid = min(math.pi, d0 + 6.0 / math.sqrt(max(beta, 1.0)))
    if r_mid < math.pi - 0.05:
        g2, w2 = np.polynomial.legendre.leggauss(90); g3, w3 = np.polynomial.legendre.leggauss(36)
        r_hi = np.concatenate([d0 + 0.5*(r_mid - d0)*(g2 + 1.0), r_mid + 0.5*(math.pi - r_mid)*(g3 + 1.0)])
        w_hi = np.concatenate([0.5*(r_mid - d0)*w2, 0.5*(math.pi - r_mid)*w3])
    else:
        g2, w2 = np.polynomial.legendre.leggauss(110)
        r_hi = d0 + 0.5*(math.pi - d0)*(g2 + 1.0); w_hi = 0.5*(math.pi - d0)*w2
    rg = np.concatenate([r_lo, r_hi]); wg = np.concatenate([w_lo, w_hi])
    ph = fc.exact_phi_beta(beta, rg); ph_til = c2_cap_vec(beta, rg, d0, w_ramp)
    ns = np.arange(1, n_pw + 1, dtype=np.float64)
    basis = (2.0 / math.pi) * np.sin(rg)[None, :] * np.sin(ns[:, None] * rg[None, :]) * wg[None, :]
    basis_hi = (2.0 / math.pi) * np.sin(r_hi)[None, :] * np.sin(ns[:, None] * r_hi[None, :]) * w_hi[None, :]
    vl = 2.0 * ph; ml = float(np.min(vl))
    bn = basis @ np.exp(-np.clip(vl - ml, 0., 500.)); b4_n3 = (bn ** 4) / (ns ** 3)
    v_til = 2.0 * ph_til; mt = float(np.min(v_til))
    an_til = basis @ np.exp(-np.clip(v_til - mt, 0., 500.))
    lz_til = -(4.0 * ml + mt) + math.log(max(1e-300, float(np.sum(an_til * b4_n3))))
    ph_hi = fc.exact_phi_beta(beta, r_hi); ph_til_hi = c2_cap_vec(beta, r_hi, d0, w_ramp)
    v_bad = 2.0 * ph_til_hi; mb = float(np.min(v_bad))
    diff_hi = np.maximum(0.0, ph_hi - ph_til_hi)
    g_zeta = np.exp(-np.clip(v_bad - mb, 0., 500.)) * ((1.0 - np.exp(-np.clip(diff_hi, 0., 500.))) ** 2)
    an_zeta = basis_hi @ g_zeta
    wh_hi = (2.0 / math.pi) * (np.sin(r_hi) ** 2) * w_hi
    tail_z = math.sqrt(float(np.sum(wh_hi * (g_zeta ** 2)))) * abs(float(b4_n3[-1])) * 10.0
    lz_zeta = -(4.0 * ml + mb) + math.log(max(1e-300, float(np.sum(an_zeta * b4_n3)) + tail_z))
    Lb2_d, Zbad_d = fc.radial_l0_Lbad(beta, r_link, mult_plaq=2.0)
    L0_0, Z1_0 = fc.radial_l0_Lbad(beta, 0.0, mult_plaq=2.0)
    phi_d0 = fc.exact_phi_beta(beta, d0)
    Lb2_til = Lb2_d + math.exp(-2.0 * phi_d0) * Zbad_d
    L0_til = L0_0 + math.exp(-2.0 * phi_d0) * Z1_0
    f_lb = exact_f_lb_172b(beta)
    p_link = math.exp(math.log(max(Lb2_til, 1e-300)) + 0.5 * lz_til - 3.0 * f_lb)
    p_zeta = math.exp(math.log(max(L0_til, 1e-300)) + 0.5 * lz_zeta - 3.0 * f_lb)
    return p_link, p_zeta

def kp_2sp(pL, pP, D_LL, D_LP, D_PL, D_PP):
    aL, aP = 0.01, 0.01
    for _ in range(80):
        nL = (1.0 + D_LL)*pL*math.exp(min(aL, 20.0)) + D_LP*pP*math.exp(min(aP, 20.0))
        nP = D_PL*pL*math.exp(min(aL, 20.0)) + (1.0 + D_PP)*pP*math.exp(min(aP, 20.0))
        if nL > 5.0 or nP > 5.0: return False
        aL, aP = nL, nP
    return ((1.0 + D_LL)*pL*math.exp(aL) + D_LP*pP*math.exp(aP) <= aL + 1e-12
            and D_PL*pL*math.exp(aL) + (1.0 + D_PP)*pP*math.exp(aP) <= aP + 1e-12)

def solve_kp(fn_pass):
    lo, hi = 4.0, 35.0
    if not fn_pass(hi): return 99.9
    for _ in range(15):
        m = 0.5*(lo + hi)
        if fn_pass(m): hi = m
        else: lo = m
    return hi

print("  Testing Smooth C^2 Positive-Curvature Cap (d0, w_ramp) vs Linear Cap (w_ramp=0) at rl=0.390, p=1.60..1.80:", flush=True)
print("  (rl, d0, w_ramp, p)          | 2sp_D4 | 2sp_D12 | 2D-BR | C3_pgrad (worst)      | max(til-phi)", flush=True)
sym_masks = [
    ("6f", [1,1,1,1,1,1]), ("5f", [0,1,1,1,1,1]), ("4o", [0,0,1,1,1,1]),
    ("4a", [0,1,0,1,1,1]), ("3c", [1,0,1,0,1,0]), ("3u", [1,1,1,0,0,0]),
    ("2o", [1,1,0,0,0,0]), ("2a", [1,0,1,0,0,0]), ("1f", [1,0,0,0,0,0]), ("0f", [0,0,0,0,0,0]),
]
cfgs = [
    (0.390, 0.45, 0.00, 1.60),  # FCRT-179c baseline (13.51)
    (0.390, 0.35, 0.30, 1.60),  # C^2 smooth ramp [0.35, 0.65] -> effective slope = 0.50!
    (0.390, 0.38, 0.24, 1.60),  # C^2 smooth ramp [0.38, 0.62] -> effective slope = 0.50!
    (0.390, 0.40, 0.24, 1.60),  # C^2 smooth ramp [0.40, 0.64] -> effective slope = 0.52!
    (0.390, 0.42, 0.28, 1.60),  # C^2 smooth ramp [0.42, 0.70] -> effective slope = 0.56!
    (0.390, 0.38, 0.28, 1.80),  # C^2 smooth ramp at p=1.80!
    (0.392, 0.40, 0.26, 1.60),  # right at pi/8 = 0.3927!
]
best = None
for rl, d0, wr, pv in cfgs:
    guard()
    b2_d4 = solve_kp(lambda b: (lambda w: kp_2sp(w[0], w[1], 3, 4, 4, 4))(exact_p_weights_179c(b, rl, d0, wr)))
    b2_d12 = solve_kp(lambda b: (lambda w: kp_2sp(w[0], w[1], 12, 4, 4, 12))(exact_p_weights_179c(b, rl, d0, wr)))
    b_br = solve_kp(lambda b: (lambda w: w[0] + w[1] < 1.0/(math.e*4.5252))(exact_p_weights_179c(b, rl, d0, wr)))
    r_chk = np.linspace(d0, min(math.pi - 1e-4, 4.0*rl), 300)
    md = float(np.max(c2_cap_vec(b2_d4, r_chk, d0, wr) - fc.exact_phi_beta(b2_d4, r_chk)))
    ev, nm = pgrad_C3_audit(rl, pv, b2_d4, d0, wr, n_rand=80, n_pgrad_starts=6, n_pgrad_steps=14)
    print("  (%.3f, %.2f, %.2f, %.2f)     | %6.2f | %7.2f | %5.2f | %+7.4f (%-13s) | %+.2e" % (
        rl, d0, wr, pv, b2_d4, b2_d12, b_br, ev, nm[:13], md), flush=True)
    if ev > 0.015 and md <= 1e-12:
        if best is None or b2_d4 < best[0]:
            best = (b2_d4, b2_d12, b_br, rl, d0, wr, pv, ev, nm)

if best is not None:
    b2_d4, b2_d12, b_br, rl, d0, wr, pv, ev, nm = best
    print("\n  [64-SUBSET AUDIT OF C^2 CHAMPION (%.3f, %.2f, %.2f, %.2f) @ beta=%.2f]:" % (rl, d0, wr, pv, b2_d4), flush=True)
    min_64 = ev
    for lbl, msk in sym_masks[1:]:
        guard()
        evm, _ = pgrad_C3_audit(rl, pv, b2_d4, d0, wr, n_rand=25, n_pgrad_starts=3, n_pgrad_steps=10, face_mask=msk)
        min_64 = min(min_64, evm)
    print("  ==> C^2 CHAMPION: 2sp_D4=%.2f | 2sp_D12=%.2f | 2D-BR=%.2f | 6f=%+.4f | ALL-64 min=%+.4f!!" % (
        b2_d4, b2_d12, b_br, ev, min_64), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
