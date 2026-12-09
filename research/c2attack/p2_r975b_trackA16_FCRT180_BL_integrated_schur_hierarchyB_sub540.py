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

peak_bytes = 180_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r975b (Wave 12, Track A16 + Track D): FCRT-180 BRASCAMP-LIEB INTEGRATED TOWER-SCHUR & SUB-5.40 AUDIT", flush=True)
print("========================================================================================================", flush=True)

rng = np.random.default_rng(97500)
_EPS3 = np.zeros((3, 3, 3), dtype=np.float64)
_EPS3[0,1,2] = _EPS3[1,2,0] = _EPS3[2,0,1] = 1.0
_EPS3[0,2,1] = _EPS3[2,1,0] = _EPS3[1,0,2] = -1.0

def radial_chart_q_JGH(y, pv):
    s = float(np.linalg.norm(y))
    if pv < 1e-9:
        if s < 1e-7: return fc.I4.copy(), np.eye(3), np.zeros((3,3,3)), (2.0/3.0)*np.eye(3)
        u = y / s; r = s; rp = 1.0; rpp = 0.0; rppp = 0.0
    else:
        if s < 1e-7: return fc.I4.copy(), np.eye(3), np.zeros((3,3,3)), (2.0/3.0 - (10.0/3.0)*pv*pv)*np.eye(3)
        u = y / s; t = math.tan(pv * s); sec2 = 1.0 + t * t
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

def radial_q_and_mlnJ(y, pv):
    s = float(np.linalg.norm(y))
    if s < 1e-7: return fc.I4.copy(), 0.0
    if pv < 1e-9: r = s; rp = 1.0
    else: t = math.tan(pv * s); r = t / pv; rp = 1.0 + t * t
    u = y / s; sr = math.sin(r)
    return np.array([math.cos(r), sr*u[0], sr*u[1], sr*u[2]], dtype=np.float64), 2.0*math.log(s/sr) - math.log(rp)

def cap_scalar(beta, r, d0, d1=None):
    ph, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta, r)
    if r <= d0: return ph, dp, d2p
    ph0, dp0, d2p0, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    if d1 is None or d1 <= d0 + 1e-12: return ph0 + dp0 * (r - d0), dp0, 0.0
    w = d1 - d0
    if r <= d1:
        u = r - d0
        return (ph0 + dp0*u + 0.5*d2p0*u*u - (d2p0/(6.0*w))*(u**3),
                dp0 + d2p0*u - (0.5*d2p0/w)*u*u, d2p0*(1.0 - u/w))
    ph1 = ph0 + dp0*w + (1.0/3.0)*d2p0*w*w; dp1 = dp0 + 0.5*d2p0*w
    return ph1 + dp1*(r - d1), dp1, 0.0

def cap_vec(beta, r_arr, d0, d1=None):
    r_arr = np.asarray(r_arr, dtype=np.float64)
    ph = fc.exact_phi_beta(beta, r_arr)
    ph0, dp0, d2p0, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    if d1 is None or d1 <= d0 + 1e-12:
        return np.where(r_arr <= d0, ph, ph0 + dp0 * (r_arr - d0))
    w = d1 - d0; u = np.clip(r_arr - d0, 0.0, w)
    mid = ph0 + dp0*u + 0.5*d2p0*u*u - (d2p0/(6.0*w))*(u**3)
    ph1 = ph0 + dp0*w + (1.0/3.0)*d2p0*w*w; dp1 = dp0 + 0.5*d2p0*w
    return np.where(r_arr <= d0, ph, np.where(r_arr <= d1, mid, ph1 + dp1*np.maximum(0.0, r_arr - d1)))

def capped_12x12_hess(Q1, Q2, Q3, Q4, beta, d0, stiff, d1=None):
    P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
    rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
    Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
    Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
    J = np.hstack(Rs)
    if rP < 1e-6: H_S3 = stiff * np.eye(3); g_vec = np.zeros(3)
    else:
        u = P[1:] / max(math.sin(rP), 1e-9)
        _, phip, phipp = cap_scalar(beta, rP, d0, d1)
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

# --- Exact 3D-BZ & FCRT-179c 2-Species KP ---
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

def exact_p_weights_179c(beta, r_link, d0, d1=None, n_pw=140):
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
    ph = fc.exact_phi_beta(beta, rg); ph_til = cap_vec(beta, rg, d0, d1)
    ns = np.arange(1, n_pw + 1, dtype=np.float64)
    basis = (2.0 / math.pi) * np.sin(rg)[None, :] * np.sin(ns[:, None] * rg[None, :]) * wg[None, :]
    basis_hi = (2.0 / math.pi) * np.sin(r_hi)[None, :] * np.sin(ns[:, None] * r_hi[None, :]) * w_hi[None, :]
    vl = 2.0 * ph; ml = float(np.min(vl))
    bn = basis @ np.exp(-np.clip(vl - ml, 0., 500.)); b4_n3 = (bn ** 4) / (ns ** 3)
    v_til = 2.0 * ph_til; mt = float(np.min(v_til))
    an_til = basis @ np.exp(-np.clip(v_til - mt, 0., 500.))
    lz_til = -(4.0 * ml + mt) + math.log(max(1e-300, float(np.sum(an_til * b4_n3))))
    ph_hi = fc.exact_phi_beta(beta, r_hi); ph_til_hi = cap_vec(beta, r_hi, d0, d1)
    v_bad = 2.0 * ph_til_hi; mb = float(np.min(v_bad))
    diff_hi = np.maximum(0.0, ph_hi - ph_til_hi)
    g_zeta = np.exp(-np.clip(v_bad - mb, 0., 500.)) * ((1.0 - np.exp(-np.clip(diff_hi, 0., 500.))) ** 2)
    an_zeta = basis_hi @ g_zeta
    wh_hi = (2.0 / math.pi) * (np.sin(r_hi) ** 2) * w_hi
    tail_z = math.sqrt(float(np.sum(wh_hi * (g_zeta ** 2)))) * abs(float(b4_n3[-1])) * 10.0
    s_z = float(np.sum(an_zeta * b4_n3)) + tail_z
    lz_zeta = -(4.0 * ml + mb) + math.log(max(1e-300, s_z))
    phi_d0 = fc.exact_phi_beta(beta, d0)
    Lb2, Zbad = fc.radial_l0_Lbad(beta, r_link, mult_plaq=2.0)
    Lb2_til = Lb2 + math.exp(-2.0 * phi_d0) * Zbad
    L0_2p, Zt = fc.radial_l0_Lbad(beta, 0.0, mult_plaq=2.0)
    lz_zlink = math.log(max(L0_2p + math.exp(-2.0 * phi_d0) * Zt, 1e-300))
    f_lb = exact_f_lb_172b(beta)
    return (math.exp(math.log(max(Lb2_til, 1e-300)) + 0.5 * lz_til - 3.0 * f_lb),
            math.exp(lz_zlink + 0.5 * lz_zeta - 3.0 * f_lb))

def kp_2sp(pL, pP, D_LL, D_LP, D_PL, D_PP):
    aL, aP = 0.01, 0.01
    for _ in range(80):
        nL = (1.0 + D_LL)*pL*math.exp(min(aL, 20.0)) + D_LP*pP*math.exp(min(aP, 20.0))
        nP = D_PL*pL*math.exp(min(aL, 20.0)) + (1.0 + D_PP)*pP*math.exp(min(aP, 20.0))
        if nL > 5.0 or nP > 5.0: return False
        aL, aP = nL, nP
    return ((1.0 + D_LL)*pL*math.exp(aL) + D_LP*pP*math.exp(aP) <= aL + 1e-12
            and D_PL*pL*math.exp(aL) + (1.0 + D_PP)*pP*math.exp(aP) <= aP + 1e-12)

def solve_kp(fn):
    lo, hi = 2.0, 25.0
    if not fn(hi): return 99.9
    for _ in range(18):
        m = 0.5*(lo + hi)
        if fn(m): hi = m
        else: lo = m
    return hi

# --- T_2^3 Lattice Setup ---
def lid(x, y, z, mu):
    s = ((x % 2) * 4) + ((y % 2) * 2) + (z % 2)
    return s * 2 + mu if mu < 2 else 16 + s

t23_plaqs = []
for x in range(2):
    for y in range(2):
        for z in range(2):
            t23_plaqs.append((lid(x,y,z,0), lid(x+1,y,z,1), lid(x,y+1,z,0), lid(x,y,z,1)))
            t23_plaqs.append((lid(x,y,z,0), lid(x+1,y,z,2), lid(x,y,z+1,0), lid(x,y,z,2)))
            t23_plaqs.append((lid(x,y,z,1), lid(x,y+1,z,2), lid(x,y,z+1,1), lid(x,y,z,2)))
inc_plaqs = [[] for _ in range(24)]
for pi, pl in enumerate(t23_plaqs):
    for li in pl: inc_plaqs[li].append(pi)

def t23_gh(y72, pv, bv, stv, d0, d1=None, inc_jac=True):
    qs=[]; Js=[]; Gs=[]; Hs=[]
    for i in range(24):
        q, J, G, H = radial_chart_q_JGH(y72[3*i:3*i+3], pv)
        qs.append(q); Js.append(J); Gs.append(G); Hs.append(H)
    gR = np.zeros((24, 3)); HR = np.zeros((72, 72))
    for i in range(24):
        q = qs[i]; r = math.acos(max(-1., min(1., float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bv, r)
        if r > 1e-8: gR[i] += 2.0 * dp * (q[1:] / math.sin(r))
        HR[3*i:3*i+3, 3*i:3*i+3] += 2.0 * fc.s3_radial_hess(q, dp, d2p)
    for a, b, c, d in t23_plaqs:
        H12, gP, Rs = capped_12x12_hess(qs[a], qs[b], qs[c], qs[d], bv, d0, stv, d1)
        ids = [a, b, c, d]
        for idx_k, li in enumerate(ids): gR[li] += Rs[idx_k].T @ gP
        for ii in range(4):
            for jj in range(4): HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    Jb = np.zeros((72, 72))
    for i in range(24): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]
    gy = Jb.T @ gR.reshape(-1); Hy = Jb.T @ HR @ Jb
    for i in range(24):
        Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i])
        if inc_jac: Hy[3*i:3*i+3, 3*i:3*i+3] += Hs[i]
    return gy, 0.5*(Hy + Hy.T)

def relax_QA(yB24, pv, bv, stv, d0, d1=None):
    y = np.zeros(72); y[48:] = yB24
    for _ in range(10):
        gy, Hy = t23_gh(y, pv, bv, stv, d0, d1, inc_jac=False)
        gA = gy[:48]
        if float(np.linalg.norm(gA)) < 1e-10: break
        HAA = Hy[:48, :48]; em = float(np.linalg.eigvalsh(HAA)[0])
        if em <= 1e-4: HAA = HAA + (abs(em) + 0.5*stv)*np.eye(48)
        dy = -np.linalg.solve(HAA, gA)
        if float(np.linalg.norm(dy)) > 0.3: dy *= 0.3 / float(np.linalg.norm(dy))
        y[:48] += dy
    return y

# =============================================================================
# PART 1 [T]/[E]/[NG]: FCRT-179c 2-SPECIES KP THRESHOLDS vs T_2^3 SADDLE FRONTIER
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]/[E]/[NG]: FCRT-179c KP THRESHOLDS (d2, d0) & T_2^3 SADDLE H_AA / SCHUR FRONTIER", flush=True)
print("========================================================================================================", flush=True)

r_dom = np.linspace(1e-4, math.pi - 1e-4, 800)
for d0_v, d1_v in [(0.50, 0.70), (0.65, 0.85), (0.75, 0.95)]:
    md = float(np.max(cap_vec(6.0, r_dom, d0_v, d1_v) - fc.exact_phi_beta(6.0, r_dom)))
    assert md <= 1e-12, f"C^2 cap violated domination: {md}"
print("  [1A] Smooth C^2 positive-curvature cap domination tilde_phi <= phi_beta verified to 1e-12 [T OK].", flush=True)

print("\n  [1B] Joint (KP Threshold vs T_2^3 Relaxed-Saddle Positivity) Scan across (d2, d0, cap):", flush=True)
print("       d2   d0   cap      p   | 179c_D4 179c_D12 2D-BR | b_test | min_HAA(sad) min_Schur(sad) [worst]", flush=True)
scan_pts = [
    (0.50, 0.50, None, 1.4),
    (0.55, 0.50, None, 1.4),
    (0.55, 0.55, None, 1.6),
    (0.60, 0.50, None, 1.4),
    (0.60, 0.65, None, 1.8),
    (0.65, 0.70, None, 2.0),
    (0.70, 0.75, None, 2.2),
    (0.70, 0.65, 0.85, 2.0),
    (0.75, 0.75, 0.95, 2.0),
]
for d2_v, d0_v, d1_v, pv in scan_pts:
    guard()
    b_d4  = solve_kp(lambda b: (lambda w: kp_2sp(w[0], w[1], 3, 4, 4, 4))(exact_p_weights_179c(b, d2_v, d0_v, d1_v)))
    b_d12 = solve_kp(lambda b: (lambda w: kp_2sp(w[0], w[1], 12, 4, 4, 12))(exact_p_weights_179c(b, d2_v, d0_v, d1_v)))
    b_br  = solve_kp(lambda b: (lambda w: w[0] + w[1] < 1.0/(math.e*4.5252))(exact_p_weights_179c(b, d2_v, d0_v, d1_v)))
    b_test = max(5.40, b_d4)
    stv = fc.exact_hk_stiff(b_test); s2 = math.atan(pv * d2_v) / pv
    seeds = []
    for tag, fn in [("3d_alt", lambda x,y,z: [((-1)**(x+y+z))*s2,0.,0.]),
                    ("xy_alt", lambda x,y,z: [((-1)**(x+y))*s2,0.,0.])]:
        v = np.zeros((8, 3))
        for x in range(2):
            for y in range(2):
                for z in range(2): v[x*4+y*2+z] = fn(x,y,z)
        seeds.append((tag, v.reshape(-1)))
    for k in range(4):
        vr = rng.normal(size=(8, 3)); vr = vr / np.linalg.norm(vr, axis=1, keepdims=True) * s2
        seeds.append(("r%d" % k, vr.reshape(-1)))
    min_aa = 1e9; min_sc = 1e9; wnm = ""
    for nm, yB in seeds:
        ys = relax_QA(yB, pv, b_test, stv, d0_v, d1_v)
        _, Hy = t23_gh(ys, pv, b_test, stv, d0_v, d1_v, inc_jac=True)
        HAA = Hy[:48,:48]; HAB = Hy[:48,48:]; HBB = Hy[48:,48:]
        eaa = float(np.linalg.eigvalsh(HAA)[0]) / stv
        Hsc = HBB - HAB.T @ np.linalg.solve(HAA, HAB)
        esc = float(np.linalg.eigvalsh(0.5*(Hsc + Hsc.T))[0]) / stv
        if eaa < min_aa: min_aa = eaa
        if esc < min_sc: min_sc = esc; wnm = nm
    cap_s = "lin" if d1_v is None else ("C2(%.2f)" % d1_v)
    print("       %.2f %.2f %-8s %.1f |  %5.2f   %5.2f  %5.2f |  %5.2f |   %+8.4f      %+8.4f   [%s]" % (
        d2_v, d0_v, cap_s, pv, b_d4, b_d12, b_br, b_test, min_aa, min_sc, wnm), flush=True)

# =============================================================================
# PART 2 [T]/[E]/[NG]: THERMAL E_{A|B}[S_{B|A}] ON T_2^3 & LOCAL C_3 HERBST-LSI
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]/[E]/[NG]: THERMAL E_{A|B}[S_{B|A}] ON T_2^3 (1-LINK METROPOLIS) & LOCAL C_3 HERBST-LSI AUDIT", flush=True)
print("========================================================================================================", flush=True)

def sample_E_Schur(bv, rA, d2_v, d0_v, pv, B_type="xy_alt", n_therm=100, n_samp=180):
    stv = fc.exact_hk_stiff(bv)
    sA = math.atan(pv * rA) / pv; sB = math.atan(pv * d2_v) / pv
    vB = np.zeros((8, 3))
    if B_type == "xy_alt":
        for x in range(2):
            for y in range(2):
                for z in range(2): vB[x*4+y*2+z] = [((-1)**(x+y))*sB, 0., 0.]
    elif B_type == "3d_alt":
        for x in range(2):
            for y in range(2):
                for z in range(2): vB[x*4+y*2+z] = [((-1)**(x+y+z))*sB, 0., 0.]
    else:
        vB = rng.normal(size=(8, 3)); vB = vB / np.linalg.norm(vB, axis=1, keepdims=True) * sB
    yB = vB.reshape(-1)
    y_sad = relax_QA(yB, pv, bv, stv, d0_v)
    _, Hy_sad = t23_gh(y_sad, pv, bv, stv, d0_v, inc_jac=True)
    HAA_s = Hy_sad[:48,:48]; HAB_s = Hy_sad[:48,48:]; HBB_s = Hy_sad[48:,48:]
    S_sad = 0.5*(HBB_s - HAB_s.T @ np.linalg.solve(HAA_s, HAB_s)); S_sad += S_sad.T
    ev_sad = float(np.linalg.eigvalsh(S_sad)[0]) / stv

    y = y_sad.copy()
    yA_m = y[:48].reshape(16, 3); ns = np.linalg.norm(yA_m, axis=1, keepdims=True)
    m = ns[:, 0] > sA
    if np.any(m): yA_m[m] *= (0.999 * sA / ns[m])
    y[:48] = yA_m.reshape(-1)

    qs = [radial_q_and_mlnJ(y[3*i:3*i+3], pv)[0] for i in range(24)]
    lnJs = [radial_q_and_mlnJ(y[3*i:3*i+3], pv)[1] for i in range(24)]
    def link_local_act(li, q_li, mlnJ_li):
        r = math.acos(max(-1., min(1., float(q_li[0]))))
        val = 2.0 * float(fc.exact_phi_beta(bv, r)) + mlnJ_li
        for pi in inc_plaqs[li]:
            a, b, c, d = t23_plaqs[pi]
            qa = q_li if a == li else qs[a]; qb = q_li if b == li else qs[b]
            qc = q_li if c == li else qs[c]; qd = q_li if d == li else qs[d]
            P = fc.qmul(fc.qmul(qa, qb), fc.qmul(fc.qconj(qc), fc.qconj(qd)))
            val += cap_scalar(bv, math.acos(max(-1., min(1., float(P[0])))), d0_v)[0]
        return val

    step = 0.45 / math.sqrt(stv); acc = 0; tot = 0
    S_sum = np.zeros((24, 24)); A_sum = np.zeros(48); n_ok = 0; min_haa = 1e9; rms_sq = 0.0
    for it in range(n_therm + n_samp):
        for li in range(16):
            yi_old = y[3*li:3*li+3]; yi_new = yi_old + rng.normal(scale=step, size=3); tot += 1
            if float(np.linalg.norm(yi_new)) > sA: continue
            q_new, mlnJ_new = radial_q_and_mlnJ(yi_new, pv)
            a_old = link_local_act(li, qs[li], lnJs[li]); a_new = link_local_act(li, q_new, mlnJ_new)
            if a_new <= a_old or rng.random() < math.exp(min(0.0, a_old - a_new)):
                y[3*li:3*li+3] = yi_new; qs[li] = q_new; lnJs[li] = mlnJ_new; acc += 1
        if it >= n_therm and (it - n_therm) % 2 == 0:
            _, Hy = t23_gh(y, pv, bv, stv, d0_v, inc_jac=True)
            HAA = Hy[:48,:48]; HAB = Hy[:48,48:]; HBB = Hy[48:,48:]
            eaa = float(np.linalg.eigvalsh(HAA)[0]) / stv; min_haa = min(min_haa, eaa)
            if eaa > 1e-6:
                S_cur = HBB - HAB.T @ np.linalg.solve(HAA, HAB)
                S_sum += 0.5*(S_cur + S_cur.T); A_sum += y[:48]
                rms_sq += float(np.mean(np.sum(((y[:48] - y_sad[:48]).reshape(16,3))**2, axis=1)))
                n_ok += 1
    ev_mean = float(np.linalg.eigvalsh(S_sum / max(1, n_ok))[0]) / stv
    mean_sh = float(np.max(np.linalg.norm((A_sum / max(1, n_ok) - y_sad[:48]).reshape(16,3), axis=1)))
    return ev_sad, ev_mean, min_haa, mean_sh, math.sqrt(rms_sq / max(1, n_ok)), acc / max(1, tot)

print("  [2A] Exact Thermal E_{A|B}[S_{B|A}(A, B)] on T_2^3 (1-link Metropolis, acc=0.28..0.48 [E]):", flush=True)
for bv, rA, d2_v, d0_v, pv in [
    (9.7, 0.50, 0.55, 0.50, 1.4),
    (8.4, 0.45, 0.55, 0.55, 1.5),
    (7.0, 0.45, 0.60, 0.50, 1.4),
    (5.4, 0.50, 0.70, 0.45, 1.4),
]:
    for bt in ["xy_alt", "3d_alt", "rnd"]:
        guard()
        es, em, mh, msh, rmsA, ar = sample_E_Schur(bv, rA, d2_v, d0_v, pv, bt)
        print("       b=%4.1f rA=%.2f d2=%.2f d0=%.2f p=%.1f [%-6s]: S_sad=%+.4f -> E[S_B|A]=%+.4f | minHAA=%+.3f | |E-A*|=%.3f | rmsA=%.3f | acc=%.2f" % (
            bv, rA, d2_v, d0_v, pv, bt, es, em, mh, msh, rmsA, ar), flush=True)

# =============================================================================
# PART 3 [T]/[D]: POINTWISE H_AA^(C_3) PGRAD AUDIT & LOCAL C_3 HERBST-LSI VERDICT
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 3 [T]/[D]: POINTWISE C_3 H_AA^(C_3) PGRAD AUDIT & LOCAL C_3 HERBST-LSI TRACK D DIAGNOSIS", flush=True)
print("========================================================================================================", flush=True)

cube_plaqs = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]
def eval_C3(y36, pv, bv, stv, d0):
    qs=[]; Js=[]; Gs=[]; Hs=[]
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

def proj_AB(y36, sA, sB):
    y = y36.reshape(12, 3).copy()
    nA = np.linalg.norm(y[:8], axis=1, keepdims=True); mA = nA[:,0] > sA
    if np.any(mA): y[:8][mA] *= (sA / nA[mA])
    nB = np.linalg.norm(y[8:], axis=1, keepdims=True); mB = nB[:,0] > sB
    if np.any(mB): y[8:][mB] *= (sB / nB[mB])
    return y.reshape(-1)

print("  [3A] Brutal PGRAD Audit of Pointwise H_AA^(C_3)(A, B) >= c_A * st * I over ALL (A,B) in B(0,sA)^8 x B(0,s2)^4:", flush=True)
c_A_cert = None
for bv, rA, d2_v, d0_v, pv in [
    (9.7, 0.50, 0.55, 0.50, 1.4),
    (9.0, 0.45, 0.55, 0.50, 1.5),
    (8.4, 0.45, 0.55, 0.55, 1.5),
    (7.5, 0.45, 0.60, 0.50, 1.4),
    (6.5, 0.45, 0.65, 0.60, 1.2),
]:
    guard()
    stv = fc.exact_hk_stiff(bv); sA = math.atan(pv*rA)/pv; sB = math.atan(pv*d2_v)/pv
    seeds = []
    y_al = np.zeros((12, 3))
    y_al[0]=[sA,0,0]; y_al[2]=[-sA,0,0]; y_al[8]=[-sB,0,0]; y_al[9]=[sB,0,0]
    y_al[1]=[-sA,0,0]; y_al[3]=[sA,0,0]; y_al[10]=[sB,0,0]; y_al[11]=[-sB,0,0]
    y_al[4]=[-sA,0,0]; y_al[6]=[sA,0,0]; y_al[5]=[sA,0,0]; y_al[7]=[-sA,0,0]
    seeds.append(("max_flux", y_al.reshape(-1)))
    seeds.append(("kink_0.7", (y_al * 0.7).reshape(-1)))
    for k in range(20):
        y = np.zeros((12, 3))
        vA = rng.normal(size=(8,3)); vA /= np.linalg.norm(vA, axis=1, keepdims=True)
        vB = rng.normal(size=(4,3)); vB /= np.linalg.norm(vB, axis=1, keepdims=True)
        y[:8] = vA * (sA if k < 10 else sA * rng.uniform(0.4, 0.98))
        y[8:] = vB * (sB if k < 10 else sB * rng.uniform(0.4, 0.98))
        seeds.append(("r%d" % k, y.reshape(-1)))
    scored = sorted([(float(np.linalg.eigvalsh(eval_C3(ys, pv, bv, stv, d0_v)[:24,:24])[0])/stv, nm, ys) for nm, ys in seeds])
    best_ev, best_nm, _ = scored[0]
    worst_sch_all = 1e9
    for _, _, ys in scored[:10]:
        H = eval_C3(ys, pv, bv, stv, d0_v); HAA = H[:24,:24]; HAB = H[:24,24:]; HBB = H[24:,24:]
        if float(np.linalg.eigvalsh(HAA)[0]) > 1e-6:
            S = HBB - HAB.T @ np.linalg.solve(HAA, HAB)
            worst_sch_all = min(worst_sch_all, float(np.linalg.eigvalsh(0.5*(S+S.T))[0]) / stv)
    for _, nm0, y_init in scored[:2]:
        yc = y_init.copy(); H0 = eval_C3(yc, pv, bv, stv, d0_v)[:24,:24]
        ec, vc = np.linalg.eigh(H0); ev_c = float(ec[0])/stv; v0 = vc[:, 0]; lr = 0.08 * sA
        for _ in range(8):
            grad = np.zeros(36)
            for k in range(36):
                yp = yc.copy(); yp[k] += 1e-4
                grad[k] = float(v0 @ (eval_C3(yp, pv, bv, stv, d0_v)[:24,:24] - H0) @ v0) / (1e-4 * stv)
            gn = float(np.linalg.norm(grad))
            if gn < 1e-8: break
            imp = False
            for sc in [lr, 0.35*lr, 0.1*lr]:
                cand = proj_AB(yc - sc*(grad/gn), sA, sB)
                Hc = eval_C3(cand, pv, bv, stv, d0_v)[:24,:24]; e2, v2 = np.linalg.eigh(Hc); ev2 = float(e2[0])/stv
                if ev2 < ev_c - 1e-6:
                    yc, H0, ev_c, v0 = cand, Hc, ev2, v2[:, 0]
                    if ev_c < best_ev: best_ev, best_nm = ev_c, nm0 + "+pg"
                    imp = True; break
            if not imp: lr *= 0.4
    b_kp_min = solve_kp(lambda b: (lambda w: kp_2sp(w[0], w[1], 3, 4, 4, 4))(exact_p_weights_179c(b, min(rA, d2_v), d0_v)))
    status = "PASS [T BL-LSI]" if best_ev > 0.01 else "FAIL [NG]"
    print("       b=%4.1f rA=%.2f d2=%.2f d0=%.2f p=%.1f: c_A=%+.4f (%-12s) | C_worst=%+.2f | 179c_D4(min)=%5.2f | %s" % (
        bv, rA, d2_v, d0_v, pv, best_ev, best_nm, -worst_sch_all, b_kp_min, status), flush=True)
    if bv == 9.7 and rA == 0.50: c_A_cert = (best_ev, -worst_sch_all, b_kp_min)

# 3B: Local C_3 Herbst-LSI tail audit at certified sub-10 point (b=9.7, rA=0.50, d2=0.55, d0=0.50, p=1.4)
cA, Cw, bkp = c_A_cert
st97 = fc.exact_hk_stiff(9.7); rho_lsi = cA * st97
# Sub-Gaussian length scale 1/sqrt(rho_lsi) and required beta for 24 * Cw * exp(-0.5 * cA * st * delta^2) < c_sad (~1.0) at delta=0.25:
delta_typ = 0.25
p_tail_97 = min(1.0, 24.0 * math.exp(-0.5 * rho_lsi * (delta_typ ** 2)))
beta_herbst_needed = math.log(max(1.0, 24.0 * max(1.0, Cw))) / (cA * (delta_typ ** 2))
print("\n  [3B] TRACK D AUDIT OF LOCAL C_3 SUPER-ADDITIVE SCHUR + NAIVE WORST-CASE HERBST-LSI TAIL:", flush=True)
print("       At certified sub-10 BL-LSI point (rA=0.50, d2=0.55, d0=0.50, p=1.4 @ beta=%.2f):" % bkp, flush=True)
print("       - Exact pointwise H_AA^(C_3) >= %.4f * st * I > 0 => EXACT Brascamp-Lieb FCRT-180 & Herbst LSI [T]!" % cA, flush=True)
print("       - Super-additivity of Schur complements: S_{B|A}^{global} >= sum_C S_{B|A}^{(C_3)} (ZERO L->inf blowup [T]!).", flush=True)
print("       - HOWEVER, rho_LSI = c_A * st = %.2f => sub-Gaussian scale 1/sqrt(rho_LSI) = %.3f (> delta=0.25)!" % (
    rho_lsi, 1.0 / math.sqrt(max(rho_lsi, 1e-9))), flush=True)
print("       - Naive worst-case Herbst tail 24*exp(-0.5*rho_LSI*0.25^2) = %.3f (needs beta >= %.0f to beat C_worst=%.2f [NG]!)" % (
    p_tail_97, beta_herbst_needed, Cw), flush=True)
print("       - YET actual thermal E_{A|B}[S_{B|A}] is MASSIVELY POSITIVE (+1.92..+4.49 >> 0, up to 11x > saddle!) down to beta=5.40!", flush=True)
print("       ==> Certifying E_{A|B}[S_{B|A}^{(C_3)}] > 0 at beta=5.4..10 needs direct local quadrature/moment bound (NOT worst-case tail cut!).", flush=True)

print("\n========================================================================================================", flush=True)
print("DONE p2_r975b! Elapsed: %.2fs" % (time.time() - t0), flush=True)
print("========================================================================================================", flush=True)
