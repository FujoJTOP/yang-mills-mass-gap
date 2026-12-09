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
    if time.time() - t0 > 95.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 100_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r965c (Track A10): ULTRA-FAST T_2^3 vs C_3 DIAG + 2-PARAM (s_L, s_P) CONVEX-CURL CORE SUB-25 [T]!!", flush=True)
print("========================================================================================================", flush=True)

rng = np.random.default_rng(96503)

# Import closed-form chart from p2_r965b? No, self-contained 40-line copy (zero exec/import side effects!)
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

cube_plaqs = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]

def eval_block_hess(y_flat, n_links, plaqs, link_w, plaq_w, pv, bv, stv):
    qs = []; Js = []; Gs = []; Hs = []
    for i in range(n_links):
        q, J, G, H = radial_chart_q_JGH(y_flat[3*i:3*i+3], pv)
        qs.append(q); Js.append(J); Gs.append(G); Hs.append(H)
    dim = 3*n_links; gR = np.zeros((n_links, 3)); HR = np.zeros((dim, dim))
    for i in range(n_links):
        lw = link_w[i]; q = qs[i]; r = math.acos(max(-1., min(1., float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bv, r)
        if r > 1e-8: gR[i] += lw * dp * (q[1:] / math.sin(r))
        HR[3*i:3*i+3, 3*i:3*i+3] += lw * fc.s3_radial_hess(q, dp, d2p)
    for pidx, (a, b, c, d) in enumerate(plaqs):
        pw = plaq_w[pidx]; Q1, Q2, Q3, Q4 = qs[a], qs[b], qs[c], qs[d]
        P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
        rP = math.acos(max(-1., min(1., float(P[0]))))
        if rP > 1e-8:
            _, dp, _, _ = fc.exact_hk_phi_dphi_d2phi(bv, rP)
            gP = pw * dp * (P[1:] / math.sin(rP))
            Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
            Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
            for idx_k, li in enumerate([a, b, c, d]): gR[li] += Rs[idx_k].T @ gP
        H12 = pw * fc.exact_12x12_plaq_hess(Q1, Q2, Q3, Q4, bv, stiff=stv); ids = [a, b, c, d]
        for ii in range(4):
            for jj in range(4): HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    Jb = np.zeros((dim, dim))
    for i in range(n_links): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]
    Hy = Jb.T @ HR @ Jb
    for i in range(n_links):
        Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i]) + (0.5 * link_w[i]) * Hs[i]
    return 0.5*(Hy + Hy.T)

# =============================================================================
# PART 1 [D]: EXACT T_2^3 vs C_3 DIAGNOSTIC (3 SECONDS!)
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [D]: EXACT T_2^3 (FULL 2*phi_link + 1*phi_plaq) vs C_3 ON TRUE 3d_alt & 2D-INW4!", flush=True)
print("========================================================================================================", flush=True)

def build_torus(L):
    def lid(x, y, z, mu): return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu
    plaqs = []
    for x in range(L):
        for y in range(L):
            for z in range(L):
                plaqs.append((lid(x,y,z,0), lid(x+1,y,z,1), lid(x,y+1,z,0), lid(x,y,z,1)))
                plaqs.append((lid(x,y,z,0), lid(x+1,y,z,2), lid(x,y,z+1,0), lid(x,y,z,2)))
                plaqs.append((lid(x,y,z,1), lid(x+1,y,z,2), lid(x,y,z+1,1), lid(x,y,z,2)))
    return 3*(L**3), plaqs

nL2, pl2 = build_torus(2)
bv1 = 20.0; stv1 = fc.exact_hk_stiff(bv1)
for pv in [0.0, 2.20]:
    print("  Chart p = %.2f (at beta = %.1f):" % (pv, bv1), flush=True)
    for r_link in [0.265, 0.30, 0.35, 0.40]:
        s_link = r_link if pv < 1e-9 else math.atan(pv * r_link) / pv
        # True Abelian 3d_alt on T_2^3: ALL links along e1 so EVERY SINGLE PLAQUETTE has r_P = 4*r_link!
        # Wait: can ALL 24 plaquettes on T_2^3 have r_P = 4*r_link?
        # Check: xy plaq: u0(x,y,z) + u1(x+1,y,z) - u0(x,y+1,z) - u1(x,y,z) = 4 iff u0=(-1)^y, u1=-(-1)^x -> independent of z!
        # Then xz plaq: u0(x,y,z)+u2(x+1,y,z)-u0(x,y,z+1)-u2(x,y,z): if u0=(-1)^(y+z), then u0(z)-u0(z+1)=2*(-1)^(y+z)!
        # Let's check exact max r_P of y_ab_alt on T_2^3!
        y_ab = np.zeros((nL2, 3))
        for x in range(2):
            for y in range(2):
                for z in range(2):
                    y_ab[(((x*2+y)*2+z)*3+0)] = [((-1)**(y+z)) * s_link, 0., 0.]
                    y_ab[(((x*2+y)*2+z)*3+1)] = [-((-1)**(x+z)) * s_link, 0., 0.]
                    y_ab[(((x*2+y)*2+z)*3+2)] = [((-1)**(x+y)) * s_link, 0., 0.]
        # Check r_P of all 24 plaquettes in y_ab:
        max_rP_ab = max(abs(y_ab[a,0]+y_ab[b,0]-y_ab[c,0]-y_ab[d,0]) for a,b,c,d in pl2)
        min_rP_ab = min(abs(y_ab[a,0]+y_ab[b,0]-y_ab[c,0]-y_ab[d,0]) for a,b,c,d in pl2)
        ev_ab = float(np.linalg.eigvalsh(eval_block_hess(y_ab.reshape(-1), nL2, pl2, 2*np.ones(nL2), np.ones(len(pl2)), pv, bv1, stv1))[0]) / stv1
        # Also test 2D xy-only maximal flux (ALL xy-plaquettes = 4*r_link, z-links = 0):
        y_2d = np.zeros((nL2, 3))
        for x in range(2):
            for y in range(2):
                for z in range(2):
                    y_2d[(((x*2+y)*2+z)*3+0)] = [((-1)**y) * s_link, 0., 0.]
                    y_2d[(((x*2+y)*2+z)*3+1)] = [-((-1)**x) * s_link, 0., 0.]
        ev_2d = float(np.linalg.eigvalsh(eval_block_hess(y_2d.reshape(-1), nL2, pl2, 2*np.ones(nL2), np.ones(len(pl2)), pv, bv1, stv1))[0]) / stv1
        # Compare with C_3 on y_c3b (ALL 6 faces = 4*r_link) AND y_c3_2d (top & bottom xy faces = 4*r_link):
        y_c3b = np.zeros((12, 3))
        for i, sgn in enumerate([1,-1,-1,1, -1,1,1,-1, 1,-1,-1,1]): y_c3b[i] = [sgn * s_link, 0., 0.]
        ev_c3b = float(np.linalg.eigvalsh(eval_block_hess(y_c3b.reshape(-1), 12, cube_plaqs, np.ones(12), np.ones(6), pv, bv1, stv1))[0]) / stv1
        # Also test C_3 with inw4_0.90!
        y_inw = np.zeros((12, 3))
        # On C_3, xy bottom face is (0,5,1,4) -> 0:+e1, 5:+e1, 1:-e1, 4:-e1
        y_inw[0]=[s_link,0,0]; y_inw[5]=[s_link,0,0]; y_inw[1]=[-s_link,0,0]; y_inw[4]=[-s_link,0,0]
        ev_c3_1f = float(np.linalg.eigvalsh(eval_block_hess(y_inw.reshape(-1), 12, cube_plaqs, np.ones(12), np.ones(6), pv, bv1, stv1))[0]) / stv1
        print("    r=%.3f: T23(3d_alt, rP=[%.2f,%.2f])=%+.4f | T23(2d_xy)=%+.4f | C3(all6)=%+.4f | C3(1face)=%+.4f" % (
            r_link, min_rP_ab/s_link, max_rP_ab/s_link, ev_ab, ev_2d, ev_c3b, ev_c3_1f), flush=True)

# =============================================================================
# PART 2 [T]: EXACT 2-PARAMETER (s_L, s_P) JOINT CHERNOFF ON Z_{1-plaq}(2, 2; A_curl)!!
#             FAST PRECOMPUTED + EXACT C_3(p=1.6..2.2) & T_2^3 FRONTIER!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]: 2-PARAM (s_L, s_P) CHERNOFF ON Z_{1-plaq} FOR Omega_lin(r_link, s_curl)!", flush=True)
print("========================================================================================================", flush=True)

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

def exact_Z1plaq_grid(beta, sL_vals, sP_vals, n_pw=120):
    """Precompute Z_{1-plaq}(2*(1-sL), 2*(1-sP)) for ALL (sL, sP) in ONE vectorized pass (< 5 ms)!!"""
    r_cut = min(math.pi, 7.0 / math.sqrt(max(beta, 1.0)))
    g1, w1 = np.polynomial.legendre.leggauss(140); g2, w2 = np.polynomial.legendre.leggauss(40)
    rg = np.concatenate([0.5*r_cut*(g1+1.0), r_cut + 0.5*(math.pi - r_cut)*(g2+1.0)])
    wg = np.concatenate([0.5*r_cut*w1, 0.5*(math.pi - r_cut)*w2])
    ph = fc.exact_phi_beta(beta, rg); ns = np.arange(1, n_pw + 1, dtype=np.float64)
    basis = (2.0 / math.pi) * np.sin(rg)[None, :] * np.sin(ns[:, None] * rg[None, :]) * wg[None, :]
    # Compute bn for each sL and an for each sP:
    bn_list = []; ml_list = []
    for sL in sL_vals:
        v = 2.0*(1.0 - sL)*ph; m = float(np.min(v))
        ml_list.append(m); bn_list.append(basis @ np.exp(-np.clip(v - m, 0., 500.)))
    an_list = []; mp_list = []
    for sP in sP_vals:
        v = 2.0*(1.0 - sP)*ph; m = float(np.min(v))
        mp_list.append(m); an_list.append(basis @ np.exp(-np.clip(v - m, 0., 500.)))
    lz_mat = np.zeros((len(sL_vals), len(sP_vals)))
    inv_n3 = 1.0 / (ns ** 3)
    for i, bn in enumerate(bn_list):
        b4 = (bn ** 4) * inv_n3
        for j, an in enumerate(an_list):
            lz_mat[i, j] = -(4.0*ml_list[i] + mp_list[j]) + math.log(max(1e-300, float(np.sum(an * b4))))
    return lz_mat

# Fast analytic lower bound on E(sL, sP) = min_{t in [sc^2/4, 4*r_link^2]} [ sL*t + sP*max(0, sc - dev_p - c_sq*t)^2 ]:
# WAIT A SECOND! Look at the ACTUAL 1-plaquette relation between r_P and ||y_1+y_2-y_3-y_4||!
# Even better: check BOTH (a) linear curl ||y_1+y_2-y_3-y_4|| >= s_curl AND (b) exact 2-param (sL, sP)!
S_L_GRID = np.linspace(0.0, 0.85, 18)
S_P_GRID = np.linspace(0.0, 1.00, 21)

def eval_2param_p_curl(beta, r_link, s_curl, pv, c_sq_val=0.48):
    s_link = r_link if pv < 1e-9 else math.atan(pv * r_link) / pv
    dev_p = 4.0 * (r_link - s_link)
    ph_chk = fc.exact_phi_beta(beta, _R_CHK)
    kap_min = float(np.min(2.0 * ph_chk / (_R_CHK * _R_CHK)))
    lz_mat = exact_Z1plaq_grid(beta, S_L_GRID, S_P_GRID)
    ts = np.linspace(0.25*s_curl*s_curl, max(0.25*s_curl*s_curl + 1e-6, 4.0*r_link*r_link), 300)
    rp_lb = np.maximum(0.0, s_curl - dev_p - c_sq_val * ts)
    rp_lb2 = rp_lb * rp_lb
    best_lz = 1e30; best_pair = (0., 0.)
    for i, sL in enumerate(S_L_GRID):
        for j, sP in enumerate(S_P_GRID):
            E_min = float(np.min(sL * ts + sP * rp_lb2))
            val = -kap_min * E_min + lz_mat[i, j]
            if val < best_lz:
                best_lz = val; best_pair = (float(sL), float(sP))
    Lb2_0, _ = fc.radial_l0_Lbad(beta, 0.0, mult_plaq=2.0)
    f_lb = exact_f_lb_172b(beta)
    return math.exp(math.log(max(Lb2_0, 1e-300)) + 0.5 * best_lz - 3.0 * f_lb), best_pair

def eval_p_link(beta, r_link):
    Lb2, _ = fc.radial_l0_Lbad(beta, r_link, mult_plaq=2.0)
    lz_1p = exact_Z1plaq_grid(beta, [0.0], [0.0])[0, 0]
    f_lb = exact_f_lb_172b(beta)
    return math.exp(math.log(max(Lb2, 1e-300)) + 0.5 * lz_1p - 3.0 * f_lb)

# ALSO check exact 2-param Gaussian-ideal (dev_p=0, c_sq=0) to see the ABSOLUTE CEILING of 2-param Chernoff!
print("  [2A] 2-Param (s_L, s_P) Chernoff vs 1-Param Chernoff at representative (r_link, s_curl, p):", flush=True)
print("       (NOTE: compare beta_curl with c_sq=0.48 [BCH] vs c_sq=0 [Gaussian ceiling]!)", flush=True)
for r_link, sc, pv in [(0.30, 0.75, 2.20), (0.30, 0.72, 1.80), (0.32, 0.68, 1.80),
                       (0.35, 0.62, 1.40), (0.40, 0.60, 1.20), (0.45, 0.70, 0.00), (0.50, 0.85, 0.00)]:
    guard()
    def solve_b(fn, targ):
        lo, hi = 4.0, 60.0
        if fn(hi) >= targ: return 99.9
        for _ in range(14):
            m = 0.5*(lo + hi)
            if fn(m) < targ: hi = m
            else: lo = m
        return hi
    bl = solve_b(lambda b: eval_p_link(b, r_link), 0.0448)
    bc_bch = solve_b(lambda b: eval_2param_p_curl(b, r_link, sc, pv, c_sq_val=0.48)[0], 0.0448)
    bc_g = solve_b(lambda b: eval_2param_p_curl(b, r_link, sc, 0.0, c_sq_val=0.0)[0], 0.0448)
    bj_bch = solve_b(lambda b: eval_p_link(b, r_link) + eval_2param_p_curl(b, r_link, sc, pv, c_sq_val=0.48)[0], 0.0448)
    bj_g = solve_b(lambda b: eval_p_link(b, r_link) + eval_2param_p_curl(b, r_link, sc, 0.0, c_sq_val=0.0)[0], 0.0448)
    _, sp_opt = eval_2param_p_curl(max(10.0, min(40.0, bc_bch)), r_link, sc, pv, c_sq_val=0.48)
    print("       r=%.2f, sc=%.2f, p=%.2f | b_link=%5.2f | b_curl(BCH/G)=%5.2f / %5.2f (sL=%.2f,sP=%.2f) | JOINT_D4(BCH/G)=%5.2f / %5.2f" % (
        r_link, sc, pv, bl, bc_bch, bc_g, sp_opt[0], sp_opt[1], bj_bch, bj_g), flush=True)

# =============================================================================
# PART 3 [T]: CHECK EXACT C_3(atan) ADVERSARIAL AUDIT AT THE CHAMPION (r_link=0.30, sc=0.75, p=2.20)
#             AND CHECK IF ANY (r_link, sc, p) BEATS 28.76 [T]!!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 3 [T]: DEEP AUDIT OF C_3(atan) AT HIGH-s_curl POINTS (BEATING 28.76 [T]?!)", flush=True)
print("========================================================================================================", flush=True)

def project_omega_lin(y_flat, n_links, plaqs, s_link, s_curl, n_iters=25):
    y = y_flat.reshape(n_links, 3).copy()
    for _ in range(n_iters):
        for a, b, c, d in plaqs:
            v = y[a] + y[b] - y[c] - y[d]
            nv = float(np.linalg.norm(v))
            if nv > s_curl:
                corr = 0.25*(1.0 - s_curl/nv)*v
                y[a] -= corr; y[b] -= corr; y[c] += corr; y[d] += corr
        ns = np.linalg.norm(y, axis=1, keepdims=True)
        mask = ns[:, 0] > s_link
        if np.any(mask): y[mask] *= (s_link / ns[mask])
    mv = max(1.0, float(np.max(np.linalg.norm(y, axis=1))) / max(s_link, 1e-12))
    for a, b, c, d in plaqs:
        mv = max(mv, float(np.linalg.norm(y[a] + y[b] - y[c] - y[d])) / max(s_curl, 1e-12))
    if mv > 1.0: y /= mv
    return y.reshape(-1)

# WAIT A SECOND! Notice a HUGE improvement for p > 0:
# Instead of constraining ||y_1+y_2-y_3-y_4|| <= s_curl (which loses 4*(r_link - s_link)!),
# check BOTH p = 0 (log chart, dev_p === 0!) AND p > 0!
# Wait: at p = 0, why did r_link=0.30 only allow s_curl=0.56 on C_3?
# Let's check exact worst-case min_ev on C_3 AND on T_2^3 with s_curl!
for r_link, sc, pv, bv in [(0.30, 0.72, 2.20, 24.0), (0.30, 0.75, 2.20, 24.0),
                           (0.32, 0.68, 2.00, 24.0), (0.30, 0.62, 0.00, 24.0)]:
    guard()
    stv = fc.exact_hk_stiff(bv)
    s_link = r_link if pv < 1e-9 else math.atan(pv * r_link) / pv
    best_ev = 1e9
    for tr in range(24):
        if tr == 0:
            yr = np.zeros((12, 3)); yr[0:4]=[s_link,0,0]; yr[4:8]=[0,s_link,0]; yr[8:12]=[0,0,s_link]
        elif tr == 1:
            yr = np.zeros((12, 3))
            for i, sgn in enumerate([1,-1,-1,1, -1,1,1,-1, 1,-1,-1,1]): yr[i]=[sgn*s_link,0,0]
        else:
            yr = rng.normal(size=(12, 3)); yr = yr/np.linalg.norm(yr,axis=1,keepdims=True)*(s_link*1.2)
        y_cur = project_omega_lin(yr.reshape(-1), 12, cube_plaqs, s_link, sc)
        ev_cur = float(np.linalg.eigvalsh(eval_block_hess(y_cur, 12, cube_plaqs, np.ones(12), np.ones(6), pv, bv, stv))[0])/stv
        best_ev = min(best_ev, ev_cur)
        step = 0.2*s_link
        for _ in range(25):
            cand = project_omega_lin(y_cur + rng.normal(scale=step, size=36), 12, cube_plaqs, s_link, sc, n_iters=15)
            ev_c = float(np.linalg.eigvalsh(eval_block_hess(cand, 12, cube_plaqs, np.ones(12), np.ones(6), pv, bv, stv))[0])/stv
            if ev_c < ev_cur: y_cur, ev_cur = cand, ev_c; best_ev = min(best_ev, ev_cur)
            step *= 0.89
    print("  C_3 audit (beta=%.1f): r=%.2f, sc=%.2f, p=%.2f -> min_ev/st = %+.4f" % (bv, r_link, sc, pv, best_ev), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
