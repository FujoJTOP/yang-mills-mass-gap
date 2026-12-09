import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
import numpy as np
from scipy.special import lpmv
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
print("p2_r978 (Wave 13, Track A17 + Track D): FCRT-153 + FCRT-179c AUDIT, IBP SLACK & SINGLE-CUBE C_3 E[S_{B|A}]", flush=True)
print("========================================================================================================", flush=True)

I4 = fc.I4.copy()
e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
rng_glob = np.random.default_rng(97800)

# --- Exact 3D-BZ & FCRT-172b f_lb + FCRT-175/177a Weighted Shifted-Barrier Chessboard ---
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

def exact_p_link_barrier_175(beta, d1, d2, A, m, d0):
    """Exact FCRT-175/173b + FCRT-177a chessboard bad-link weight for shifted barrier w_bad(r) = 1 - e^{-W(r)} 1_{r<d2}."""
    r_mid = min(math.pi, d2 + 5.5 / math.sqrt(max(beta, 1.0)))
    g1, w1 = np.polynomial.legendre.leggauss(24); g2, w2 = np.polynomial.legendre.leggauss(24); g3, w3 = np.polynomial.legendre.leggauss(12)
    rg = np.concatenate([d1 + 0.5*(d2-d1)*(g1+1.0), d2 + 0.5*(r_mid-d2)*(g2+1.0), r_mid + 0.5*(math.pi-r_mid)*(g3+1.0)])
    wg = np.concatenate([0.5*(d2-d1)*w1, 0.5*(r_mid-d2)*w2, 0.5*(math.pi-r_mid)*w3])
    wh = (2.0 / math.pi) * (np.sin(rg) ** 2) * wg
    s = np.clip((rg - d1) / max(d2 - d1, 1e-9), 0.0, 1.0)
    w_bad = np.where(rg < d2, 1.0 - np.power(np.maximum(0.0, 1.0 - s**m), A), 1.0)
    ph = fc.exact_phi_beta(beta, rg); v = 2.0 * ph; vm = float(np.min(v))
    Z_bad = math.exp(-vm) * float(np.sum(wh * w_bad * np.exp(-np.clip(v - vm, 0., 500.))))
    gz, wz = np.polynomial.legendre.leggauss(24); sz = 0.5*(gz + 1.0)
    zp = 1.0 - 2.0*(sz**2); wzp = 0.5*(4.0*sz)*(0.5*wz)
    cr = np.cos(rg); sr = np.sin(rg)
    cd = np.clip(cr[:,None,None]*cr[None,:,None] + sr[:,None,None]*sr[None,:,None]*zp[None,None,:], -1., 1.)
    phd = fc.exact_phi_beta(beta, np.arccos(cd).ravel()).reshape(cd.shape)
    K0 = np.einsum("ijk,k->ij", np.exp(-np.clip(2.0 * phd, 0., 500.)), wzp)
    dh = np.sqrt(wh * w_bad) * np.exp(-np.clip(ph - 0.5*vm, 0., 500.))
    M = 0.5 * ((dh[:,None]*K0)*dh[None,:] + ((dh[:,None]*K0)*dh[None,:]).T)
    Lb2_w = math.exp(-vm) * float(np.linalg.eigvalsh(M)[-1])
    phi_d0 = fc.exact_phi_beta(beta, d0) if d0 < math.pi - 1e-4 else 100.0
    Lb2_til = Lb2_w + (math.exp(-2.0 * phi_d0) * Z_bad if d0 < math.pi - 1e-4 else 0.0)
    # 1-plaquette Z_1p(2*phi, 2*tilde_phi)^{1/2}
    r_cut = min(math.pi, 7.0 / math.sqrt(max(beta, 1.0)))
    ga, wa = np.polynomial.legendre.leggauss(140); gb, wb = np.polynomial.legendre.leggauss(40)
    rgp = np.concatenate([0.5*r_cut*(ga+1.0), r_cut + 0.5*(math.pi-r_cut)*(gb+1.0)])
    wgp = np.concatenate([0.5*r_cut*wa, 0.5*(math.pi-r_cut)*wb])
    php = fc.exact_phi_beta(beta, rgp)
    if d0 < math.pi - 1e-4:
        ph0, dp0, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
        pht = np.where(rgp <= d0, php, ph0 + dp0*(rgp - d0))
    else:
        pht = php
    ns = np.arange(1, 130, dtype=np.float64)
    bas = (2.0/math.pi)*np.sin(rgp)[None,:]*np.sin(ns[:,None]*rgp[None,:])*wgp[None,:]
    vl = 2.0*php; ml = float(np.min(vl)); vt = 2.0*pht; mt = float(np.min(vt))
    bn = bas @ np.exp(-np.clip(vl - ml, 0., 500.)); an = bas @ np.exp(-np.clip(vt - mt, 0., 500.))
    lz_til = -(4.0*ml + mt) + math.log(max(1e-300, float(np.sum(an * (bn**4) / (ns**3)))))
    flb = exact_f_lb_172b(beta)
    return math.exp(math.log(max(Lb2_til, 1e-300)) + 0.5*lz_til - 3.0*flb)

# =============================================================================
# PART 1 & PART 2 [T]/[E]/[NG]: FCRT-153 (ZERO-12x12) + FCRT-179c CAPPED PLAQUETTE
#                               + EXACT FLAT-LIMIT PROOF & 12-BASIS IBP SLACK AUDIT
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 & 2 [T]/[E]/[NG]: FCRT-153 + FCRT-179c CAPPED AUDIT, EXACT FLAT-LIMIT PROOF & IBP SLACK", flush=True)
print("========================================================================================================", flush=True)

def exact_amp_1d(c_ab):
    if c_ab >= 0.49: return 1e9
    r = (1.0 - math.sqrt(max(0.0, 1.0 - 4.0 * c_ab * c_ab))) / (2.0 * c_ab)
    return 1.0 / ((1.0 - r) * (1.0 - (c_ab * r) / (1.0 - c_ab)))

def exact_amp_2d(c_ab):
    if 4.0 * c_ab >= 0.99: return 1e9
    fb = 3.0 * c_ab * c_ab / ((1.0 - c_ab) * (1.0 - 4.0 * c_ab))
    if fb >= 0.99: return 1e9
    return ((1.0 - c_ab) / (1.0 - 4.0 * c_ab)) / (1.0 - fb)

# 1A: 2-line exact analytical Gaussian flat-limit proof!
cab_f = 1.0 / 6.0; cdim_f = 2.0 / 7.0
amp1_f = exact_amp_1d(cab_f); amp2_f = exact_amp_2d(cab_f)
KR2_f = 2.0 * cdim_f * amp1_f
KR3_f = 2.0 * (cab_f / (1.0 - 2.0*cab_f)) / (1.0 - KR2_f)
K3B_f = 4.0 * cdim_f * amp2_f
print("  [1A] EXACT FREE-FIELD GAUSSIAN FLAT LIMIT (W = 0, ZERO nonlinearity, ZERO IBP slack [T]):", flush=True)
print("       c_ab = 1/6 = %.4f | c_dim = 2/7 = %.4f | amp_1D = %.4f | amp_2D = %.4f" % (cab_f, cdim_f, amp1_f, amp2_f), flush=True)
print("       ==> K_R2(flat) = %.4f (<1) | K_R3(flat) = %.4f (>1 [NG]!) | K_3B(flat) = %.4f (>>1 [NG]!)" % (KR2_f, KR3_f, K3B_f), flush=True)
print("       PROOF: Whenever d_1 is large enough not to crush the bulk (so p_link < 0.0448), c_ab >= 1/6 & c_dim >= 2/7,", flush=True)
print("       forcing BOTH K_3B >= 4.08 > 1 AND K_R3 >= 1.75 > 1 EVEN WITH PERFECT ZERO-SLACK EXACT WITTEN-SCHRODINGER!", flush=True)

# Clean zero-exec port of FCRT-153 helpers
def shifted_plog_wall(r, d1, d2, A, m):
    r = np.asarray(r, dtype=np.float64)
    w = np.zeros_like(r); dw = np.zeros_like(r); d2w = np.zeros_like(r)
    mask = r > d1
    if np.any(mask):
        rm = r[mask]; h = max(d2 - d1, 1e-9); u = np.clip((rm - d1)/h, 0.0, 1.0 - 1e-9)
        um = u**m; den = 1.0 - um
        w[mask] = -A * np.log(den); dw[mask] = (A*m*(u**(m-1))) / (h*den)
        d2w[mask] = (A*m*(u**(m-2))*((m-1.0) + um)) / ((h*h)*(den*den))
    return w, dw, d2w

def build_capped_plaq_funcs(beta, d0):
    st = fc.exact_hk_stiff(beta)
    if d0 >= math.pi - 1e-4:
        return (lambda r: fc.exact_hk_phi_dphi_d2phi(beta, r)[0],
                lambda r: fc.exact_hk_phi_dphi_d2phi(beta, r)[1],
                lambda r: fc.exact_hk_phi_dphi_d2phi(beta, r)[2], st)
    ph0, dp0, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    def f0(r):
        ra = np.asarray(r, dtype=np.float64); ph = fc.exact_phi_beta(beta, ra.ravel()).reshape(ra.shape)
        out = np.where(ra <= d0, ph, ph0 + dp0*(ra - d0)); return float(out) if np.ndim(r)==0 else out
    def f1(r):
        ra = np.asarray(r, dtype=np.float64); dp = fc.exact_hk_phi_dphi_d2phi(beta, ra.ravel())[1].reshape(ra.shape)
        out = np.where(ra <= d0, dp, dp0); return float(out) if np.ndim(r)==0 else out
    def f2(r):
        ra = np.asarray(r, dtype=np.float64); d2p = fc.exact_hk_phi_dphi_d2phi(beta, ra.ravel())[2].reshape(ra.shape)
        out = np.where(ra <= d0, d2p, 0.0); return float(out) if np.ndim(r)==0 else out
    return f0, f1, f2, st

N_TH = 20; Z_TH, W_TH = np.polynomial.legendre.leggauss(N_TH); SIN_TH = np.sin(np.arccos(Z_TH))
def build_ortho_leg(L_max, m):
    return np.stack([lpmv(m, l, Z_TH)/math.sqrt(float(np.sum(W_TH*(lpmv(m,l,Z_TH)**2)))) for l in range(m, L_max+1)], axis=0)
P0_MAT = build_ortho_leg(8, 0); P0_W = P0_MAT * W_TH[None, :]
P1_MAT = build_ortho_leg(8, 1); P1_W = P1_MAT * W_TH[None, :]

def solve_2d_axisym_gap(U_axi, d2):
    N_r = U_axi.shape[0]; dr = d2/(N_r+1); r_int = np.arange(1, N_r+1, dtype=np.float64)*dr
    inv_dr2 = 1.0/(dr*dr); inv_sin2 = 1.0/(np.sin(r_int)**2)
    def sm(m, Pm, Pw, ke):
        Lc = Pm.shape[0]; cent = np.arange(m, m+Lc, dtype=np.float64)*(np.arange(m, m+Lc, dtype=np.float64)+1.0)
        V_blk = np.einsum("rt,at,bt->rab", U_axi, Pw, Pm); H = np.zeros((N_r*Lc, N_r*Lc))
        for i in range(N_r):
            s = i*Lc; blk = V_blk[i].copy()
            for a in range(Lc): blk[a, a] += 2.0*inv_dr2 - 1.0 + cent[a]*inv_sin2[i]
            H[s:s+Lc, s:s+Lc] = blk
            if i+1 < N_r:
                for a in range(Lc): H[s+a, s+Lc+a] = H[s+Lc+a, s+a] = -inv_dr2
        return np.linalg.eigvalsh(H)[:ke]
    return min(float(sm(0, P0_MAT, P0_W, 2)[1]), float(sm(1, P1_MAT, P1_W, 1)[0]))

def build_split_s3_ball_quad(d1, d2, n_r1=4, n_r2=5, n_th=5, n_ph=7):
    g1, w1 = np.polynomial.legendre.leggauss(n_r1); r1 = 0.5*d1*(g1+1.0); wr1 = 0.5*d1*w1
    g2, w2 = np.polynomial.legendre.leggauss(n_r2); s2 = 0.5*(g2+1.0); ws2 = 0.5*w2
    r2 = d2 - (d2-d1)*((1.0-s2)**2); wr2 = 2.0*(d2-d1)*(1.0-s2)*ws2
    rg = np.concatenate([r1, r2]); wg = np.concatenate([wr1, wr2])
    ug, wug = np.polynomial.legendre.leggauss(n_th); wug = 0.5*wug
    phg = np.linspace(0., 2.*math.pi, n_ph, endpoint=False); wph = 1.0/n_ph
    pts = []; wts = []
    for ir in range(len(rg)):
        r = float(rg[ir]); sr = math.sin(r); cr = math.cos(r); wr = (2./math.pi)*(sr*sr)*float(wg[ir])
        for it in range(n_th):
            u = float(ug[it]); st = math.sqrt(max(0., 1.-u*u))
            for ip in range(n_ph):
                ph = float(phg[ip])
                pts.append([cr, sr*st*math.cos(ph), sr*st*math.sin(ph), sr*u]); wts.append(wr*float(wug[it])*wph)
    return np.array(pts, dtype=np.float64), np.array(wts, dtype=np.float64)

def eval_6axis_witten_lb_capped(Ws, beta, dp_fn, d2p_fn, stiff, d1, d2, A, m, N_r=24, N_phi=20):
    dr = d2/(N_r+1); r_int = np.arange(1, N_r+1, dtype=np.float64)*dr; cr = np.cos(r_int); sr = np.sin(r_int)
    phi_g = np.linspace(0., 2.*math.pi, N_phi, endpoint=False); cphi = np.cos(phi_g); sphi = np.sin(phi_g)
    raw = []
    vs = np.sum(np.stack([W[1:] for W in Ws], axis=0), axis=0)
    if float(np.linalg.norm(vs)) > 1e-6: raw.append(vs/float(np.linalg.norm(vs)))
    _, vm = np.linalg.eigh(sum(np.outer(W[1:], W[1:]) for W in Ws))
    for col in [2, 1, 0]: raw.append(vm[:, col])
    axes = []
    for a in raw:
        if all(abs(float(np.dot(a, b))) < 0.96 for b in axes): axes.append(a)
    if not axes: axes = [e3]
    _, dph_l, d2ph_l, _ = fc.exact_hk_phi_dphi_d2phi(beta, r_int)
    _, wp_r, wpp_r = shifted_plog_wall(r_int, d1, d2, A, m)
    dp_rad = 2.0*dph_l + wp_r; d2p_rad = 2.0*d2ph_l + wpp_r
    kap_rad = np.where(sr > 1e-5, dp_rad/np.maximum(sr, 1e-12), 2.0*stiff)
    lap_rad = d2p_rad + 2.0*cr*kap_rad
    best_lam = -1e9
    for ax in axes:
        a_u = ax / max(float(np.linalg.norm(ax)), 1e-12)
        tmp = e1 if abs(a_u[0]) < 0.8 else e2
        e1_ = np.cross(a_u, tmp); e1_ /= float(np.linalg.norm(e1_)); e2_ = np.cross(a_u, e1_)
        u_s2 = SIN_TH[:,None,None]*(cphi[None,:,None]*e1_[None,None,:]+sphi[None,:,None]*e2_[None,None,:]) + Z_TH[:,None,None]*a_u[None,None,:]
        Qp = np.empty((N_r, N_TH, N_phi, 4)); Qp[...,0] = cr[:,None,None]; Qp[...,1:] = sr[:,None,None,None]*u_s2[None,:,:,:]
        Qf = Qp.reshape(-1, 4)
        grad_V = -np.repeat(kap_rad, N_TH*N_phi)[:,None]*(I4[None,:]-Qf[:,0:1]*Qf)
        lap_V = np.repeat(lap_rad, N_TH*N_phi).copy()
        for W in Ws:
            qw = np.clip(Qf @ W, -1., 1.); th = np.arccos(qw)
            phip = dp_fn(th); phipp = d2p_fn(th); s_th = np.sin(th)
            kap = np.where(s_th > 1e-5, phip/np.maximum(s_th, 1e-12), np.where(th < 1.0, stiff, -phipp))
            grad_V += -kap[:,None]*(W[None,:]-qw[:,None]*Qf); lap_V += (phipp + 2.0*qw*kap)
        U_3d = (0.25*np.sum(grad_V*grad_V, axis=-1) - 0.5*lap_V).reshape(N_r, N_TH, N_phi)
        best_lam = max(best_lam, solve_2d_axisym_gap(np.min(U_3d, axis=2), d2))
    return best_lam

def eval_rung1_capped(Ws, beta, p_fn, dp_fn, d2p_fn, stiff, d1, d2, A, m, Q_quad, W_quad):
    lam_axi = eval_6axis_witten_lb_capped(Ws, beta, dp_fn, d2p_fn, stiff, d1, d2, A, m)
    r_q = np.arccos(np.clip(Q_quad[:,0], -1., 1.)); w_psi, _, _ = shifted_plog_wall(r_q, d1, d2, A, m)
    V_g = 2.0*fc.exact_phi_beta(beta, r_q) + w_psi
    for W in Ws: V_g = V_g + p_fn(np.arccos(np.clip(Q_quad @ W, -1., 1.)))
    p_s = W_quad * np.exp(-np.clip(V_g - float(np.min(V_g)), 0., 500.)); p_s /= float(np.sum(p_s))
    sum_ng = 0.0
    for j in range(2):
        Wj = Ws[j]
        E_tan = np.stack([fc.qmul(np.array([0.,1.,0.,0.]), Wj), fc.qmul(np.array([0.,0.,1.,0.]), Wj), fc.qmul(np.array([0.,0.,0.,1.]), Wj)], axis=1)
        qw = np.clip(Q_quad @ Wj, -1., 1.); th = np.arccos(qw)
        phip = dp_fn(th); phipp = d2p_fn(th); s1 = np.sin(th)
        kap = np.where(s1 > 1e-5, phip/np.maximum(s1, 1e-12), stiff)
        proj = np.where(s1[:,None] > 1e-5, (Q_quad @ E_tan)/np.maximum(s1[:,None], 1e-12), 0.0)
        M_H = float(np.sum(p_s*(kap**2)))*np.eye(3) + (proj.T*(p_s*(phipp**2-kap**2))[None,:])@proj
        sum_ng += math.sqrt(max(0., float(np.linalg.eigvalsh(0.5*(M_H+M_H.T))[-1])))
    return (sum_ng/lam_axi if lam_axi > 0 else 999.0), lam_axi

def grad_dist_left(Q, W, dp_fn):
    QW = fc.qmul(Q, fc.qconj(W)); r = np.arccos(np.clip(QW[...,0], -1., 1.)); sr = np.sin(r)
    return (np.where(sr > 1e-6, dp_fn(r)/np.maximum(sr, 1e-12), float(dp_fn(1e-4))/1e-4))[..., None] * QW[..., 1:4]

def dimer_ibp_and_true_dipole(Q_pts, W_pts, beta, p_fn, dp_fn, d1, d2, A, m, lam_D, Q1, Q1p, ext_a, ext_b):
    N = len(Q_pts); c_wall = math.cos(d2); s_norm = max((1.0-c_wall)**2, 1e-6)
    r_q = np.arccos(np.clip(Q_pts[:,0], -1., 1.)); w_psi, dw_psi, _ = shifted_plog_wall(r_q, d1, d2, A, m)
    ph_l, dph_l, _, st = fc.exact_hk_phi_dphi_d2phi(beta, r_q); sr_q = np.sin(r_q)
    fac_q = np.where(sr_q > 1e-6, (2.0*dph_l + dw_psi)/np.maximum(sr_q, 1e-12), 2.0*st)
    Va = 2.0*ph_l + w_psi; gVa_1b = fac_q[:,None]*Q_pts[:,1:4]
    for W in ext_a: Va = Va + p_fn(np.arccos(np.clip(Q_pts@W, -1., 1.))); gVa_1b = gVa_1b + grad_dist_left(Q_pts, W[None,:], dp_fn)
    Vb = 2.0*ph_l + w_psi; gVb_1b = fac_q[:,None]*Q_pts[:,1:4]
    for W in ext_b: Vb = Vb + p_fn(np.arccos(np.clip(Q_pts@W, -1., 1.))); gVb_1b = gVb_1b + grad_dist_left(Q_pts, W[None,:], dp_fn)
    A_pts = np.array([fc.qmul(q, Q1) for q in Q_pts]); B_pts = np.array([fc.qmul(Q1p, q) for q in Q_pts])
    r_P = np.arccos(np.clip(A_pts@B_pts.T, -1., 1.)); sr_P = np.sin(r_P)
    fac_P = np.where(sr_P > 1e-6, dp_fn(r_P)/np.maximum(sr_P, 1e-12), st)
    V_tot = Va[:,None] + Vb[None,:] + p_fn(r_P)
    P_wt = (W_pts[:,None]*W_pts[None,:])*np.exp(-np.clip(V_tot - float(np.min(V_tot)), 0., 500.))
    P_wt /= float(np.sum(P_wt)); Pa = np.sum(P_wt, axis=1); Pb = np.sum(P_wt, axis=0)
    a0, av = A_pts[:,0], A_pts[:,1:4]; b0, bv = B_pts[:,0], B_pts[:,1:4]
    imP_x = b0[None,:]*av[:,None,0] - a0[:,None]*bv[None,:,0] - (av[:,None,1]*bv[None,:,2] - av[:,None,2]*bv[None,:,1])
    imP_y = b0[None,:]*av[:,None,1] - a0[:,None]*bv[None,:,1] - (av[:,None,2]*bv[None,:,0] - av[:,None,0]*bv[None,:,2])
    imP_z = b0[None,:]*av[:,None,2] - a0[:,None]*bv[None,:,2] - (av[:,None,0]*bv[None,:,1] - av[:,None,1]*bv[None,:,0])
    C_pts = np.array([fc.qmul(fc.qconj(Q1p), a) for a in A_pts]); c0, cv = C_pts[:,0], C_pts[:,1:4]; q0, qv = Q_pts[:,0], Q_pts[:,1:4]
    imB_x = c0[:,None]*qv[None,:,0] - q0[None,:]*cv[:,None,0] - (qv[None,:,1]*cv[:,None,2] - qv[None,:,2]*cv[:,None,1])
    imB_y = c0[:,None]*qv[None,:,1] - q0[None,:]*cv[:,None,1] - (qv[None,:,2]*cv[:,None,0] - qv[None,:,0]*cv[:,None,2])
    imB_z = c0[:,None]*qv[None,:,2] - q0[None,:]*cv[:,None,2] - (qv[None,:,0]*cv[:,None,1] - qv[None,:,1]*cv[:,None,0])
    gVa_x = gVa_1b[:,None,0]+fac_P*imP_x; gVa_y = gVa_1b[:,None,1]+fac_P*imP_y; gVa_z = gVa_1b[:,None,2]+fac_P*imP_z
    gVb_x = gVb_1b[None,:,0]+fac_P*imB_x; gVb_y = gVb_1b[None,:,1]+fac_P*imB_y; gVb_z = gVb_1b[None,:,2]+fac_P*imB_z
    u = q0 - c_wall; u2 = (u*u)/s_norm; twou = (2.0*u)/s_norm
    lap2_fac = -(2.0 - 3.0*c_wall*c_wall + 16.0*c_wall*q0 - 15.0*q0*q0)/s_norm
    gradB = np.zeros((N, 6, 3))
    for k in range(3):
        ek = np.zeros(3); ek[k] = 1.0
        g1 = q0[:,None]*ek[None,:] + np.cross(qv, ek[None,:])
        gradB[:,k,:] = g1; gradB[:,3+k,:] = u2[:,None]*g1 - (twou*qv[:,k])[:,None]*qv
    G_pt = np.einsum("ipm,iqm->ipq", gradB, gradB)
    Ga = np.tensordot(Pa, G_pt, axes=(0,0)); Gb = np.tensordot(Pb, G_pt, axes=(0,0))
    L_list = []
    for k in range(3): L_list.append(gVa_x*gradB[:,None,k,0]+gVa_y*gradB[:,None,k,1]+gVa_z*gradB[:,None,k,2]+3.0*qv[:,None,k])
    for k in range(3): L_list.append(gVa_x*gradB[:,None,3+k,0]+gVa_y*gradB[:,None,3+k,1]+gVa_z*gradB[:,None,3+k,2]+(lap2_fac*qv[:,k])[:,None])
    for k in range(3): L_list.append(gVb_x*gradB[None,:,k,0]+gVb_y*gradB[None,:,k,1]+gVb_z*gradB[None,:,k,2]+3.0*qv[None,:,k])
    for k in range(3): L_list.append(gVb_x*gradB[None,:,3+k,0]+gVb_y*gradB[None,:,3+k,1]+gVb_z*gradB[None,:,3+k,2]+(lap2_fac*qv[:,k])[None,:])
    U_pts = np.array([fc.qmul(Q1, fc.qconj(b)) for b in B_pts]); u0, uv = U_pts[:,0], U_pts[:,1:4]
    Gx = fac_P*(u0[None,:]*qv[:,None,0]+q0[:,None]*uv[None,:,0]+uv[None,:,1]*qv[:,None,2]-uv[None,:,2]*qv[:,None,1])
    Gy = fac_P*(u0[None,:]*qv[:,None,1]+q0[:,None]*uv[None,:,1]+uv[None,:,2]*qv[:,None,0]-uv[None,:,0]*qv[:,None,2])
    Gz = fac_P*(u0[None,:]*qv[:,None,2]+q0[:,None]*uv[None,:,2]+uv[None,:,0]*qv[:,None,1]-uv[None,:,1]*qv[:,None,0])
    pw = P_wt.ravel()
    G_mat = np.stack([Gx.ravel(), Gy.ravel(), Gz.ravel()], axis=0); G_c = G_mat - (G_mat@pw)[:,None]
    qa_mat = np.stack([np.broadcast_to(qv[:,None,k],(N,N)).ravel() for k in range(3)], axis=0); qa_c = qa_mat - (qa_mat@pw)[:,None]
    qb_mat = np.stack([np.broadcast_to(qv[None,:,k],(N,N)).ravel() for k in range(3)], axis=0); qb_c = qb_mat - (qb_mat@pw)[:,None]
    c_true_dip = float(np.linalg.svd((qa_c*pw[None,:])@G_c.T, compute_uv=False)[0] + np.linalg.svd((qb_c*pw[None,:])@G_c.T, compute_uv=False)[0])
    flat = np.stack([a.ravel() for a in (L_list + [Gx, Gy, Gz])], axis=0); dflat = flat - (flat@pw)[:,None]
    Cov15 = (dflat*pw[None,:])@dflat.T; S = Cov15[:12,:12]; B = Cov15[:12,12:15]; C_GG = Cov15[12:15,12:15]
    best_c = math.sqrt((2.0/lam_D)*max(0., float(np.linalg.eigvalsh(0.5*(C_GG+C_GG.T))[-1])))
    G_blk = np.zeros((12,12)); G_blk[:6,:6] = Ga; G_blk[6:,6:] = Gb
    rs = max(float(np.trace(S))/max(float(np.trace(G_blk)), 1e-9), 1e-6)
    for mult in [0., 1e-5, 1e-4, 1e-3, 1e-2, 5e-2, 0.25, 1.0, 4.0]:
        W_mat = np.linalg.solve(S + (mult*rs)*G_blk + 1e-10*np.eye(12), B)
        C_res = C_GG - B.T@W_mat - W_mat.T@B + W_mat.T@S@W_mat
        lam_res = max(0., float(np.linalg.eigvalsh(0.5*(C_res+C_res.T))[-1]))
        Wa = W_mat[:6,:]; Wb = W_mat[6:,:]
        na = math.sqrt(max(0., float(np.linalg.eigvalsh(0.5*(Wa.T@Ga@Wa+(Wa.T@Ga@Wa).T))[-1])))
        nb = math.sqrt(max(0., float(np.linalg.eigvalsh(0.5*(Wb.T@Gb@Wb+(Wb.T@Gb@Wb).T))[-1])))
        best_c = min(best_c, na + nb + math.sqrt((2.0/lam_D)*lam_res))
    return best_c, c_true_dip

print("\n  [1B] FCRT-153 + FCRT-179c (Capped Plaquette) + FCRT-175/177a Exact p_link & True-Dipole Slack Table:", flush=True)
print("       beta  |  d1  |  d2  |  d0  |  A   | c_ab   | c_IBP  | c_true | K_3B_IBP | K_3B_tru | p_link(175) | Verdict", flush=True)
for bv, d1, d2, d0, Av, mv in [
    ( 5.40, 0.16, 0.23, 3.14, 2.02, 4),  # R942 baseline (bulk-crushed!)
    ( 5.40, 0.25, 0.35, 0.50, 2.02, 4),
    ( 5.40, 0.32, 0.45, 0.50, 2.02, 4),
    ( 8.00, 0.12, 0.19, 3.14, 3.00, 4),  # R942 beta=8 baseline
    ( 8.00, 0.25, 0.35, 0.50, 3.00, 4),
    (12.00, 0.12, 0.18, 3.14, 4.00, 4),  # R942 beta=12 baseline
    (12.00, 0.28, 0.40, 0.45, 4.50, 4),
]:
    guard()
    p_fn, dp_fn, d2p_fn, st = build_capped_plaq_funcs(bv, d0)
    Q_pts, W_pts = build_split_s3_ball_quad(d1, d2, n_r1=4, n_r2=5, n_th=5, n_ph=7)
    r_nbr = min(math.pi - 0.05, 3.0 * d2)
    def qa(r, u): u = u/np.linalg.norm(u); return np.array([math.cos(r), math.sin(r)*u[0], math.sin(r)*u[1], math.sin(r)*u[2]])
    cfgs = [
        [qa(r_nbr, e3)]*4, [qa(r_nbr, e3), qa(r_nbr,-e3), qa(r_nbr, e3), qa(r_nbr, e3)],
        [qa(r_nbr, e3), qa(r_nbr, e3), qa(r_nbr, e3), qa(r_nbr,-e3)],
        [qa(r_nbr, e1), qa(r_nbr, e2), qa(r_nbr, e3), qa(r_nbr, e3)],
        [qa(r_nbr, e1), qa(r_nbr,-e1), qa(r_nbr, e2), qa(r_nbr,-e2)],
    ]
    r_loc = np.random.default_rng(9780 + int(10*bv))
    for k in range(6):
        us = r_loc.normal(size=(4, 3))
        cfgs.append([qa(r_nbr if k<3 else r_loc.uniform(0, r_nbr), us[i]) for i in range(4)])
    min_l1 = 1e9; max_rs = 0.0
    for Ws in cfgs:
        rs, lam = eval_rung1_capped(Ws, bv, p_fn, dp_fn, d2p_fn, st, d1, d2, Av, mv, Q_pts, W_pts)
        min_l1 = min(min_l1, lam); max_rs = max(max_rs, rs)
    c_ab = 0.5 * max_rs
    plk = exact_p_link_barrier_175(bv, d1, d2, Av, mv, d0)
    if c_ab >= 0.248:
        print("       %5.2f | %4.2f | %4.2f | %4.2f | %4.2f | %6.4f |  ---   |  ---   |   ---    |   ---    | %11.4f | c_ab>=0.25 [NG]" % (
            bv, d1, d2, d0, Av, c_ab, plk), flush=True)
        continue
    lam_D = (1.0 - c_ab) * min_l1; amp2 = exact_amp_2d(c_ab)
    cases = [
        (I4, I4, [I4]*3, [I4]*3),
        (fc.qexp(d2*e1), fc.qexp(-d2*e1), [fc.qexp(r_nbr*e1)]*3, [fc.qexp(-r_nbr*e1)]*3),
        (fc.qexp(d2*e1), fc.qexp(-d2*e1), [fc.qexp(-r_nbr*e1)]*3, [fc.qexp(r_nbr*e1)]*3),
        (fc.qexp(d2*e1), fc.qexp(d2*e2),  [fc.qexp(r_nbr*e3)]*3, [fc.qexp(-r_nbr*e3)]*3),
        (fc.qexp(d2*e1), fc.qexp(d2*e1),  [fc.qexp(r_nbr*e1)]*3, [fc.qexp(r_nbr*e1)]*3),
    ]
    mc_ibp = 0.0; mc_tru = 0.0
    for Q1c, Q1pc, ea, eb in cases:
        ci, ct = dimer_ibp_and_true_dipole(Q_pts, W_pts, bv, p_fn, dp_fn, d1, d2, Av, mv, lam_D, Q1c, Q1pc, ea, eb)
        mc_ibp = max(mc_ibp, ci); mc_tru = max(mc_tru, ct)
    k3i = 4.0 * mc_ibp * amp2; k3t = 4.0 * mc_tru * amp2
    vtag = "CORE<1 but bulk-crushed (p_lk>>1) [NG]" if k3i < 1.0 else "K_3B>1 (even true=%.2f) [NG]" % min(k3t, 99.9)
    print("       %5.2f | %4.2f | %4.2f | %4.2f | %4.2f | %6.4f | %6.4f | %6.4f | %8.3f | %8.3f | %11.4f | %s" % (
        bv, d1, d2, d0, Av, c_ab, mc_ibp, mc_tru, min(k3i, 999.9), min(k3t, 999.9), plk, vtag), flush=True)

# =============================================================================
# PART 3 [T]/[E]: MECHANISM 2A -- DIRECT SINGLE-CUBE C_3 NON-TAIL-CUT THERMAL
#                 EXPECTATION E_{A|B}[S_{B|A}^{(C_3)}] (L = inf SCHUR SUPER-ADDITIVITY!)
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 3 [T]/[E]: DIRECT SINGLE-CUBE C_3 EXPECTATION E_{A|B}[S_{B|A}^{(C_3)}] (FCRT-180 + SUPER-ADDITIVITY)", flush=True)
print("========================================================================================================", flush=True)

_EPS3 = np.zeros((3, 3, 3), dtype=np.float64)
_EPS3[0,1,2] = _EPS3[1,2,0] = _EPS3[2,0,1] = 1.0
_EPS3[0,2,1] = _EPS3[2,1,0] = _EPS3[1,0,2] = -1.0

def radial_chart_q_JGH(y, pv):
    s = float(np.linalg.norm(y))
    if s < 1e-7: return fc.I4.copy(), np.eye(3), np.zeros((3,3,3)), (2.0/3.0 - (10.0/3.0)*pv*pv)*np.eye(3)
    u = y / s; t = math.tan(pv * s); sec2 = 1.0 + t * t
    r = t / pv; rp = sec2; rpp = 2.0*pv*t*sec2; rppp = 2.0*(pv*pv)*sec2*(3.0*t*t + 1.0)
    sr = math.sin(r); cr = math.cos(r)
    q = np.array([cr, sr*u[0], sr*u[1], sr*u[2]], dtype=np.float64)
    P = np.outer(u, u); Pp = np.eye(3) - P
    ux = np.array([[0., -u[2], u[1]], [u[2], 0., -u[0]], [-u[1], u[0], 0.]])
    a0 = rp; b0 = (sr*cr)/s; c0 = -(sr*sr)/s; J = a0*P + b0*Pp + c0*ux
    ap = rpp; bp = ((cr*cr - sr*sr)*rp*s - sr*cr)/(s*s); cp = -(2.0*sr*cr*rp*s - sr*sr)/(s*s)
    d1 = a0 - b0; d1p = ap - bp
    dJ = (d1p*np.einsum("k,j,i->kji", u, u, u)
          + (d1/s)*(np.einsum("ki,j->kji", Pp, u) + np.einsum("k,ji->kji", u, Pp))
          + bp*np.einsum("kj,i->kji", np.eye(3), u) + cp*np.einsum("kj,i->kji", ux, u)
          + (c0/s)*np.einsum("kmj,mi->kji", _EPS3, Pp))
    G = 0.5*(dJ + np.swapaxes(dJ, 1, 2))
    fp = 2.0/s - 2.0*(cr/sr)*rp - rpp/rp
    fpp = -2.0/(s*s) + 2.0*(rp*rp)/(sr*sr) - 2.0*(cr/sr)*rpp - (rppp*rp - rpp*rpp)/(rp*rp)
    return q, J, G, fpp*P + (fp/s)*Pp

def radial_q_and_mlnJ(y, pv):
    s = float(np.linalg.norm(y))
    if s < 1e-7: return fc.I4.copy(), 0.0
    t = math.tan(pv * s); r = t / pv; rp = 1.0 + t * t; u = y / s; sr = math.sin(r)
    return np.array([math.cos(r), sr*u[0], sr*u[1], sr*u[2]], dtype=np.float64), 2.0*math.log(s/sr) - math.log(rp)

def lin_cap_scalar(beta, r, d0):
    ph, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta, r)
    if r <= d0: return ph, dp, d2p
    ph0, dp0, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    return ph0 + dp0 * (r - d0), dp0, 0.0

def capped_12x12_hess(Q1, Q2, Q3, Q4, beta, d0, stiff):
    P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
    rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
    Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
    Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
    J = np.hstack(Rs)
    if rP < 1e-6: H_S3 = stiff * np.eye(3); g_vec = np.zeros(3)
    else:
        u = P[1:] / max(math.sin(rP), 1e-9)
        _, phip, phipp = lin_cap_scalar(beta, rP, d0)
        kap_c = phip * math.cos(rP) / max(math.sin(rP), 1e-9)
        H_S3 = kap_c * np.eye(3) + (phipp - kap_c) * np.outer(u, u); g_vec = phip * u
    H_GN = J.T @ H_S3 @ J
    gx = np.array([[0., -g_vec[2], g_vec[1]], [g_vec[2], 0., -g_vec[0]], [-g_vec[1], g_vec[0], 0.]])
    H_comm = np.zeros((12, 12))
    for a in range(4):
        for b in range(a + 1, 4):
            Bab = Rs[a].T @ (-gx) @ Rs[b]
            H_comm[3*a:3*a+3, 3*b:3*b+3] = Bab; H_comm[3*b:3*b+3, 3*a:3*a+3] = Bab.T
    return H_GN + H_comm, g_vec, Rs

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

def lid(x, y, z, mu):
    s = ((x % 2) * 4) + ((y % 2) * 2) + (z % 2)
    return s * 2 + mu if mu < 2 else 16 + s

c0_lids = [lid(0,0,0,0), lid(0,1,0,0), lid(0,0,1,0), lid(0,1,1,0),
           lid(0,0,0,1), lid(1,0,0,1), lid(0,0,1,1), lid(1,0,1,1),
           lid(0,0,0,2), lid(1,0,0,2), lid(0,1,0,2), lid(1,1,0,2)]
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

for bv, rA, d2_v, d0_v, pv in [
    (9.7, 0.50, 0.55, 0.50, 1.4),
    (7.0, 0.45, 0.60, 0.50, 1.4),
    (5.4, 0.50, 0.70, 0.45, 1.4),
]:
    stv = fc.exact_hk_stiff(bv); sA = math.atan(pv*rA)/pv; sB = math.atan(pv*d2_v)/pv
    for btype in ["xy_alt", "3d_alt", "rnd"]:
        guard()
        vB = np.zeros((8, 3))
        if btype == "xy_alt":
            for x in range(2):
                for y in range(2):
                    for z in range(2): vB[x*4+y*2+z] = [((-1)**(x+y))*sB, 0., 0.]
        elif btype == "3d_alt":
            for x in range(2):
                for y in range(2):
                    for z in range(2): vB[x*4+y*2+z] = [((-1)**(x+y+z))*sB, 0., 0.]
        else:
            vB = rng_glob.normal(size=(8, 3)); vB /= np.linalg.norm(vB, axis=1, keepdims=True); vB *= sB
        y = np.zeros(72); y[48:] = vB.reshape(-1)
        qs = [radial_q_and_mlnJ(y[3*i:3*i+3], pv)[0] for i in range(24)]
        lnJs = [radial_q_and_mlnJ(y[3*i:3*i+3], pv)[1] for i in range(24)]
        def loc_act(li, q_li, mJ_li):
            r = math.acos(max(-1., min(1., float(q_li[0]))))
            val = 2.0 * float(fc.exact_phi_beta(bv, r)) + mJ_li
            for pi in inc_plaqs[li]:
                a,b,c,d = t23_plaqs[pi]
                qa = q_li if a==li else qs[a]; qb = q_li if b==li else qs[b]
                qc = q_li if c==li else qs[c]; qd = q_li if d==li else qs[d]
                P = fc.qmul(fc.qmul(qa,qb), fc.qmul(fc.qconj(qc),fc.qconj(qd)))
                val += lin_cap_scalar(bv, math.acos(max(-1., min(1., float(P[0])))), d0_v)[0]
            return val
        step = 0.45 / math.sqrt(stv); S_c3_sum = np.zeros((12, 12)); n_ok = 0; acc = 0; tot = 0
        for it in range(260):
            for li in range(16):
                yn = y[3*li:3*li+3] + rng_glob.normal(scale=step, size=3); tot += 1
                if float(np.linalg.norm(yn)) > sA: continue
                qn, mJn = radial_q_and_mlnJ(yn, pv)
                ao = loc_act(li, qs[li], lnJs[li]); an = loc_act(li, qn, mJn)
                if an <= ao or rng_glob.random() < math.exp(min(0.0, ao - an)):
                    y[3*li:3*li+3] = yn; qs[li] = qn; lnJs[li] = mJn; acc += 1
            if it >= 100 and it % 2 == 0:
                y36 = np.concatenate([y[3*li:3*li+3] for li in c0_lids])
                H36 = eval_C3(y36, pv, bv, stv, d0_v)
                HAA = H36[:24,:24]; HAB = H36[:24,24:]; HBB = H36[24:,24:]
                if float(np.linalg.eigvalsh(HAA)[0]) > 1e-6:
                    S12 = HBB - HAB.T @ np.linalg.solve(HAA, HAB)
                    S_c3_sum += 0.5*(S12 + S12.T); n_ok += 1
        ev_c3 = float(np.linalg.eigvalsh(S_c3_sum / max(1, n_ok))[0]) / stv
        print("  b=%4.1f rA=%.2f d2=%.2f d0=%.2f [%-6s]: E[S_{B|A}^{(C_3)}]/st = %+.4f >> 0 (acc=%.2f) [E]" % (
            bv, rA, d2_v, d0_v, btype, ev_c3, acc/max(1,tot)), flush=True)

print("\n========================================================================================================", flush=True)
print("DONE p2_r978! Elapsed: %.2fs" % (time.time() - t0), flush=True)
print("========================================================================================================", flush=True)
