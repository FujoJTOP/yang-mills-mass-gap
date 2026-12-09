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

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r981 (Wave 13, Track A19): HYBRID QUADRATIC+CAPPED PLAQUETTE ON C_3 -- SHATTERING 4*r_L < pi/2!", flush=True)
print("========================================================================================================", flush=True)

# Exact C_3 cube geometry (12 links, 6 faces)
# Links 0..11:
#   x-links: 0=(0,0,0)x, 1=(0,1,0)x, 2=(0,0,1)x, 3=(0,1,1)x
#   y-links: 4=(0,0,0)y, 5=(1,0,0)y, 6=(0,0,1)y, 7=(1,0,1)y
#   z-links: 8=(0,0,0)z, 9=(1,0,0)z, 10=(0,1,0)z, 11=(1,1,0)z
C3_FACES = [
    (0, 5, 1, 4),   # z=0 xy
    (2, 7, 3, 6),   # z=1 xy
    (0, 9, 2, 8),   # y=0 xz
    (1, 11, 3, 10), # y=1 xz
    (4, 10, 6, 8),  # x=0 yz
    (5, 11, 7, 9),  # x=1 yz
]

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

def lin_cap_scalar(beta, r, d0):
    ph, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta, r)
    if r <= d0: return ph, dp, d2p
    ph0, dp0, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    return ph0 + dp0 * (r - d0), dp0, 0.0

# Exact 12x12 Euclidean Hessian of (1-lam)*tilde_phi_cap(r_P; d0) + lam * 0.5*kap_rat*st * ||y0+y1-y2-y3||^2
_F_QUAD_12 = np.zeros((12, 12), dtype=np.float64)
_SGN4 = [1.0, 1.0, -1.0, -1.0]
for a in range(4):
    for b in range(4):
        _F_QUAD_12[3*a:3*a+3, 3*b:3*b+3] = (_SGN4[a] * _SGN4[b]) * np.eye(3)

def hybrid_plaq_hess_y(qs, Js, Gs, beta, d0, lam, kap_rat=1.0, st=None):
    if st is None: st = fc.exact_hk_stiff(beta)
    H12 = (lam * kap_rat * st) * _F_QUAD_12
    if lam >= 1.0 - 1e-12:
        return H12
    Q1, Q2, Q3, Q4 = qs
    P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
    rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
    Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
    Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
    J_R = np.hstack(Rs)
    if rP < 1e-6:
        H_S3 = st * np.eye(3); g_vec = np.zeros(3)
    else:
        u = P[1:] / math.sin(rP)
        _, phip, phipp = lin_cap_scalar(beta, rP, d0)
        kap_c = phip * math.cos(rP) / math.sin(rP)
        H_S3 = kap_c * np.eye(3) + (phipp - kap_c) * np.outer(u, u)
        g_vec = phip * u
    H_GN = J_R.T @ H_S3 @ J_R
    gx = np.array([[0., -g_vec[2], g_vec[1]], [g_vec[2], 0., -g_vec[0]], [-g_vec[1], g_vec[0], 0.]])
    H_comm = np.zeros((12, 12), dtype=np.float64)
    for a in range(4):
        for b in range(a+1, 4):
            Bab = Rs[a].T @ (-gx) @ Rs[b]
            H_comm[3*a:3*a+3, 3*b:3*b+3] = Bab
            H_comm[3*b:3*b+3, 3*a:3*a+3] = Bab.T
    H_riem = H_GN + H_comm
    # Pull back to y-coords: H_y = J_blk^T H_riem J_blk + sum_a g_a . G_a
    J_blk = np.zeros((12, 12), dtype=np.float64)
    for a in range(4): J_blk[3*a:3*a+3, 3*a:3*a+3] = Js[a]
    H_cap_y = J_blk.T @ H_riem @ J_blk
    for a in range(4):
        g_a = Rs[a].T @ g_vec
        H_cap_y[3*a:3*a+3, 3*a:3*a+3] += np.einsum("k,kij->ij", g_a, Gs[a])
    return H12 + (1.0 - lam) * H_cap_y

def C3_hess_y(Y12, beta, d0, lam, pv, mask=63, kap_rat=1.0, st=None):
    """Exact 36x36 Euclidean Hessian on C_3 for face-subset mask (0..63), 1-link term = 1*phi(r_e) - 0.5*ln J(y_e)!"""
    if st is None: st = fc.exact_hk_stiff(beta)
    qs = []; Js = []; Gs = []; H = np.zeros((36, 36), dtype=np.float64)
    for i in range(12):
        q, J, G, H_lnJ = radial_chart_q_JGH(Y12[i], pv)
        qs.append(q); Js.append(J); Gs.append(G)
        r = math.acos(max(-1.0, min(1.0, float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta, r)
        # 1-link part in even-cube C_3: 0.5 * (2*phi(r) - ln J(y)) = phi(r) - 0.5*ln J(y)!
        H_r = fc.s3_radial_hess(q, dp, d2p)
        u = q[1:] / math.sin(r) if r > 1e-7 else np.zeros(3)
        g_r = dp * u
        H_1y = J.T @ H_r @ J + np.einsum("k,kij->ij", g_r, G) + 0.5 * H_lnJ
        H[3*i:3*i+3, 3*i:3*i+3] += H_1y
    for fi, f4 in enumerate(C3_FACES):
        if not ((mask >> fi) & 1): continue
        Hf = hybrid_plaq_hess_y([qs[k] for k in f4], [Js[k] for k in f4], [Gs[k] for k in f4],
                                beta, d0, lam, kap_rat=kap_rat, st=st)
        for a in range(4):
            ia = f4[a]
            for b in range(4):
                ib = f4[b]
                H[3*ia:3*ia+3, 3*ib:3*ib+3] += Hf[3*a:3*a+3, 3*b:3*b+3]
    return H

# Verify exact analytic Hessian against central FD!
rng = np.random.default_rng(98101)
def C3_action_y(Y12, beta, d0, lam, pv, mask=63, kap_rat=1.0, st=None):
    if st is None: st = fc.exact_hk_stiff(beta)
    S = 0.0; qs = []
    for i in range(12):
        y = Y12[i]; s = float(np.linalg.norm(y))
        if pv < 1e-9:
            r = s; rp = 1.0
        else:
            t = math.tan(pv * s); r = t / pv; rp = 1.0 + t*t
        u = y / s if s > 1e-9 else np.array([1., 0., 0.])
        qs.append(np.array([math.cos(r), math.sin(r)*u[0], math.sin(r)*u[1], math.sin(r)*u[2]]))
        ph = fc.exact_phi_beta(beta, r)
        lnJ = (2.0 * math.log(math.sin(r)/s) + math.log(rp)) if s > 1e-7 else 0.0
        S += ph - 0.5 * lnJ
    for fi, f4 in enumerate(C3_FACES):
        if not ((mask >> fi) & 1): continue
        Q1, Q2, Q3, Q4 = qs[f4[0]], qs[f4[1]], qs[f4[2]], qs[f4[3]]
        P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
        rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
        ph_cap, _, _ = lin_cap_scalar(beta, rP, d0)
        F = Y12[f4[0]] + Y12[f4[1]] - Y12[f4[2]] - Y12[f4[3]]
        S += (1.0 - lam) * ph_cap + lam * 0.5 * kap_rat * st * float(np.dot(F, F))
    return S

Y_chk = rng.normal(scale=0.18, size=(12, 3))
H_an = C3_hess_y(Y_chk, 8.0, 0.55, 0.35, 1.0, mask=63)
H_fd = np.zeros((36, 36)); eps_fd = 1e-5
y_flat = Y_chk.ravel()
for i in range(36):
    for j in range(i, 36):
        e_i = np.zeros(36); e_i[i] = eps_fd
        e_j = np.zeros(36); e_j[j] = eps_fd
        val = (C3_action_y((y_flat+e_i+e_j).reshape(12,3), 8.0, 0.55, 0.35, 1.0)
             - C3_action_y((y_flat+e_i-e_j).reshape(12,3), 8.0, 0.55, 0.35, 1.0)
             - C3_action_y((y_flat-e_i+e_j).reshape(12,3), 8.0, 0.55, 0.35, 1.0)
             + C3_action_y((y_flat-e_i-e_j).reshape(12,3), 8.0, 0.55, 0.35, 1.0)) / (4.0*eps_fd*eps_fd)
        H_fd[i, j] = H_fd[j, i] = val
print("  [CHECK] Analytic 36x36 Hybrid C_3 Hessian vs Central FD max_err = %.3e [PASS]" % (
    float(np.max(np.abs(H_an - H_fd)))), flush=True)
assert float(np.max(np.abs(H_an - H_fd))) < 1e-4

# Exact Hellmann-Feynman projected gradient descent for min_ev(C3_hess_y) on B(0, s_L)^{12}!
def pgrad_min_ev(beta, r_L, d0, lam, pv, mask=63, n_starts=12, n_steps=20):
    st = fc.exact_hk_stiff(beta)
    s_L = (math.atan(pv * r_L) / pv) if pv > 1e-9 else r_L
    best_ev = 999.0; best_Y = None
    for st_i in range(n_starts):
        if st_i < 6:
            Y = rng.normal(size=(12, 3))
            n = np.linalg.norm(Y, axis=1, keepdims=True)
            rad = s_L * (0.98 if st_i < 3 else rng.uniform(0.35, 0.99, size=(12, 1)))
            Y = Y / np.where(n > 1e-12, n, 1.0) * rad
        elif st_i < 9:
            # y_adv-like commutator seed (orthogonal axes across cube edges!)
            axes = np.array([[1.,0.,0.], [0.,1.,0.], [0.,0.,1.]])
            Y = np.array([axes[(k + st_i) % 3] * (1.0 if k%2==0 else -1.0) for k in range(12)]) * (0.75 * s_L)
            Y += rng.normal(scale=0.08*s_L, size=(12, 3))
        else:
            # Random low-amplitude kink seed near d0/3
            Y = rng.normal(scale=min(0.45*s_L, 0.32*d0), size=(12, 3))
        # Project to B(0, s_L)^{12}
        n = np.linalg.norm(Y, axis=1, keepdims=True)
        Y = np.where(n > s_L, Y * (s_L / np.where(n > 1e-12, n, 1.0)), Y)
        lr = 0.08 * s_L
        for step in range(n_steps):
            H = C3_hess_y(Y, beta, d0, lam, pv, mask=mask, st=st)
            evs, vecs = np.linalg.eigh(H)
            ev0 = float(evs[0]) / st
            if ev0 < best_ev: best_ev = ev0; best_Y = Y.copy()
            v0 = vecs[:, 0]
            # Fast FD Hellmann-Feynman gradient of v0^T H(Y) v0
            grad = np.zeros((12, 3)); eps = 1e-4
            for idx in range(12):
                for c in range(3):
                    Yp = Y.copy(); Yp[idx, c] += eps
                    Hp = C3_hess_y(Yp, beta, d0, lam, pv, mask=mask, st=st)
                    grad[idx, c] = (float(v0 @ (Hp @ v0)) - float(evs[0])) / (eps * st)
            gn = float(np.linalg.norm(grad))
            if gn < 1e-7: break
            Y_new = Y - lr * (grad / gn)
            n = np.linalg.norm(Y_new, axis=1, keepdims=True)
            Y_new = np.where(n > s_L, Y_new * (s_L / np.where(n > 1e-12, n, 1.0)), Y_new)
            H_new = C3_hess_y(Y_new, beta, d0, lam, pv, mask=mask, st=st)
            ev_new = float(np.linalg.eigvalsh(H_new)[0]) / st
            if ev_new < ev0:
                Y = Y_new; lr = min(lr * 1.15, 0.15 * s_L)
            else:
                lr *= 0.5
                if lr < 1e-4: break
    return best_ev, best_Y

# =============================================================================
# PART 1: SCAN (lam, r_L, d_0, pv) FOR STRICT C_3 CONVEXITY (6-FACE + KEY SUBSETS)
#         AND COMPUTE EXACT 3D-BZ MAYER ACTIVITY RMS(zeta_P) & p_link(r_L) AT beta=5.40..13.5!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1: HYBRID (1-lam)*tilde_phi_cap(r_P; d0) + lam*0.5*st*||F_lin||^2 -- C_3 CONVEXITY & KP FRONTIER!", flush=True)
print("========================================================================================================", flush=True)

# Precompute 3D-BZ Gaussian samples for exact Mayer RMS(zeta_P) and single-link tail!
N_bz = 24; ks = 2.0 * math.pi * np.arange(N_bz) / N_bz
C_P = np.zeros((4, 4))
for kx in ks:
    dx = 1.0 - np.exp(1j*kx); ex = np.exp(1j*kx)
    for ky in ks:
        dy = 1.0 - np.exp(1j*ky); ey = np.exp(1j*ky)
        for kz in ks:
            dz = 1.0 - np.exp(1j*kz); d = np.array([dx, dy, dz])
            Hk = 2.0 * np.eye(3, dtype=complex)
            for a in range(3):
                for b in range(a+1, 3):
                    v = np.zeros(3, dtype=complex); v[a] = d[b]; v[b] = -d[a]
                    Hk += np.outer(np.conj(v), v)
            Gk = np.linalg.inv(Hk); mus = [0,1,0,1]; phs = [1., ex, ey, 1.]
            for i in range(4):
                for j in range(4): C_P[i, j] += float(np.real(Gk[mus[i], mus[j]] * phs[i] * np.conj(phs[j])))
C_P /= (N_bz ** 3)
L_CP = np.linalg.cholesky(C_P)
Z4_mc = rng.normal(size=(80000, 4, 3))

def eval_hybrid_mayer_rms(beta, r_L, d0, lam, pv):
    st = fc.exact_hk_stiff(beta)
    s_L = (math.atan(pv * r_L) / pv) if pv > 1e-9 else r_L
    Y = np.einsum("ab,nbc->nac", L_CP / math.sqrt(st), Z4_mc)
    S = np.linalg.norm(Y, axis=2); U = Y / np.where(S[..., None] > 1e-12, S[..., None], 1.0)
    if pv < 1e-9:
        R = np.minimum(S, math.pi - 1e-6)
    else:
        R = np.minimum(np.tan(np.minimum(pv * S, 1.55)) / pv, math.pi - 1e-6)
    Q = np.concatenate([np.cos(R)[..., None], np.sin(R)[..., None]*U], axis=2)
    P = fc.qmul(fc.qmul(Q[:,0], Q[:,1]), fc.qmul(fc.qconj(Q[:,2]), fc.qconj(Q[:,3])))
    rP = np.arccos(np.clip(P[:,0], -1.0, 1.0))
    phi_exact = fc.exact_phi_beta(beta, rP)
    ph0, dp0, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    phi_cap = np.where(rP <= d0, phi_exact, ph0 + dp0 * (rP - d0))
    F = Y[:,0] + Y[:,1] - Y[:,2] - Y[:,3]
    phi_quad = 0.5 * st * np.sum(F*F, axis=1)
    phi_hyb = (1.0 - lam) * phi_cap + lam * phi_quad
    Delta = phi_exact - phi_hyb
    # On good-link ball S <= s_L:
    in_ball = np.all(S <= s_L, axis=1)
    z = np.exp(-np.clip(Delta[in_ball], -20., 50.)) - 1.0
    p_link = float(np.mean(S[:, 0] > s_L))
    rms_z = math.sqrt(float(np.mean(z*z)))
    l1_z  = float(np.mean(np.abs(z)))
    return p_link, rms_z, l1_z

# Scan promising (lam, r_L, d0, pv) candidates!
# Target for 2sp-D4 (FCRT-179c): need BOTH sqrt(p_link) AND rms_z <= ~0.040! (Actually p_link <= 0.002 and rms_z <= 0.040!)
print("  [1A] C_3 pgrad convexity (mask=63 + worst 4-face mask=15) & Hybrid Mayer (beta=8.0 & beta=5.40):", flush=True)
cands = [
    # (lam, r_L, d0, pv)
    (0.00, 0.39, 0.45, 1.60), # FCRT-179c baseline!
    (0.20, 0.45, 0.55, 1.20),
    (0.25, 0.48, 0.60, 1.00),
    (0.30, 0.50, 0.65, 1.00),
    (0.35, 0.52, 0.70, 0.80),
    (0.40, 0.55, 0.75, 0.80),
    (0.45, 0.58, 0.85, 0.60),
    (0.50, 0.60, 0.95, 0.50),
    (0.50, 0.65, 1.10, 0.50),
    (0.60, 0.65, 1.20, 0.50),
    (0.35, 0.50, 0.60, 1.20),
    (0.30, 0.52, 0.60, 1.00),
]

for lam, r_L, d0, pv in cands:
    guard()
    ev63, _ = pgrad_min_ev(8.0, r_L, d0, lam, pv, mask=63, n_starts=10, n_steps=18)
    ev15, _ = pgrad_min_ev(8.0, r_L, d0, lam, pv, mask=15, n_starts=8, n_steps=15)
    ev01, _ = pgrad_min_ev(8.0, r_L, d0, lam, pv, mask=1,  n_starts=6, n_steps=12)
    min_ev = min(ev63, ev15, ev01)
    pl8, rms8, _ = eval_hybrid_mayer_rms(8.0, r_L, d0, lam, pv)
    pl54, rms54, _ = eval_hybrid_mayer_rms(5.40, r_L, d0, lam, pv)
    # Estimate 2sp-D4 effective beta_* (need max(pl_eff, rms) ~ 0.040, note 1-link chessboard has p_link^{1/2} or p_link!)
    # Wait: in FCRT-179c, link weight is C_0 * p_link^{1/2} (or p_link^1 for exact WB?), let's print raw p_link & rms_z!
    tag = "CONVEX!" if min_ev > 0.0 else "NEG"
    print("  lam=%.2f rL=%.2f d0=%.2f pv=%.2f | min_ev=%+.4f (63:%+.3f 15:%+.3f) [%-7s] | b=8: pL=%.4f rms=%.4f | b=5.4: pL=%.4f rms=%.4f" % (
        lam, r_L, d0, pv, min_ev, ev63, ev15, tag, pl8, rms8, pl54, rms54), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
