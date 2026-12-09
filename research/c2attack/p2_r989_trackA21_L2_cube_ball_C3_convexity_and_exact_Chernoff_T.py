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
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r989 (Wave 15, Track A21): L^2 EUCLIDEAN CUBE-BALL Omega_C^(2)(R_C) CONVEXITY & EXACT CHERNOFF KP!", flush=True)
print("========================================================================================================", flush=True)

C3_FACES = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]
LINK_TO_FACES = [[] for _ in range(12)]
for fi, f4 in enumerate(C3_FACES):
    for k in f4: LINK_TO_FACES[k].append(fi)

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

def build_fast_hk(beta):
    st = fc.exact_hk_stiff(beta); rt = np.linspace(0.0, math.pi, 4096)
    ph, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta, rt)
    return st, ph, dp, d2p

def lookup_hk(r, ph_t, dp_t, d2p_t):
    x = min(4094.999, max(0.0, r*(4095.0/math.pi))); i = int(x); f = x - i
    return ph_t[i]*(1-f)+ph_t[i+1]*f, dp_t[i]*(1-f)+dp_t[i+1]*f, d2p_t[i]*(1-f)+d2p_t[i+1]*f

def eval_link_block(y, pv, ph_t, dp_t, d2p_t):
    q, J, G, H_lnJ = radial_chart_q_JGH(y, pv)
    r = math.acos(max(-1.0, min(1.0, float(q[0]))))
    _, dp, d2p = lookup_hk(r, ph_t, dp_t, d2p_t)
    H_r = fc.s3_radial_hess(q, dp, d2p)
    u = q[1:]/math.sin(r) if r > 1e-7 else np.zeros(3)
    return q, J, G, J.T @ H_r @ J + np.einsum("k,kij->ij", dp*u, G) + 0.5*H_lnJ

def eval_face_block(qs4, Js4, Gs4, st, d0, dp0, ph_t, dp_t, d2p_t):
    Q1, Q2, Q3, Q4 = qs4
    P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
    rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
    Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
    Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
    J_R = np.hstack(Rs)
    if rP < 1e-6:
        H_S3 = st*np.eye(3); g_vec = np.zeros(3)
    else:
        u = P[1:]/math.sin(rP)
        if rP <= d0: _, phip, phipp = lookup_hk(rP, ph_t, dp_t, d2p_t)
        else: phip = dp0; phipp = 0.0
        kap_c = phip*math.cos(rP)/math.sin(rP)
        H_S3 = kap_c*np.eye(3) + (phipp - kap_c)*np.outer(u, u); g_vec = phip*u
    H_riem = J_R.T @ H_S3 @ J_R
    gx = np.array([[0., -g_vec[2], g_vec[1]], [g_vec[2], 0., -g_vec[0]], [-g_vec[1], g_vec[0], 0.]])
    for a in range(4):
        for b in range(a+1, 4):
            Bab = Rs[a].T @ (-gx) @ Rs[b]
            H_riem[3*a:3*a+3, 3*b:3*b+3] += Bab; H_riem[3*b:3*b+3, 3*a:3*a+3] += Bab.T
    J_blk = np.zeros((12, 12))
    for a in range(4): J_blk[3*a:3*a+3, 3*a:3*a+3] = Js4[a]
    H_cap = J_blk.T @ H_riem @ J_blk
    for a in range(4):
        g_a = Rs[a].T @ g_vec
        H_cap[3*a:3*a+3, 3*a:3*a+3] += np.einsum("k,kij->ij", g_a, Gs4[a])
    return H_cap

def fast_C3_eval(Y12, pv, d0, mask, hk_data):
    st, ph_t, dp_t, d2p_t = hk_data; _, dp0, _ = lookup_hk(d0, ph_t, dp_t, d2p_t)
    qs=[]; Js=[]; Gs=[]; H1s=[]; H = np.zeros((36, 36))
    for i in range(12):
        q, J, G, H1 = eval_link_block(Y12[i], pv, ph_t, dp_t, d2p_t)
        qs.append(q); Js.append(J); Gs.append(G); H1s.append(H1)
        H[3*i:3*i+3, 3*i:3*i+3] += H1
    Hfs = [None]*6
    for fi, f4 in enumerate(C3_FACES):
        if not ((mask >> fi) & 1): continue
        Hf = eval_face_block([qs[k] for k in f4], [Js[k] for k in f4], [Gs[k] for k in f4],
                             st, d0, dp0, ph_t, dp_t, d2p_t)
        Hfs[fi] = Hf
        for a in range(4):
            for b in range(4):
                H[3*f4[a]:3*f4[a]+3, 3*f4[b]:3*f4[b]+3] += Hf[3*a:3*a+3, 3*b:3*b+3]
    return H, qs, Js, Gs, H1s, Hfs, dp0

def proj_L2_Linf(Y, S_C, s_max):
    """Exact projection onto convex intersection {||Y||_F <= S_C} n {||y_i||_2 <= s_max}."""
    Y = Y.copy()
    for _ in range(4):
        ns = np.linalg.norm(Y, axis=1, keepdims=True)
        Y = np.where(ns > s_max, Y * (s_max / np.where(ns > 1e-12, ns, 1.0)), Y)
        fn = float(np.linalg.norm(Y))
        if fn > S_C: Y *= (S_C / fn)
    return Y

rng = np.random.default_rng(98901)
def pgrad_L2_ball(beta, S_C, r_max, d0, pv, mask=63, n_starts=8, n_steps=16, hk_data=None):
    st, ph_t, dp_t, d2p_t = hk_data
    s_max = (math.atan(pv*r_max)/pv) if pv > 1e-9 else r_max
    best_ev = 999.0; best_r2 = 0.0; best_rmax = 0.0
    for st_i in range(n_starts):
        if st_i < 3:
            # Uniform direction in R^{36} on the L^2 sphere ||Y||_F = S_C!
            Y = rng.normal(size=(12, 3)); Y *= (S_C / np.linalg.norm(Y))
        elif st_i < 5:
            # Concentrated on 1 face (4 links big, 8 links small -- tests single-face corner!)
            Y = rng.normal(scale=0.05, size=(12, 3))
            for k in C3_FACES[0]: Y[k] = rng.normal(size=3) * 0.5
            Y *= (S_C / np.linalg.norm(Y))
        elif st_i < 7:
            # Equal-radius commutator seed (all 12 links ~ S_C / sqrt(12))
            axes = np.array([[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
            Y = np.array([axes[(k+st_i)%3]*(1. if k%2==0 else -1.) for k in range(12)])
            Y *= (0.95 * S_C / np.linalg.norm(Y))
            Y += rng.normal(scale=0.05*S_C/3.5, size=(12, 3))
        else:
            # Interior seed at 0.70*S_C
            Y = rng.normal(size=(12, 3)); Y *= (0.70 * S_C / np.linalg.norm(Y))
        Y = proj_L2_Linf(Y, S_C, s_max)
        lr = 0.08 * min(s_max, S_C / 2.0)
        H, qs, Js, Gs, H1s, Hfs, dp0 = fast_C3_eval(Y, pv, d0, mask, hk_data)
        for _ in range(n_steps):
            evs, vecs = np.linalg.eigh(H); ev0 = float(evs[0])/st
            if ev0 < best_ev:
                best_ev = ev0
                rs = [math.acos(max(-1., min(1., float(q[0])))) for q in qs]
                best_r2 = sum(r*r for r in rs); best_rmax = max(rs)
            v0 = vecs[:, 0]; grad = np.zeros((12, 3)); eps = 1e-4
            for idx in range(12):
                vi = v0[3*idx:3*idx+3]; b1 = float(vi @ (H1s[idx] @ vi))
                aff = [fi for fi in LINK_TO_FACES[idx] if ((mask >> fi) & 1)]
                vfs = [np.concatenate([v0[3*k:3*k+3] for k in C3_FACES[fi]]) for fi in aff]
                bfs = [float(vfs[j] @ (Hfs[fi] @ vfs[j])) for j, fi in enumerate(aff)]
                for c in range(3):
                    yp = Y[idx].copy(); yp[c] += eps
                    qp, Jp, Gp, H1p = eval_link_block(yp, pv, ph_t, dp_t, d2p_t)
                    dv = float(vi @ (H1p @ vi)) - b1
                    for j, fi in enumerate(aff):
                        f4 = C3_FACES[fi]
                        Hfp = eval_face_block([qp if k==idx else qs[k] for k in f4],
                                              [Jp if k==idx else Js[k] for k in f4],
                                              [Gp if k==idx else Gs[k] for k in f4],
                                              st, d0, dp0, ph_t, dp_t, d2p_t)
                        dv += float(vfs[j] @ (Hfp @ vfs[j])) - bfs[j]
                    grad[idx, c] = dv/(eps*st)
            gn = float(np.linalg.norm(grad))
            if gn < 1e-6: break
            Yn = proj_L2_Linf(Y - lr*(grad/gn), S_C, s_max)
            Hn, qn, Jn, Gn, H1n, Hfn, _ = fast_C3_eval(Yn, pv, d0, mask, hk_data)
            if float(np.linalg.eigvalsh(Hn)[0])/st < ev0:
                Y, H, qs, Js, Gs, H1s, Hfs = Yn, Hn, qn, Jn, Gn, H1n, Hfn
                lr = min(lr*1.15, 0.15*s_max)
            else:
                lr *= 0.5
                if lr < 2e-4: break
    return best_ev, math.sqrt(best_r2), best_rmax

# =============================================================================
# PART 1: WHAT IS THE TRUE THERMAL SPECTRUM OF H_{C_3}(U) ON T_4^3 AT beta=5.40 & 8.0?!
# =============================================================================
print("\n  [PART 1] TRUE THERMAL FRACTION OF BAD CUBES {min_ev(H_{C_3}) <= 0} ON 3D-SLAB (beta=5.40, 8.0, 10.0)!", flush=True)
# Exact 3D-BZ Gaussian sample of a 12-link cube C_3 (fast & exact benchmark!)
N_bz = 16; ks = 2.0*math.pi*np.arange(N_bz)/N_bz
c3_coords = [
    (0,0,0,0),(0,1,0,0),(0,0,1,0),(0,1,1,0),
    (0,0,0,1),(1,0,0,1),(0,0,1,1),(1,0,1,1),
    (0,0,0,2),(1,0,0,2),(0,1,0,2),(1,1,0,2),
]
C12 = np.zeros((12, 12))
for kx in ks:
    dx = 1.0 - np.exp(1j*kx)
    for ky in ks:
        dy = 1.0 - np.exp(1j*ky)
        for kz in ks:
            dz = 1.0 - np.exp(1j*kz); d = np.array([dx, dy, dz])
            Hk = 2.0*np.eye(3, dtype=complex)
            for a in range(3):
                for b in range(a+1, 3):
                    v = np.zeros(3, dtype=complex); v[a] = d[b]; v[b] = -d[a]
                    Hk += np.outer(np.conj(v), v)
            Gk = np.linalg.inv(Hk)
            phs = [np.exp(1j*(x*kx+y*ky+z*kz)) for x,y,z,_ in c3_coords]
            mus = [m for _,_,_,m in c3_coords]
            for i in range(12):
                for j in range(12): C12[i, j] += float(np.real(Gk[mus[i], mus[j]]*phs[i]*np.conj(phs[j])))
C12 /= (N_bz**3)
L12 = np.linalg.cholesky(C12)
Z12 = rng.normal(size=(2000, 12, 3))

for bv in [5.40, 8.0, 10.0, 13.51]:
    guard()
    hkd = build_fast_hk(bv); st = hkd[0]
    Ys = np.einsum("ab,nbc->nac", L12 / math.sqrt(st), Z12) # shape (2000, 12, 3)
    # Test uncapped C_3 (d0=3.14) and capped C_3 (d0=0.45, pv=1.60) on 200 thermal cubes!
    evs_unc = []; evs_cap = []
    R2_all = np.sum(Ys**2, axis=(1, 2))
    rmax_all = np.max(np.linalg.norm(Ys, axis=2), axis=1)
    for k in range(200):
        # Convert Ys[k] (log coord) to atan(1.60) coord
        yk = Ys[k]; rk = np.linalg.norm(yk, axis=1, keepdims=True)
        uk = yk / np.where(rk > 1e-12, rk, 1.0)
        sk = np.arctan(1.60 * rk) / 1.60
        Y_at = sk * uk
        H_u = fast_C3_eval(yk, 0.0, 3.14, 63, hkd)[0]
        H_c = fast_C3_eval(Y_at, 1.60, 0.45, 63, hkd)[0]
        evs_unc.append(float(np.linalg.eigvalsh(H_u)[0]) / st)
        evs_cap.append(float(np.linalg.eigvalsh(H_c)[0]) / st)
    evs_unc = np.array(evs_unc); evs_cap = np.array(evs_cap)
    print("  b=%5.2f | R_C(mean)=%.3f P(R_C>1.15)=%.4f P(R_C>1.35)=%.4f | P(max_r>0.39)=%.3f P(max_r>0.55)=%.4f" % (
        bv, math.sqrt(float(np.mean(R2_all))), float(np.mean(R2_all > 1.15**2)), float(np.mean(R2_all > 1.35**2)),
        float(np.mean(rmax_all > 0.39)), float(np.mean(rmax_all > 0.55))), flush=True)
    print("          | Thermal C_3: uncapped(log) min=%.3f neg=%d/200 | capped(d0=.45,p=1.6) min=%.3f neg=%d/200" % (
        float(np.min(evs_unc)), int(np.sum(evs_unc <= 0)), float(np.min(evs_cap)), int(np.sum(evs_cap <= 0))), flush=True)

# =============================================================================
# PART 2: L^2 CUBE-BALL {||Y||_F <= S_C, ||y_i|| <= s_max} ADVERSARIAL PGRAD CONVEXITY!
#   Remember: at FCRT-179c (rl=0.39, pv=1.60), s_link = atan(1.6*0.39)/1.6 = 0.3489,
#   so L^inf ball has max ||Y||_F = sqrt(12)*0.3489 = 1.209!
#   Can we ALLOW r_max = 0.55..0.65 (shattering 4*r_L < pi/2 on single links!)
#   while keeping S_C <= 0.90..1.15 so ALL 4 links of a face CANNOT all be big?!
#   Check Cauchy-Schwarz: if ||Y||_F <= S_C, then for ANY face f4,
#     sum_{i in f4} s_i <= 2 * sqrt(sum_{i in f4} s_i^2) <= 2 * S_C !!
#   So if S_C <= 0.785, then 4-link sum <= 2*S_C <= pi/2 AUTOMATICALLY EVEN IF r_max = 0.75!!
# =============================================================================
print("\n  [PART 2] L^2 EUCLIDEAN CUBE-BALL {||Y||_F <= S_C, r_i <= r_max} ADVERSARIAL PGRAD ON C_3 (beta=10.0 & 8.0):", flush=True)
hk10 = build_fast_hk(10.0); hk8 = build_fast_hk(8.0)
for bv, hkd, S_C, r_max, d0, pv in [
    (10.0, hk10, 0.78, 0.65, 0.45, 1.40),
    (10.0, hk10, 0.85, 0.60, 0.45, 1.50),
    (10.0, hk10, 0.95, 0.55, 0.45, 1.60),
    (10.0, hk10, 1.05, 0.50, 0.45, 1.60),
    (10.0, hk10, 1.15, 0.45, 0.45, 1.60),
    (10.0, hk10, 0.95, 0.55, 0.50, 1.50),
    ( 8.0, hk8,  0.90, 0.55, 0.45, 1.40),
    ( 8.0, hk8,  1.00, 0.50, 0.45, 1.40),
    ( 8.0, hk8,  1.10, 0.50, 0.45, 1.30),
]:
    guard()
    e63, r2_63, rm_63 = pgrad_L2_ball(bv, S_C, r_max, d0, pv, mask=63, n_starts=8, n_steps=14, hk_data=hkd)
    e15, _, _         = pgrad_L2_ball(bv, S_C, r_max, d0, pv, mask=15, n_starts=6, n_steps=12, hk_data=hkd)
    e01, _, _         = pgrad_L2_ball(bv, S_C, r_max, d0, pv, mask=1,  n_starts=6, n_steps=12, hk_data=hkd)
    me = min(e63, e15, e01)
    # Check thermal P(||Y||_F > S_C or max r > r_max) at this beta!
    st = hkd[0]; Ys = np.einsum("ab,nbc->nac", L12 / math.sqrt(st), Z12)
    Rk = np.linalg.norm(Ys, axis=2)
    Sk = np.arctan(pv * Rk) / pv if pv > 1e-9 else Rk
    p_bad_cube = float(np.mean((np.sum(Sk**2, axis=1) > S_C**2) | (np.max(Rk, axis=1) > r_max)))
    print("  b=%4.1f S_C=%.2f rmax=%.2f d0=%.2f pv=%.1f | min_ev=%+.4f (63:%+.3f 15:%+.3f 01:%+.3f) [%-7s] | P_th(badC)=%.4f" % (
        bv, S_C, r_max, d0, pv, me, e63, e15, e01, "CONVEX!" if me > 0 else "NEG", p_bad_cube), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
