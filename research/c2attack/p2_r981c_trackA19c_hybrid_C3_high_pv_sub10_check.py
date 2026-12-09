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
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 100_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r981c (Wave 13, Track A19c): HYBRID QUADRATIC+CAPPED C_3 WITH HIGH pv (1.2..1.8) -- SUB-10 CHECK!", flush=True)
print("========================================================================================================", flush=True)

C3_FACES = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]
LINK_TO_FACES = [[] for _ in range(12)]
for fi, f4 in enumerate(C3_FACES):
    for k in f4: LINK_TO_FACES[k].append(fi)

_EPS3 = np.zeros((3, 3, 3), dtype=np.float64)
_EPS3[0,1,2] = _EPS3[1,2,0] = _EPS3[2,0,1] = 1.0
_EPS3[0,2,1] = _EPS3[2,1,0] = _EPS3[1,0,2] = -1.0
_F_QUAD_12 = np.zeros((12, 12), dtype=np.float64)
_SGN4 = [1.0, 1.0, -1.0, -1.0]
for a in range(4):
    for b in range(4): _F_QUAD_12[3*a:3*a+3, 3*b:3*b+3] = (_SGN4[a]*_SGN4[b])*np.eye(3)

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

def eval_face_block(qs4, Js4, Gs4, st, d0, dp0, lam, ph_t, dp_t, d2p_t):
    H12 = (lam * st) * _F_QUAD_12
    if lam >= 1.0 - 1e-12: return H12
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
    return H12 + (1.0 - lam)*H_cap

def fast_C3_eval(Y12, pv, d0, lam, mask, hk_data):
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
                             st, d0, dp0, lam, ph_t, dp_t, d2p_t)
        Hfs[fi] = Hf
        for a in range(4):
            for b in range(4):
                H[3*f4[a]:3*f4[a]+3, 3*f4[b]:3*f4[b]+3] += Hf[3*a:3*a+3, 3*b:3*b+3]
    return H, qs, Js, Gs, H1s, Hfs, dp0

rng = np.random.default_rng(98103)
def fast_pgrad(beta, r_L, d0, lam, pv, mask=63, n_starts=6, n_steps=14, hk_data=None):
    st, ph_t, dp_t, d2p_t = hk_data
    s_L = (math.atan(pv*r_L)/pv) if pv > 1e-9 else r_L
    best_ev = 999.0
    for st_i in range(n_starts):
        if st_i < 2:
            Y = rng.normal(size=(12, 3)); n = np.linalg.norm(Y, axis=1, keepdims=True)
            Y = Y/np.where(n>1e-12, n, 1.0)*(0.98*s_L)
        elif st_i < 4:
            axes = np.array([[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
            Y = np.array([axes[(k+st_i)%3]*(1. if k%2==0 else -1.) for k in range(12)])*(0.80*s_L)
            Y += rng.normal(scale=0.08*s_L, size=(12, 3))
        else:
            Y = rng.normal(scale=min(0.45*s_L, 0.35*d0), size=(12, 3))
        n = np.linalg.norm(Y, axis=1, keepdims=True)
        Y = np.where(n > s_L, Y*(s_L/np.where(n>1e-12, n, 1.0)), Y)
        lr = 0.10*s_L
        H, qs, Js, Gs, H1s, Hfs, dp0 = fast_C3_eval(Y, pv, d0, lam, mask, hk_data)
        for _ in range(n_steps):
            evs, vecs = np.linalg.eigh(H); ev0 = float(evs[0])/st
            if ev0 < best_ev: best_ev = ev0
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
                                              st, d0, dp0, lam, ph_t, dp_t, d2p_t)
                        dv += float(vfs[j] @ (Hfp @ vfs[j])) - bfs[j]
                    grad[idx, c] = dv/(eps*st)
            gn = float(np.linalg.norm(grad))
            if gn < 1e-6: break
            Yn = Y - lr*(grad/gn); n = np.linalg.norm(Yn, axis=1, keepdims=True)
            Yn = np.where(n > s_L, Yn*(s_L/np.where(n>1e-12, n, 1.0)), Yn)
            Hn, qn, Jn, Gn, H1n, Hfn, _ = fast_C3_eval(Yn, pv, d0, lam, mask, hk_data)
            if float(np.linalg.eigvalsh(Hn)[0])/st < ev0:
                Y, H, qs, Js, Gs, H1s, Hfs = Yn, Hn, qn, Jn, Gn, H1n, Hfn
                lr = min(lr*1.15, 0.16*s_L)
            else:
                lr *= 0.5
                if lr < 2e-4: break
    return best_ev

hk10 = build_fast_hk(10.0); hk9 = build_fast_hk(9.0); hk8 = build_fast_hk(8.0)

cands = [
    (10.0, hk10, 0.15, 0.43, 0.52, 1.40),
    (10.0, hk10, 0.20, 0.44, 0.54, 1.40),
    (10.0, hk10, 0.20, 0.45, 0.55, 1.50),
    (10.0, hk10, 0.25, 0.46, 0.56, 1.40),
    (10.0, hk10, 0.25, 0.46, 0.58, 1.50),
    (10.0, hk10, 0.30, 0.48, 0.60, 1.40),
    ( 9.0, hk9,  0.25, 0.46, 0.56, 1.40),
    ( 9.0, hk9,  0.30, 0.48, 0.60, 1.40),
    ( 8.0, hk8,  0.30, 0.48, 0.60, 1.40),
    ( 8.0, hk8,  0.35, 0.50, 0.62, 1.30),
    ( 8.0, hk8,  0.40, 0.52, 0.65, 1.30),
]
for bv, hkd, lam, rL, d0, pv in cands:
    guard()
    e63 = fast_pgrad(bv, rL, d0, lam, pv, mask=63, n_starts=6, n_steps=14, hk_data=hkd)
    e15 = fast_pgrad(bv, rL, d0, lam, pv, mask=15, n_starts=5, n_steps=12, hk_data=hkd)
    e01 = fast_pgrad(bv, rL, d0, lam, pv, mask=1,  n_starts=4, n_steps=10, hk_data=hkd)
    me = min(e63, e15, e01)
    print("  b=%5.1f lam=%.2f rL=%.2f d0=%.2f pv=%.2f | min_ev=%+.4f (63:%+.3f 15:%+.3f 01:%+.3f) [%s]" % (
        bv, lam, rL, d0, pv, me, e63, e15, e01, "CONVEX!!" if me > 0.0 else "NEG"), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
