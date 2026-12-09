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
peak_bytes = 100_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r997 (Wave 16, Track A23/D): DOES 2-CUBE BRICK / T_2^3 BEAT SINGLE-CUBE C_3 ON d_0 > 0.45?!", flush=True)
print("========================================================================================================", flush=True)

# On T_2^3 (24 links, 24 plaquettes = 4 even cubes C_3, EVERY link shared by 2 even cubes!):
# Test whether min_ev(H_{T_2^3}) is strictly higher than min_ev(H_{C_3}) at (rl=0.52, d0=0.45, 0.50, 0.55, p=1.90)!
# Remember: if a single-cube adversary y_adv CANNOT be tiled compatibly across 2 adjacent even cubes sharing a vertex/edge
# (Wait: even cubes on Z^3 only share VERTICES and EDGES — wait: cube (0,0,0) and cube (1,1,0) share the edge (1,1,0)-(1,1,1)z!
#  So a 2x2x2 block of 4 even cubes = T_2^3 shares EVERY edge between 2 even cubes!),
# let's check directly whether y_adv tiled by reflections onto T_2^3 gives the SAME min_ev or HIGHER!

_EPS3 = np.zeros((3, 3, 3), dtype=np.float64)
_EPS3[0,1,2] = _EPS3[1,2,0] = _EPS3[2,0,1] = 1.0
_EPS3[0,2,1] = _EPS3[2,1,0] = _EPS3[1,0,2] = -1.0

def radial_chart_q_JGH(y, pv):
    s = float(np.linalg.norm(y))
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

# Build T_2^3 (24 links, 24 plaquettes)
def lid(x, y, z, mu): return (((x%2)*4 + (y%2)*2 + (z%2))*3 + mu)
t23_plaqs = []
for x in range(2):
    for y in range(2):
        for z in range(2):
            t23_plaqs.append((lid(x,y,z,0), lid(x+1,y,z,1), lid(x,y+1,z,0), lid(x,y,z,1)))
            t23_plaqs.append((lid(x,y,z,0), lid(x+1,y,z,2), lid(x,y,z+1,0), lid(x,y,z,2)))
            t23_plaqs.append((lid(x,y,z,1), lid(x,y+1,z,2), lid(x,y,z+1,1), lid(x,y,z,2)))

def eval_T23(Y24, pv, bv, stv, d0):
    qs=[]; Js=[]; Gs=[]; Hs=[]
    for i in range(24):
        q, J, G, H = radial_chart_q_JGH(Y24[i], pv)
        qs.append(q); Js.append(J); Gs.append(G); Hs.append(H)
    gR = np.zeros((24, 3)); HR = np.zeros((72, 72))
    for i in range(24):
        q = qs[i]; r = math.acos(max(-1., min(1., float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bv, r)
        if r > 1e-8: gR[i] += 2.0*dp*(q[1:]/math.sin(r))
        HR[3*i:3*i+3, 3*i:3*i+3] += 2.0*fc.s3_radial_hess(q, dp, d2p)
    for (a,b,c,d) in t23_plaqs:
        H12, gP, Rs = capped_12x12_hess(qs[a], qs[b], qs[c], qs[d], bv, d0, stv)
        ids = [a,b,c,d]
        for idx_k, li in enumerate(ids): gR[li] += Rs[idx_k].T @ gP
        for ii in range(4):
            for jj in range(4): HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    Jb = np.zeros((72, 72))
    for i in range(24): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]
    Hy = Jb.T @ HR @ Jb
    for i in range(24): Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i]) + Hs[i]
    return 0.5*(Hy + Hy.T)

# Also check C_3 directly
C3_FACES = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]
def eval_C3(Y12, pv, bv, stv, d0):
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
    for (a,b,c,d) in C3_FACES:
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

rng = np.random.default_rng(99701)
for bv, rl, d0, pv in [(10.0, 0.52, 0.50, 1.90), (8.0, 0.55, 0.55, 1.80), (6.0, 0.60, 0.65, 1.60)]:
    stv = fc.exact_hk_stiff(bv); s_link = math.atan(pv*rl)/pv
    # Find bad T_2^3 config directly by 15 random starts + 10-step coordinate pgrad!
    best_t23 = 999.0; best_c3 = 999.0
    for k in range(30):
        rad = s_link * (1.0 if k < 10 else rng.uniform(0.4, 0.98))
        Y = rng.normal(size=(24, 3)); Y = Y/np.linalg.norm(Y, axis=1, keepdims=True)*rad
        ev = float(np.linalg.eigvalsh(eval_T23(Y, pv, bv, stv, d0))[0]) / stv
        if ev < best_t23: best_t23 = ev; Y_best = Y.copy()
        Y12 = Y[:12]
        evc = float(np.linalg.eigvalsh(eval_C3(Y12, pv, bv, stv, d0))[0]) / stv
        if evc < best_c3: best_c3 = evc
    # Run 8-step pgrad on T_2^3 from best_t23!
    Y = Y_best.copy(); H0 = eval_T23(Y, pv, bv, stv, d0)
    evs, vecs = np.linalg.eigh(H0); ev_c = float(evs[0])/stv; v0 = vecs[:, 0]; lr = 0.08*s_link
    for _ in range(8):
        grad = np.zeros((24, 3))
        for i in range(24):
            for c in range(3):
                Yp = Y.copy(); Yp[i, c] += 1e-4
                grad[i, c] = float(v0 @ ((eval_T23(Yp, pv, bv, stv, d0) - H0) @ v0))/(1e-4*stv)
        gn = float(np.linalg.norm(grad))
        if gn < 1e-7: break
        Yn = Y - lr*(grad/gn); ns = np.linalg.norm(Yn, axis=1, keepdims=True)
        Yn = np.where(ns > s_link, Yn*(s_link/np.where(ns>1e-12, ns, 1.)), Yn)
        Hn = eval_T23(Yn, pv, bv, stv, d0); en, vn = np.linalg.eigh(Hn); ev2 = float(en[0])/stv
        if ev2 < ev_c: Y, H0, ev_c, v0 = Yn, Hn, ev2, vn[:, 0]; best_t23 = min(best_t23, ev_c)
        else: lr *= 0.4
    print("  b=%4.1f (rl=%.2f d0=%.2f p=%.1f) | T_2^3 min_ev/st (2*diag!) = %+.4f | C_3 rnd = %+.4f" % (
        bv, rl, d0, pv, best_t23, best_c3), flush=True)

print("DONE in %.1fs" % (time.time() - t0), flush=True)
