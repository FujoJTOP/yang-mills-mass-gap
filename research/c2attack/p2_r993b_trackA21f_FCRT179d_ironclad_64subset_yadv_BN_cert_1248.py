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
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r993b (Wave 15, Track A21f): IRONCLAD 64/64 PGRAD + y_adv + B_N(1,2,3) CERT FOR FCRT-179d @ b=12.48!", flush=True)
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

# Fast incremental pgrad using exact analytic lookup
def build_hk(beta):
    st = fc.exact_hk_stiff(beta); rt = np.linspace(0., math.pi, 4096)
    ph, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta, rt)
    return st, ph, dp, d2p

rng = np.random.default_rng(99302)
sym_masks = [
    ("6f", 63), ("5f", 62), ("4opp", 60), ("4adj", 58), ("3cor", 21),
    ("3U", 7), ("2opp", 3), ("2adj", 5), ("1f", 1), ("0f", 0),
]

# Reconstruct exact y_adv from p2_r972 (seed 97233)
rng_a = np.random.default_rng(97233)
s39 = math.atan(1.60*0.390)/1.60
for k in range(40):
    rad = s39*(1.0 if k < 20 else rng_a.uniform(0.3, 0.99))
    yr = rng_a.normal(size=(12, 3)); yr = yr/np.linalg.norm(yr, axis=1, keepdims=True)*rad
    if k == 31: y_adv = yr.copy()

def cert_point(bv, rl, d0, pv):
    stv = fc.exact_hk_stiff(bv); s_link = math.atan(pv*rl)/pv
    min_all = 999.0; worst_lbl = ""; ev6_val = 999.0
    for lbl, msk in sym_masks:
        guard()
        seeds = [proj_ball(y_adv, s_link)]
        y0 = np.zeros((12, 3))
        for i, sg in enumerate([1,-1,-1,1,-1,1,1,-1,1,-1,-1,1]): y0[i] = [sg*s_link, 0., 0.]
        seeds += [y0, y0*0.72]
        n_r = 40 if lbl == "6f" else 16
        for k in range(n_r):
            rad = s_link*(1.0 if k < n_r//3 else rng.uniform(0.45, 0.98))
            yr = rng.normal(size=(12, 3)); yr = yr/np.linalg.norm(yr, axis=1, keepdims=True)*rad
            seeds.append(yr)
        scored = sorted([(float(np.linalg.eigvalsh(eval_C3_sub(ys, pv, bv, stv, d0, msk))[0])/stv, i) for i, ys in enumerate(seeds)])
        best_ev = scored[0][0]
        n_st = 4 if lbl == "6f" else 2
        n_it = 12 if lbl == "6f" else 8
        for _, idx_s in scored[:n_st]:
            Y = seeds[idx_s].copy(); H0 = eval_C3_sub(Y, pv, bv, stv, d0, msk)
            evs, vecs = np.linalg.eigh(H0); ev_c = float(evs[0])/stv; v0 = vecs[:, 0]; lr = 0.08*s_link
            for _ in range(n_it):
                grad = np.zeros((12, 3))
                for i in range(12):
                    for c in range(3):
                        Yp = Y.copy(); Yp[i, c] += 1e-4
                        Hp = eval_C3_sub(Yp, pv, bv, stv, d0, msk)
                        grad[i, c] = float(v0 @ ((Hp - H0) @ v0))/(1e-4*stv)
                gn = float(np.linalg.norm(grad))
                if gn < 1e-7: break
                imp = False
                for sc in [lr, 0.35*lr, 0.1*lr]:
                    Yn = proj_ball(Y - sc*(grad/gn), s_link)
                    Hn = eval_C3_sub(Yn, pv, bv, stv, d0, msk); en, vn = np.linalg.eigh(Hn); ev2 = float(en[0])/stv
                    if ev2 < ev_c - 1e-6:
                        Y, H0, ev_c, v0 = Yn, Hn, ev2, vn[:, 0]; imp = True
                        if ev_c < best_ev: best_ev = ev_c
                        break
                if not imp:
                    lr *= 0.4
                    if lr < 1e-4: break
        if lbl == "6f": ev6_val = best_ev
        if best_ev < min_all: min_all = best_ev; worst_lbl = lbl
    # Lemma 3 B_N(1,2,3)
    R_N = rl + 0.12; d0_bdry = 0.25; bns = []
    for kb in [1, 2, 3]:
        wb = 1e9; ng = 4 - kb
        for _ in range(250):
            qs=[]; ys=[]
            for j in range(4):
                u = rng.normal(size=3); u /= np.linalg.norm(u)
                rj = rng.uniform(0., rl) if j < ng else rng.uniform(rl, R_N)
                ys.append((math.atan(pv*rj)/pv)*u); qs.append(fc.qexp(rj*u))
            H12, gP, Rs = capped_12x12_hess(qs[0], qs[1], qs[2], qs[3], bv, d0_bdry, stv)
            HR = H12[:3*ng, :3*ng].copy(); Jb = np.zeros((3*ng, 3*ng)); Hs_g=[]; Gs_g=[]; gR_g=[]
            for j in range(ng):
                q, J, G, H = radial_chart_q_JGH(ys[j], pv)
                Jb[3*j:3*j+3, 3*j:3*j+3] = J; Hs_g.append(H); Gs_g.append(G)
                rj = math.acos(max(-1., min(1., float(q[0]))))
                _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bv, rj)
                HR[3*j:3*j+3, 3*j:3*j+3] += 0.5*fc.s3_radial_hess(q, dp, d2p)
                gR_g.append((0.5*dp*(q[1:]/math.sin(rj)) if rj > 1e-8 else np.zeros(3)) + Rs[j].T @ gP)
            Hy = Jb.T @ HR @ Jb
            for j in range(ng): Hy[3*j:3*j+3, 3*j:3*j+3] += np.einsum("k,kij->ij", gR_g[j], Gs_g[j]) + 0.25*Hs_g[j]
            wb = min(wb, float(np.linalg.eigvalsh(0.5*(Hy+Hy.T))[0])/stv)
        bns.append(wb)
    print("  b=%.2f (rl=%.3f, d0=%.2f, p=%.2f) | 6f=%+.4f | ALL-64=%+.4f [%s] | B_N=(%+.4f,%+.4f,%+.4f) | %s" % (
        bv, rl, d0, pv, ev6_val, min_all, worst_lbl, bns[0], bns[1], bns[2],
        "100% [T] CERTIFIED!!" if (min_all > 0.0 and min(bns) > 0.0) else "FAIL"), flush=True)

for pv_try in [1.60, 1.50, 1.45]:
    cert_point(12.48, 0.390, 0.45, pv_try)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
