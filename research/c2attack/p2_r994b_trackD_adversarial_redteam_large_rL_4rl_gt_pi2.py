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
print("p2_r994b (Wave 16, Track D RED-TEAM): TRYING TO BREAK (0.52,0.45,1.9) & (0.54,0.44,1.9) AT r_P = 4*r_L!", flush=True)
print("========================================================================================================", flush=True)

C3_FACES = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]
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

# EXPLICIT ADVERSARIAL FAMILIES DESIGNED TO BREAK 4*r_L > pi/2 AND INTERIOR KINK!
rng = np.random.default_rng(99402)
def build_adversaries(s_link):
    advs = []
    # 1. Pure U(1) aligned 1-face max r_P = 4*r_L! (links of face 0 = (0,5,1,4) with signs +,+,-,-)
    Y = np.zeros((12, 3))
    for k, sg in [(0,1),(5,1),(1,-1),(4,-1)]: Y[k] = [sg*s_link, 0., 0.]
    advs.append(("1face_U1_4rl", Y))
    # 2. Pure U(1) aligned 2-opp faces max r_P = 4*r_L!
    Y2 = Y.copy()
    for k, sg in [(2,1),(7,1),(3,-1),(6,-1)]: Y2[k] = [sg*s_link, 0., 0.]
    advs.append(("2opp_U1_4rl", Y2))
    # 3. Pure U(1) ALL-6 faces maximal flux (Wait: Bianchi constraint sum_{6 faces} F = 0!
    #    Can make 4 faces = +4*r_L? No, max is 4 faces at ~2*r_L or 2 faces at 4*r_L + 4 faces at 2*r_L!)
    Y3 = np.zeros((12, 3))
    for k, sg in [(0,1),(5,1),(1,-1),(4,-1), (2,-1),(7,-1),(3,1),(6,1), (8,1),(9,-1),(10,-1),(11,1)]:
        Y3[k] = [sg*s_link, 0., 0.]
    advs.append(("all6_U1_alt", Y3))
    # 4. Non-Abelian 3-axis maximal flux (xy along e1, xz along e2, yz along e3 -> ALL 6 FACES r_P > pi/2?!)
    Y4 = np.zeros((12, 3))
    # x-links (0,1,2,3): mix e1, e2; y-links (4,5,6,7): mix e1, e3; z-links (8,9,10,11): mix e2, e3
    for k, sg in [(0,1),(1,-1),(2,-1),(3,1)]: Y4[k] = [sg*0.707*s_link, sg*0.707*s_link, 0.]
    for k, sg in [(4,-1),(5,1),(6,1),(7,-1)]: Y4[k] = [sg*0.707*s_link, 0., sg*0.707*s_link]
    for k, sg in [(8,-1),(9,1),(10,1),(11,-1)]: Y4[k] = [0., sg*0.707*s_link, sg*0.707*s_link]
    advs.append(("all6_SU2_3ax", Y4))
    # 5. Small-scale U(1) & SU(2) interior kink near r_P = d0 + 0.05!
    for sc in [0.35, 0.50, 0.65, 0.80]:
        advs.append(("all6_SU2_sc%.2f" % sc, Y4 * sc))
        advs.append(("all6_U1_sc%.2f" % sc, Y3 * sc))
        advs.append(("1face_sc%.2f" % sc, Y * sc))
    # 6. Random 300 shell + interior configs!
    for k in range(300):
        rad = s_link * (1.0 if k < 100 else rng.uniform(0.25, 0.99))
        yr = rng.normal(size=(12, 3)); yr = yr/np.linalg.norm(yr, axis=1, keepdims=True)*rad
        advs.append(("rnd%d" % k, yr))
    return advs

# Test ALL candidates including 179d (0.39,0.45,1.60), p2_r987 (0.54,0.44,1.90), and p2_r994 (0.52,0.45,1.90)!
sym_masks = [("6f",63),("5f",62),("4opp",60),("4adj",58),("3cor",21),("3U",7),("2opp",3),("2adj",5),("1f",1),("0f",0)]
for tag, bv, rl, d0, pv in [
    ("FCRT-179d (rl=0.39)", 12.48, 0.390, 0.450, 1.60),
    ("p2_r987   (rl=0.54)", 11.42, 0.540, 0.440, 1.90),
    ("p2_r994   (rl=0.52)", 10.08, 0.520, 0.450, 1.90),
    ("p2_r994b  (rl=0.54)", 10.33, 0.540, 0.440, 1.90),
]:
    stv = fc.exact_hk_stiff(bv); s_link = math.atan(pv*rl)/pv
    advs = build_adversaries(s_link)
    worst_ev = 999.0; worst_info = ""
    for lbl, msk in sym_masks:
        for nm, Y in advs:
            ev = float(np.linalg.eigvalsh(eval_C3_sub(Y, pv, bv, stv, d0, msk))[0]) / stv
            if ev < worst_ev:
                worst_ev = ev; worst_info = "%s/%s" % (lbl, nm)
    # Also run 15-step pgrad from the WORST structured adversary on 6f AND on worst mask!
    for lbl_g, msk_g in [("6f", 63), ("4opp", 60), ("1f", 1)]:
        scored = sorted([(float(np.linalg.eigvalsh(eval_C3_sub(Y, pv, bv, stv, d0, msk_g))[0])/stv, nm, Y) for nm, Y in advs[:15]])
        for ev_init, nm, Y0 in scored[:2]:
            Y = Y0.copy(); H0 = eval_C3_sub(Y, pv, bv, stv, d0, msk_g)
            evs, vecs = np.linalg.eigh(H0); ev_c = float(evs[0])/stv; v0 = vecs[:, 0]; lr = 0.08*s_link
            for _ in range(12):
                grad = np.zeros((12, 3))
                for i in range(12):
                    for c in range(3):
                        Yp = Y.copy(); Yp[i, c] += 1e-4
                        grad[i, c] = float(v0 @ ((eval_C3_sub(Yp, pv, bv, stv, d0, msk_g) - H0) @ v0))/(1e-4*stv)
                gn = float(np.linalg.norm(grad))
                if gn < 1e-7: break
                imp = False
                for sc in [lr, 0.35*lr, 0.1*lr]:
                    Yn = proj_ball(Y - sc*(grad/gn), s_link)
                    Hn = eval_C3_sub(Yn, pv, bv, stv, d0, msk_g); en, vn = np.linalg.eigh(Hn); ev2 = float(en[0])/stv
                    if ev2 < ev_c - 1e-6:
                        Y, H0, ev_c, v0 = Yn, Hn, ev2, vn[:, 0]; imp = True
                        if ev_c < worst_ev: worst_ev = ev_c; worst_info = "%s/%s+pg" % (lbl_g, nm)
                        break
                if not imp:
                    lr *= 0.4
                    if lr < 1e-4: break
    print("  %-22s @ b=%5.2f | WORST min_ev/st = %+.5f (%s) | %s" % (
        tag, bv, worst_ev, worst_info, "SURVIVED!!" if worst_ev > 0.0 else "BROKEN [FALSIFIED]!"), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
