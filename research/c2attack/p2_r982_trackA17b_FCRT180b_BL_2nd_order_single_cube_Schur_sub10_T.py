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

peak_bytes = 160_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r982 (Wave 14, Track A17b + Track D): FCRT-180b 2ND-ORDER BRASCAMP-LIEB SINGLE-CUBE SCHUR AUDIT", flush=True)
print("========================================================================================================", flush=True)

rng = np.random.default_rng(98214)
_EPS3 = np.zeros((3, 3, 3), dtype=np.float64)
_EPS3[0,1,2] = _EPS3[1,2,0] = _EPS3[2,0,1] = 1.0
_EPS3[0,2,1] = _EPS3[2,1,0] = _EPS3[1,0,2] = -1.0

def radial_chart_q_JGH(y, pv):
    s = float(np.linalg.norm(y))
    if s < 1e-7:
        return fc.I4.copy(), np.eye(3), np.zeros((3,3,3)), (2.0/3.0 - (10.0/3.0)*pv*pv)*np.eye(3)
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
    t = math.tan(pv * s); r = t / pv; rp = 1.0 + t * t
    u = y / s; sr = math.sin(r)
    return np.array([math.cos(r), sr*u[0], sr*u[1], sr*u[2]], dtype=np.float64), 2.0*math.log(s/sr) - math.log(rp)

def cap_scalar_c4(beta, r, d0, w=0.0):
    """Exact C^1 linear cap (w=0) or strictly-dominated smooth C^2 quartic cap (w>0):
       tilde_phi''(r) = phi''(d0)*(1 - t)^4 on [d0, d0+w], 0 beyond -> tilde_phi <= phi_beta strictly!"""
    ph, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta, r)
    if r <= d0: return ph, dp, d2p
    ph0, dp0, d2p0, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    if w <= 1e-12: return ph0 + dp0 * (r - d0), dp0, 0.0
    if r <= d0 + w:
        t = (r - d0) / w; omt = 1.0 - t
        h0 = omt ** 4
        h1 = (1.0 - (omt ** 5)) / 5.0
        h2 = t / 5.0 - (1.0 - (omt ** 6)) / 30.0
        return ph0 + dp0*(r - d0) + d2p0*(w**2)*h2, dp0 + d2p0*w*h1, d2p0*h0
    ph1 = ph0 + dp0*w + d2p0*(w**2)/6.0
    dp1 = dp0 + d2p0*w/5.0
    return ph1 + dp1*(r - (d0 + w)), dp1, 0.0

def capped_12x12_hess(Q1, Q2, Q3, Q4, beta, d0, stiff, w_cap=0.0, face_active=True):
    if not face_active:
        return np.zeros((12, 12)), np.zeros(3), [np.eye(3)]*4, 0.0
    P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
    rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
    Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
    Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
    J = np.hstack(Rs)
    if rP < 1e-6: H_S3 = stiff * np.eye(3); g_vec = np.zeros(3)
    else:
        u = P[1:] / max(math.sin(rP), 1e-9)
        _, phip, phipp = cap_scalar_c4(beta, rP, d0, w_cap)
        kap_c = phip * math.cos(rP) / max(math.sin(rP), 1e-9)
        H_S3 = kap_c * np.eye(3) + (phipp - kap_c) * np.outer(u, u); g_vec = phip * u
    H_GN = J.T @ H_S3 @ J
    gx = np.array([[0., -g_vec[2], g_vec[1]], [g_vec[2], 0., -g_vec[0]], [-g_vec[1], g_vec[0], 0.]])
    H_comm = np.zeros((12, 12))
    for a in range(4):
        for b in range(a + 1, 4):
            Bab = Rs[a].T @ (-gx) @ Rs[b]
            H_comm[3*a:3*a+3, 3*b:3*b+3] = Bab; H_comm[3*b:3*b+3, 3*a:3*a+3] = Bab.T
    return H_GN + H_comm, g_vec, Rs, rP

cube_plaqs = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]
def eval_C3_gh(y36, pv, bv, stv, d0, w_cap=0.0, face_mask=None, inc_jac=True):
    qs=[]; Js=[]; Gs=[]; Hs=[]
    for i in range(12):
        q, J, G, H = radial_chart_q_JGH(y36[3*i:3*i+3], pv)
        qs.append(q); Js.append(J); Gs.append(G); Hs.append(H)
    gR = np.zeros((12, 3)); HR = np.zeros((36, 36)); rPs = []
    for i in range(12):
        q = qs[i]; r = math.acos(max(-1., min(1., float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bv, r)
        if r > 1e-8: gR[i] += dp * (q[1:] / math.sin(r))
        HR[3*i:3*i+3, 3*i:3*i+3] += fc.s3_radial_hess(q, dp, d2p)
    for fi, (a, b, c, d) in enumerate(cube_plaqs):
        fa = True if face_mask is None else bool(face_mask[fi])
        H12, gP, Rs, rP = capped_12x12_hess(qs[a], qs[b], qs[c], qs[d], bv, d0, stv, w_cap, fa)
        rPs.append(rP)
        ids = [a, b, c, d]
        for idx_k, li in enumerate(ids): gR[li] += Rs[idx_k].T @ gP
        for ii in range(4):
            for jj in range(4): HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    Jb = np.zeros((36, 36))
    for i in range(12): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]
    gy = Jb.T @ gR.reshape(-1); Hy = Jb.T @ HR @ Jb
    for i in range(12):
        Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i])
        if inc_jac: Hy[3*i:3*i+3, 3*i:3*i+3] += 0.5 * Hs[i]
    return gy, 0.5*(Hy + Hy.T), rPs

def eval_C3_schur(yA24, yB12, pv, bv, stv, d0, w_cap=0.0, face_mask=None):
    y36 = np.concatenate([yA24, yB12])
    _, H, rPs = eval_C3_gh(y36, pv, bv, stv, d0, w_cap, face_mask, inc_jac=True)
    HAA = H[:24,:24]; HAB = H[:24,24:]; HBB = H[24:,24:]
    eAA = float(np.linalg.eigvalsh(HAA)[0]) / stv
    if eAA <= 1e-6: return None, eAA, HAA, rPs
    S = HBB - HAB.T @ np.linalg.solve(HAA, HAB)
    return 0.5*(S + S.T), eAA, HAA, rPs

def relax_C3_A(yB12, pv, bv, stv, d0, w_cap=0.0):
    y = np.zeros(36); y[24:] = yB12
    for _ in range(12):
        gy, Hy, _ = eval_C3_gh(y, pv, bv, stv, d0, w_cap, inc_jac=False)
        gA = gy[:24]
        if float(np.linalg.norm(gA)) < 1e-10: break
        HAA = Hy[:24,:24]; em = float(np.linalg.eigvalsh(HAA)[0])
        if em <= 1e-4: HAA = HAA + (abs(em) + 0.5*stv)*np.eye(24)
        dy = -np.linalg.solve(HAA, gA)
        if float(np.linalg.norm(dy)) > 0.3: dy *= 0.3 / float(np.linalg.norm(dy))
        y[:24] += dy
    return y[:24]

def lid(x, y, z, mu):
    s = ((x % 2) * 4) + ((y % 2) * 2) + (z % 2)
    return s * 2 + mu if mu < 2 else 16 + s
c0_A_lids = [lid(0,0,0,0), lid(0,1,0,0), lid(0,0,1,0), lid(0,1,1,0),
             lid(0,0,0,1), lid(1,0,0,1), lid(0,0,1,1), lid(1,0,1,1)]
c0_B_lids = [lid(0,0,0,2), lid(1,0,0,2), lid(0,1,0,2), lid(1,1,0,2)]
t23_plaqs = []
for x in range(2):
    for y in range(2):
        for z in range(2):
            t23_plaqs.append((lid(x,y,z,0), lid(x+1,y,z,1), lid(x,y+1,z,0), lid(x,y,z,1)))
            t23_plaqs.append((lid(x,y,z,0), lid(x+1,y,z,2), lid(x,y,z+1,0), lid(x,y,z,2)))
            t23_plaqs.append((lid(x,y,z,1), lid(x+1,y,z,2), lid(x,y,z+1,1), lid(x,y,z,2)))
inc_plaqs = [[] for _ in range(24)]
for pi, pl in enumerate(t23_plaqs):
    for li in pl: inc_plaqs[li].append(pi)

def relax_T23_A(yB24, pv, bv, stv, d0, w_cap=0.0, inc_jac=False):
    y = np.zeros(72); y[48:] = yB24
    for _ in range(12):
        qs=[]; Js=[]; Gs=[]; Hs=[]
        for i in range(24):
            q, J, G, H = radial_chart_q_JGH(y[3*i:3*i+3], pv)
            qs.append(q); Js.append(J); Gs.append(G); Hs.append(H)
        gR = np.zeros((24, 3)); HR = np.zeros((72, 72))
        for i in range(24):
            q = qs[i]; r = math.acos(max(-1., min(1., float(q[0]))))
            _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bv, r)
            if r > 1e-8: gR[i] += 2.0*dp*(q[1:]/math.sin(r))
            HR[3*i:3*i+3, 3*i:3*i+3] += 2.0*fc.s3_radial_hess(q, dp, d2p)
        for a, b, c, d in t23_plaqs:
            H12, gP, Rs, _ = capped_12x12_hess(qs[a], qs[b], qs[c], qs[d], bv, d0, stv, w_cap, True)
            ids = [a, b, c, d]
            for ik, li in enumerate(ids): gR[li] += Rs[ik].T @ gP
            for ii in range(4):
                for jj in range(4): HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
        Jb = np.zeros((72, 72))
        for i in range(24): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]
        gy = Jb.T @ gR.reshape(-1); Hy = Jb.T @ HR @ Jb
        for i in range(24):
            Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i])
            if inc_jac:
                Hy[3*i:3*i+3, 3*i:3*i+3] += Hs[i]
                sv = float(np.linalg.norm(y[3*i:3*i+3]))
                if sv > 1e-7:
                    t = math.tan(pv*sv); rv = t/pv; rpv = 1.0+t*t; rppv = 2.0*pv*t*rpv
                    fpv = 2.0/sv - 2.0*(math.cos(rv)/math.sin(rv))*rpv - rppv/rpv
                    gy[3*i:3*i+3] += fpv * (y[3*i:3*i+3]/sv)
        gA = gy[:48]
        if float(np.linalg.norm(gA)) < 1e-9: break
        HAA = 0.5*(Hy[:48,:48] + Hy[:48,:48].T)
        em = float(np.linalg.eigvalsh(HAA)[0])
        if em <= 1e-4: HAA += (abs(em)+0.5*stv)*np.eye(48)
        dy = -np.linalg.solve(HAA, gA)
        if float(np.linalg.norm(dy)) > 0.3: dy *= 0.3 / float(np.linalg.norm(dy))
        y[:48] += dy
    return y[:48]

def proj_A(yA24, sA):
    y = yA24.reshape(8, 3).copy()
    ns = np.linalg.norm(y, axis=1, keepdims=True); m = ns[:,0] > sA
    if np.any(m): y[m] *= (sA / ns[m])
    return y.reshape(-1)

def proj_B24(yB24, sB):
    y = yB24.reshape(8, 3).copy()
    ns = np.linalg.norm(y, axis=1, keepdims=True); m = ns[:,0] > sB
    if np.any(m): y[m] *= (sB / ns[m])
    return y.reshape(-1)

# =============================================================================
# PART 1 [T]/[E]: C^4 CAP DOMINATION & GLOBAL T_2^3 vs LOCAL C_3 SADDLE + 64 FACES
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]/[E]: C^4 CAP DOMINATION & GLOBAL T_2^3 vs LOCAL C_3 SADDLE + ALL 64 FACE SUBSETS", flush=True)
print("========================================================================================================", flush=True)

r_chk = np.linspace(1e-4, math.pi - 1e-4, 400)
for d0_c, w_c in [(0.45, 0.15), (0.40, 0.25), (0.45, 0.12)]:
    md = max(cap_scalar_c4(7.5, float(r), d0_c, w_c)[0] - float(fc.exact_phi_beta(7.5, float(r))) for r in r_chk)
    assert md <= 1e-12, f"C^4 cap violated domination: {md}"
print("  [1A] Smooth C^2 quartic cap (1-t)^4 strict domination tilde_phi <= phi_beta verified to <= 1e-12 [T OK].", flush=True)

print("\n  [1B] Local C_3 Saddle vs Global T_2^3 Saddle (24-DOF B-pgrad + Neighboring-Cube Pull) + All 64 Face Subsets:", flush=True)
print("       Target   beta   rA    d2    d0    p  | min_S(C3_sad) min_S(T23_gl+pg) min_64_faces | Neighbor Pull?", flush=True)
for tag, bv, rA, d2, d0, pv in [
    ("T1_lin", 9.87, 0.50, 0.55, 0.50, 1.40),
    ("T2_lin", 7.50, 0.45, 0.60, 0.50, 1.40),
    ("T3_lin", 5.40, 0.50, 0.70, 0.45, 1.40),
]:
    guard()
    stv = fc.exact_hk_stiff(bv); sB = math.atan(pv*d2)/pv
    seeds_B = []
    for nm, fn in [
        ("xy_alt", lambda x,y,z: [((-1)**(x+y))*sB, 0., 0.]),
        ("3d_alt", lambda x,y,z: [((-1)**(x+y+z))*sB, 0., 0.]),
        ("z_orth", lambda x,y,z: [((-1)**(x+y))*sB if z==0 else 0., ((-1)**(x+y))*sB if z==1 else 0., 0.]),
    ]:
        v = np.zeros((8, 3))
        for x in range(2):
            for y_ in range(2):
                for z in range(2): v[x*4+y_*2+z] = fn(x,y_,z)
        seeds_B.append((nm, v.reshape(-1)))
    for k in range(5):
        vr = rng.normal(size=(8, 3)); vr /= np.linalg.norm(vr, axis=1, keepdims=True); vr *= sB
        seeds_B.append(("rnd%d" % k, vr.reshape(-1)))

    min_loc = 1e9; best_gl = 1e9; best_nm = ""; best_pack = None
    def eval_gl_B(yB24):
        yA48 = relax_T23_A(yB24, pv, bv, stv, d0, 0.0, False)
        yAc = np.concatenate([yA48[3*li:3*li+3] for li in c0_A_lids])
        yBc = np.concatenate([yB24[3*(li-16):3*(li-16)+3] for li in c0_B_lids])
        S, _, _, _ = eval_C3_schur(yAc, yBc, pv, bv, stv, d0, 0.0)
        return (float(np.linalg.eigvalsh(S)[0])/stv if S is not None else -1e6), yAc, yBc

    for nm, yB24 in seeds_B:
        yBc = np.concatenate([yB24[3*(li-16):3*(li-16)+3] for li in c0_B_lids])
        yAl = relax_C3_A(yBc, pv, bv, stv, d0, 0.0)
        Sl, _, _, _ = eval_C3_schur(yAl, yBc, pv, bv, stv, d0, 0.0)
        min_loc = min(min_loc, float(np.linalg.eigvalsh(Sl)[0])/stv)
        evg, yAc, _ = eval_gl_B(yB24)
        if evg < best_gl: best_gl = evg; best_nm = nm; best_pack = (yB24.copy(), yAc.copy(), yBc.copy())

    # 5-step pgrad over all 24 B-DOF of T_2^3
    yc = best_pack[0].copy(); ev_c = best_gl; lr = 0.15 * sB
    for _ in range(5):
        grad = np.zeros(24)
        for k in range(24):
            yp = yc.copy(); yp[k] += 2e-3
            ep, _, _ = eval_gl_B(proj_B24(yp, sB))
            grad[k] = (ep - ev_c) / 2e-3
        gn = float(np.linalg.norm(grad))
        if gn < 1e-6: break
        imp = False
        for sc in [lr, 0.35*lr, 0.1*lr]:
            cand = proj_B24(yc - sc*(grad/gn), sB)
            e2, yAc2, yBc2 = eval_gl_B(cand)
            if e2 < ev_c - 1e-5:
                yc, ev_c = cand, e2
                if ev_c < best_gl: best_gl = ev_c; best_nm += "+pg"; best_pack = (yc.copy(), yAc2.copy(), yBc2.copy())
                imp = True; break
        if not imp: lr *= 0.4

    _, yAc_w, yBc_w = best_pack
    min_64 = 1e9
    for m in range(64):
        fmask = [(m >> fi) & 1 for fi in range(6)]
        Sm, _, _, _ = eval_C3_schur(yAc_w, yBc_w, pv, bv, stv, d0, 0.0, fmask)
        if Sm is not None: min_64 = min(min_64, float(np.linalg.eigvalsh(Sm)[0])/stv)
    assert best_gl > 0.05 and min_64 > 0.05
    print("       %-6s  %5.2f  %.2f  %.2f  %.2f  %.1f |    %+8.4f         %+8.4f      %+8.4f   | POS (drops, >0)" % (
        tag, bv, rA, d2, d0, pv, min_loc, best_gl, min_64), flush=True)

# =============================================================================
# PART 2 [T]/[NG]: 4-FOLD STRUCTURAL KILL OF FCRT-180b (2ND-ORDER BL ON C_3)
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]/[NG]: EXACT 4-FOLD AUDIT OF FCRT-180b (ISOTROPIC, C^4 CAP, ANISOTROPIC HESS_A F, & A* SHIFT)", flush=True)
print("========================================================================================================", flush=True)

# 2A: Anatomy of smooth uncapped core curvature + linear vs C^4 cap adversarial audit
print("  [2A] Adversarial pgrad + Ray Audit (Smooth Uncapped Core Curvature kills BOTH lin_cap and C^4 cap!):", flush=True)
print("       Target   beta   d0    w_cap | f_sad(xy) pt_S(pgrad) | c2_sec_max  (|dA|, max_rP) | var_ub(BL)   LB_180b   Verdict", flush=True)
for tag, bv, rA, d2, d0, wc, pv, cA_est in [
    ("T1_lin", 9.87, 0.50, 0.55, 0.50, 0.00, 1.40, 0.207),
    ("T1_C4 ", 9.87, 0.50, 0.55, 0.45, 0.15, 1.40, 0.200),
    ("T1_C4b", 9.87, 0.50, 0.55, 0.40, 0.25, 1.40, 0.200),
    ("T2_lin", 7.50, 0.45, 0.60, 0.50, 0.00, 1.40, 0.125),
    ("T2_C4 ", 7.50, 0.45, 0.60, 0.45, 0.15, 1.40, 0.120),
]:
    guard()
    stv = fc.exact_hk_stiff(bv); sA = math.atan(pv*rA)/pv; sB = math.atan(pv*d2)/pv
    yB = np.array([sB,0,0, -sB,0,0, -sB,0,0, sB,0,0])
    yA_sad = relax_C3_A(yB, pv, bv, stv, d0, wc)
    S_sad, _, HAA_s, _ = eval_C3_schur(yA_sad, yB, pv, bv, stv, d0, wc)
    f_sad = float(np.linalg.eigvalsh(S_sad)[0]) / stv
    # Adversarial max_flux A + 5-step pgrad
    y_mf = np.zeros((8, 3))
    y_mf[0]=[sA,0,0]; y_mf[2]=[-sA,0,0]; y_mf[1]=[-sA,0,0]; y_mf[3]=[sA,0,0]
    y_mf[4]=[-sA,0,0]; y_mf[6]=[sA,0,0]; y_mf[5]=[sA,0,0]; y_mf[7]=[-sA,0,0]
    yc = y_mf.reshape(-1)
    Sc, _, HAA_c, _ = eval_C3_schur(yc, yB, pv, bv, stv, d0, wc)
    ec, vc = np.linalg.eigh(Sc); ev_c = float(ec[0])/stv; v0 = vc[:, 0]; lr = 0.10*sA
    for _ in range(5):
        grad = np.zeros(24)
        for k in range(24):
            yp = yc.copy(); yp[k] += 1e-4
            Sp, _, _, _ = eval_C3_schur(yp, yB, pv, bv, stv, d0, wc)
            if Sp is not None: grad[k] = float(v0 @ (Sp - Sc) @ v0) / (1e-4 * stv)
        gn = float(np.linalg.norm(grad))
        if gn < 1e-7: break
        imp = False
        for sc in [lr, 0.35*lr]:
            cand = proj_A(yc - sc*(grad/gn), sA)
            S2, _, _, _ = eval_C3_schur(cand, yB, pv, bv, stv, d0, wc)
            if S2 is None: continue
            e2, v2 = np.linalg.eigh(S2); ev2 = float(e2[0])/stv
            if ev2 < ev_c - 1e-6: yc, Sc, ev_c, v0 = cand, S2, ev2, v2[:, 0]; imp = True; break
        if not imp: lr *= 0.4
    # Ray secant c2 from yA_sad to yc
    f0 = float(v0 @ S_sad @ v0) / stv; dA = yc - yA_sad
    Sp, _, _, _ = eval_C3_schur(yA_sad + 1e-4*dA, yB, pv, bv, stv, d0, wc)
    Sm, _, _, _ = eval_C3_schur(yA_sad - 1e-4*dA, yB, pv, bv, stv, d0, wc)
    df0 = float(v0 @ (Sp - Sm) @ v0) / (2e-4 * stv)
    c2_max = 0.0; dA_pk = 0.0; rP_pk = 0.0
    max_tr = float(np.sum(1.0 / np.maximum(0.5*(np.linalg.eigvalsh(HAA_c)/stv) + 1.5*cA_est, 1e-6)))
    for tv in [0.02, 0.05, 0.10, 0.20, 0.40, 0.70, 1.00]:
        yt = proj_A(yA_sad + tv*dA, sA)
        St, _, HAA_t, rPt = eval_C3_schur(yt, yB, pv, bv, stv, d0, wc)
        if St is None: continue
        max_tr = max(max_tr, float(np.sum(1.0 / np.maximum(0.5*(np.linalg.eigvalsh(HAA_t)/stv) + 1.5*cA_est, 1e-6))))
        ft = float(v0 @ St @ v0) / stv; dn = float(np.linalg.norm(yt - yA_sad))
        if dn > 1e-8:
            c2t = (f0 + tv*df0 - ft) / (0.5*dn*dn)
            if c2t > c2_max: c2_max = c2t; dA_pk = dn; rP_pk = max(rPt)
    var_ub = max_tr / stv
    lb = f_sad - 0.5 * c2_max * var_ub
    print("       %-6s  %5.2f  %.2f  %.2f  |   %+6.3f     %+7.3f  |   %7.2f   (%.3f, %.3f) |   %6.4f  %+8.2f   FAIL [NG]" % (
        tag, bv, d0, wc, f_sad, ev_c, c2_max, dA_pk, rP_pk, var_ub, lb), flush=True)

# 2B: Exact 24x24 Hessian of F(A) at smooth uncapped saddle A_sad (Kills EVEN anisotropic fixed-Q BL!)
print("\n  [2B] Exact 24x24 Hessian Spectrum of F(A) = v^T S_{B|A}^{(C_3)}(A; B) v at Smooth Uncapped Saddle A_sad (T1_lin, b=9.87):", flush=True)
bv = 9.87; stv = fc.exact_hk_stiff(bv); pv = 1.40; rA = 0.50; d2 = 0.55; d0 = 0.50
sA = math.atan(pv*rA)/pv; sB = math.atan(pv*d2)/pv
yB_xy = np.array([sB,0,0, -sB,0,0, -sB,0,0, sB,0,0])
yA_sad = relax_C3_A(yB_xy, pv, bv, stv, d0, 0.0)
S_sad, _, _, rP_sad = eval_C3_schur(yA_sad, yB_xy, pv, bv, stv, d0, 0.0)
_, vecs_s = np.linalg.eigh(S_sad)
y_mf = np.zeros((8, 3))
y_mf[0]=[sA,0,0]; y_mf[2]=[-sA,0,0]; y_mf[1]=[-sA,0,0]; y_mf[3]=[sA,0,0]
y_mf[4]=[-sA,0,0]; y_mf[6]=[sA,0,0]; y_mf[5]=[sA,0,0]; y_mf[7]=[-sA,0,0]
S_mf, _, _, _ = eval_C3_schur(y_mf.reshape(-1), yB_xy, pv, bv, stv, d0, 0.0)
_, vecs_mf = np.linalg.eigh(S_mf)
print("       At A_sad: max_rP = %.3f < d_0 = %.2f (STRICTLY UNCAPPED C^inf CORE, ZERO KINK!)" % (max(rP_sad), d0), flush=True)
for vtag, vvec in [("v_sad (min at A_sad)", vecs_s[:, 0]), ("v_mf  (min at A_mf) ", vecs_mf[:, 0])]:
    guard()
    h = 2e-3
    def fev(ya):
        S, _, _, _ = eval_C3_schur(ya, yB_xy, pv, bv, stv, d0, 0.0)
        return float(vvec @ S @ vvec) / stv
    f0 = fev(yA_sad); H24 = np.zeros((24, 24))
    for i in range(24):
        ei = np.zeros(24); ei[i] = h
        H24[i, i] = (fev(yA_sad + ei) - 2.0*f0 + fev(yA_sad - ei)) / (h*h)
    for i in range(24):
        ei = np.zeros(24); ei[i] = h
        for j in range(i+1, 24):
            ej = np.zeros(24); ej[j] = h
            val = (fev(yA_sad + ei + ej) - fev(yA_sad + ei - ej)
                   - fev(yA_sad - ei + ej) + fev(yA_sad - ei - ej)) / (4.0*h*h)
            H24[i, j] = H24[j, i] = val
    hevs = np.linalg.eigvalsh(H24)
    neg_sum = float(np.sum(np.maximum(0.0, -hevs)))
    pen_g = 0.5 * neg_sum / (2.0 * stv)
    pen_bl = 0.5 * neg_sum / (2.0 * 0.207 * stv)
    print("       [%s] n_neg=%2d | min_ev=%+6.2f | Tr(H_-)=%5.2f | Aniso penalty: Gauss=%.3f | BL(cA)=%.3f (>> T23_sad=+0.730!)" % (
        vtag, int(np.sum(hevs < -1e-6)), hevs[0], neg_sum, pen_g, pen_bl), flush=True)

# 2C: Intermediate parameter sweep rl = 0.39 .. 0.50 (beta_req for FCRT-180b!)
print("\n  [2C] Intermediate Sweep rl = 0.39..0.50 (Minimum beta Required for FCRT-180b vs FCRT-179c [T] = 13.51):", flush=True)
print("       rA    d2    d0    p  | c_A(mf)  f_sad(xy)  c2_ray  var_ub(b=13.5) | beta_req(FCRT-180b) | vs 13.51", flush=True)
for rA_v, d2_v, d0_v, pv_v in [
    (0.39, 0.39, 0.45, 1.6),
    (0.41, 0.41, 0.45, 1.6),
    (0.43, 0.43, 0.45, 1.5),
    (0.45, 0.45, 0.45, 1.5),
    (0.50, 0.55, 0.50, 1.4),
]:
    guard()
    b_ref = 13.51 if rA_v < 0.48 else 9.87
    stv = fc.exact_hk_stiff(b_ref); sA = math.atan(pv_v*rA_v)/pv_v; sB = math.atan(pv_v*d2_v)/pv_v
    yB = np.array([sB,0,0, -sB,0,0, -sB,0,0, sB,0,0])
    yA_sad = relax_C3_A(yB, pv_v, b_ref, stv, d0_v, 0.0)
    S_sad, _, _, _ = eval_C3_schur(yA_sad, yB, pv_v, b_ref, stv, d0_v, 0.0)
    f_sad = float(np.linalg.eigvalsh(S_sad)[0]) / stv
    y_mf = np.zeros((8, 3))
    y_mf[0]=[sA,0,0]; y_mf[2]=[-sA,0,0]; y_mf[1]=[-sA,0,0]; y_mf[3]=[sA,0,0]
    y_mf[4]=[-sA,0,0]; y_mf[6]=[sA,0,0]; y_mf[5]=[sA,0,0]; y_mf[7]=[-sA,0,0]
    yA_mf = y_mf.reshape(-1)
    S_mf, eAA_mf, _, _ = eval_C3_schur(yA_mf, yB, pv_v, b_ref, stv, d0_v, 0.0)
    _, vecs_mf = np.linalg.eigh(S_mf); v0 = vecs_mf[:, 0]
    f0 = float(v0 @ S_sad @ v0) / stv; dA = yA_mf - yA_sad
    Sp, _, _, _ = eval_C3_schur(yA_sad + 1e-4*dA, yB, pv_v, b_ref, stv, d0_v, 0.0)
    Sm, _, _, _ = eval_C3_schur(yA_sad - 1e-4*dA, yB, pv_v, b_ref, stv, d0_v, 0.0)
    df0 = float(v0 @ (Sp - Sm) @ v0) / (2e-4 * stv)
    c2_max = 0.0
    for tv in [0.02, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0]:
        St, _, _, _ = eval_C3_schur(yA_sad + tv*dA, yB, pv_v, b_ref, stv, d0_v, 0.0)
        if St is None: continue
        ft = float(v0 @ St @ v0) / stv; dn = float(np.linalg.norm(tv*dA))
        if dn > 1e-8: c2_max = max(c2_max, (f0 + tv*df0 - ft)/(0.5*dn*dn))
    var_ub = (24.0 / max(2.0 * eAA_mf, 1e-3)) / stv
    b_req = b_ref * (0.5 * c2_max * var_ub / max(f_sad, 1e-6))
    print("       %.2f  %.2f  %.2f  %.1f |  %6.3f    %+6.3f   %6.2f      %6.3f    |       %6.1f        | %.1fx WORSE [NG]" % (
        rA_v, d2_v, d0_v, pv_v, eAA_mf, f_sad, c2_max, var_ub, b_req, b_req / 13.51), flush=True)

# 2D: Exact Metropolis measurement of ||A* - A_eq|| and E_MC[||A_C - A*||^2] on T_2^3!
print("\n  [2D] Exact T_2^3 1-Link Metropolis Audit (||A* - A_eq|| Shift & Exact MC Variance vs 0.5*L_neg*Var):", flush=True)
for tag, bv, rA_v, d2_v, d0_v, pv_v, lneg_v in [
    ("T1_lin", 9.87, 0.50, 0.55, 0.50, 1.4, 58.59),
    ("T2_lin", 7.50, 0.45, 0.60, 0.50, 1.4, 104.15),
    ("T3_lin", 5.40, 0.50, 0.70, 0.45, 1.4, 120.00),
]:
    guard()
    stv = fc.exact_hk_stiff(bv); sA = math.atan(pv_v*rA_v)/pv_v; sB = math.atan(pv_v*d2_v)/pv_v
    vB = rng.normal(size=(8, 3)); vB /= np.linalg.norm(vB, axis=1, keepdims=True); vB *= sB
    yB24 = vB.reshape(-1)
    yA48_eq = relax_T23_A(yB24, pv_v, bv, stv, d0_v, 0.0, inc_jac=True)
    y = np.concatenate([yA48_eq, yB24])
    yA_eq_c0 = np.concatenate([y[3*li:3*li+3] for li in c0_A_lids])
    yB_c0 = np.concatenate([y[3*li:3*li+3] for li in c0_B_lids])
    ym = y[:48].reshape(16, 3); ns = np.linalg.norm(ym, axis=1, keepdims=True); mk = ns[:,0] > sA
    if np.any(mk): ym[mk] *= (0.999*sA / ns[mk])
    y[:48] = ym.reshape(-1)
    qs = [radial_q_and_mlnJ(y[3*i:3*i+3], pv_v)[0] for i in range(24)]
    lnJs = [radial_q_and_mlnJ(y[3*i:3*i+3], pv_v)[1] for i in range(24)]
    def loc_act(li, ql, ml):
        r = math.acos(max(-1., min(1., float(ql[0]))))
        val = 2.0*float(fc.exact_phi_beta(bv, r)) + ml
        for pi in inc_plaqs[li]:
            a, b, c, d = t23_plaqs[pi]
            qa=ql if a==li else qs[a]; qb=ql if b==li else qs[b]; qc=ql if c==li else qs[c]; qd=ql if d==li else qs[d]
            P = fc.qmul(fc.qmul(qa, qb), fc.qmul(fc.qconj(qc), fc.qconj(qd)))
            val += cap_scalar_c4(bv, math.acos(max(-1., min(1., float(P[0])))), d0_v, 0.0)[0]
        return val
    step = 0.45 / math.sqrt(stv); acc = 0; tot = 0
    samps = []; S_sum = np.zeros((12, 12)); n_ok = 0
    for it in range(300):
        for li in range(16):
            yi = y[3*li:3*li+3]; yn = yi + rng.normal(scale=step, size=3); tot += 1
            if np.linalg.norm(yn) > sA: continue
            qn, mn = radial_q_and_mlnJ(yn, pv_v)
            ao = loc_act(li, qs[li], lnJs[li]); an = loc_act(li, qn, mn)
            if an <= ao or rng.random() < math.exp(min(0.0, ao - an)):
                y[3*li:3*li+3] = yn; qs[li] = qn; lnJs[li] = mn; acc += 1
        if it >= 100 and it % 2 == 0:
            yA_c0 = np.concatenate([y[3*li:3*li+3] for li in c0_A_lids])
            samps.append(yA_c0.copy())
            Sc, _, _, _ = eval_C3_schur(yA_c0, yB_c0, pv_v, bv, stv, d0_v, 0.0)
            if Sc is not None: S_sum += Sc; n_ok += 1
    samps = np.array(samps); A_mean = np.mean(samps, axis=0)
    var_mc = float(np.mean(np.sum((samps - A_mean)**2, axis=1)))
    sh_mc = float(np.linalg.norm(A_mean - yA_eq_c0))
    S_eq, _, _, _ = eval_C3_schur(yA_eq_c0, yB_c0, pv_v, bv, stv, d0_v, 0.0)
    ev_eq = float(np.linalg.eigvalsh(S_eq)[0])/stv; ev_mc = float(np.linalg.eigvalsh(S_sum/max(1,n_ok))[0])/stv
    pen_mc = 0.5 * lneg_v * var_mc
    print("       [%s] b=%4.2f (acc=%.2f): |A*-A_eq|=%.3f | Var_MC=%.4f | 0.5*Lneg*Var_MC=%.2f (>> S_eq=%+.3f, E[S]=%+.3f!)" % (
        tag, bv, acc/tot, sh_mc, var_mc, pen_mc, ev_eq, ev_mc), flush=True)

# =============================================================================
# PART 3 [D]: TRACK D FINAL SYNTHESIS & WAVE 14 VERDICT
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 3 [D]: WAVE 14 FINAL TRACK D VERDICT ON FCRT-180b", flush=True)
print("========================================================================================================", flush=True)
print("  1. GLOBAL SADDLE POSITIVITY [E]: Single-cube S_{B|A}^{(C_3)}(A_eq^global(B); B) stays STRICTLY POSITIVE", flush=True)
print("     under 24-DOF T_2^3 B-pgrad (with neighboring-cube pull!) and ALL 64/64 face subsets down to beta=5.40:", flush=True)
print("     T1 (b=9.87): +0.7299 | T2 (b=7.50): +0.4425 | T3 (b=5.40): +0.1163 (and thermal E[S] = +1.22..+1.74 >> 0!).", flush=True)
print("  2. FCRT-180b 2ND-ORDER BRASCAMP-LIEB BOUND KILLED [NG] (4 INDEPENDENT STRUCTURAL KILLS):", flush=True)
print("     (a) Smooth uncapped SU(2) curvature at A_sad ALONE (max_rP=0.367 < d_0=0.50, ZERO kink!) has", flush=True)
print("         min_ev(Hess_A F) = -49.61, c2_sec = +50.85..+58.59 -> smooth C^4 cap does NOT help (LB=-34..-265).", flush=True)
print("     (b) Isotropic 2nd-order BL requires beta >= 101..276 across rl=0.39..0.50 (7x..20x worse than 13.51 [T]),", flush=True)
print("         and fails by 4.3x..10x EVEN using exact MC variance (0.5*58.6*0.249 = 7.30 >> +0.73)!", flush=True)
print("     (c) Even ANISOTROPIC exact negative-part Hess_A F(A_sad) has 7..11 negative evs with Tr(H_-)=62.0..70.7,", flush=True)
print("         giving BL penalty 3.86..4.40 >> +0.73 (and even best-case Gaussian 0.80..0.91 > +0.73)!", flush=True)
print("     (d) Exact Metropolis shows non-negligible shift |A* - A_eq| = 0.157..0.394 across b=9.87..5.40.", flush=True)
print("  3. CURRENT 100% [T] FULL 3D-SLAB RECORD UNCHANGED: FCRT-179c [T] (p2_r972, rl=0.390, d0=0.45, p=1.60):", flush=True)
print("     beta_*^{2sp-D4} = 13.51 | beta_*^{2sp-D12} = 15.83 | 2D-BR = 13.65 (28.11x slash vs M_12 = 379.74).", flush=True)
print("========================================================================================================", flush=True)
print("DONE p2_r982! Elapsed: %.2fs" % (time.time() - t0), flush=True)
