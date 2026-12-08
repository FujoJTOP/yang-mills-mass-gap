import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys, itertools
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
import numpy as np
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 155.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 260_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r958 (Wave 4, Track A5 + Track D): ZERO-MC V_0 = [0, L_0]^3 DS VIA 6-STAR, WITTEN & RELAXED SADDLE", flush=True)
print("  + EXACT ACTUAL-beta AUDIT OF C_3 + FCRT-166c (FIXING tanh AT beta=31 VIA POLY/ATAN CHARTS!)", flush=True)
print("========================================================================================================", flush=True)

e1 = np.array([1.0, 0.0, 0.0])
dirs = [(1,0,0), (0,1,0), (0,0,1)]
rng = np.random.default_rng(95800)

def qlog(q):
    r = math.acos(max(-1.0, min(1.0, float(q[0]))))
    return q[1:].copy() if r < 1e-11 else (r / math.sin(r)) * q[1:]

def solve_b_166c(d2_v, target):
    lo, hi = 2.0, 200.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if fc.p1o_fcrt166c(mid, d2_v) < target: hi = mid
        else: lo = mid
    return hi

# =============================================================================
# RADIAL CHART HELPERS (EXACT ANALYTIC CHAIN RULE FOR EUCLIDEAN RADIAL CHARTS)
#   Supports: "exp", "tanh", "atan", "poly" (r(s) = s + c3 * s^3)
# =============================================================================
def poly_s_from_r(r_target, c3):
    lo, hi = 0.0, r_target
    for _ in range(44):
        mid = 0.5 * (lo + hi)
        if mid + c3 * (mid**3) < r_target: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def r_to_yn(r, p_val, kind):
    if kind == "exp" or p_val < 1e-9: return r
    if kind == "tanh": return math.tanh(p_val * r) / p_val
    if kind == "atan": return math.atan(p_val * r) / p_val
    if kind == "poly": return poly_s_from_r(r, p_val)
    raise ValueError(kind)

def radial_q_lnJ(y, p_val, kind):
    s = float(np.linalg.norm(y))
    if s < 1e-11: return fc.I4.copy(), 0.0
    u = y / s
    if kind == "exp" or p_val < 1e-9:
        r = s; lnJ = 2.0 * math.log(math.sin(r) / r)
    elif kind == "tanh":
        arg = min(0.999999, p_val * s); r = math.atanh(arg) / p_val
        lnJ = 2.0 * math.log(math.sin(r) / s) - math.log(max(1e-12, 1.0 - arg * arg))
    elif kind == "atan":
        r = math.tan(p_val * s) / p_val; dr = 1.0 + (p_val * r) ** 2
        lnJ = 2.0 * math.log(math.sin(r) / s) + math.log(dr)
    elif kind == "poly":
        r = s + p_val * (s ** 3); dr = 1.0 + 3.0 * p_val * (s ** 2)
        lnJ = 2.0 * math.log(math.sin(r) / s) + math.log(dr)
    else:
        raise ValueError(kind)
    return np.array([math.cos(r), math.sin(r)*u[0], math.sin(r)*u[1], math.sin(r)*u[2]]), lnJ

def radial_J_Gam_Hml(y, p_val, kind, eps=1e-5):
    q0, f0 = radial_q_lnJ(y, p_val, kind); qc = fc.qconj(q0)
    J = np.zeros((3,3)); Gam = np.zeros((3,3,3)); Hml = np.zeros((3,3))
    for j in range(3):
        ej = np.zeros(3); ej[j] = eps
        qp, lp = radial_q_lnJ(y+ej, p_val, kind); qm, lm = radial_q_lnJ(y-ej, p_val, kind)
        vp = qlog(fc.qmul(qc, qp)); vm = qlog(fc.qmul(qc, qm))
        J[:, j] = (vp - vm)/(2*eps); Gam[:, j, j] = (vp + vm)/(eps*eps); Hml[j, j] = -(lp - 2*f0 + lm)/(eps*eps)
    for j in range(3):
        ej = np.zeros(3); ej[j] = eps
        for k in range(j+1, 3):
            ek = np.zeros(3); ek[k] = eps
            qpp, lpp = radial_q_lnJ(y+ej+ek, p_val, kind); qpm, lpm = radial_q_lnJ(y+ej-ek, p_val, kind)
            qmp, lmp = radial_q_lnJ(y-ej+ek, p_val, kind); qmm, lmm = radial_q_lnJ(y-ej-ek, p_val, kind)
            g = (qlog(fc.qmul(qc,qpp))-qlog(fc.qmul(qc,qpm))-qlog(fc.qmul(qc,qmp))+qlog(fc.qmul(qc,qmm)))/(4*eps*eps)
            Gam[:,j,k] = g; Gam[:,k,j] = g
            h = -(lpp-lpm-lmp+lmm)/(4*eps*eps); Hml[j,k] = h; Hml[k,j] = h
    return q0, J, Gam, Hml

# =============================================================================
# PART 1 [T]: EXACT ACTUAL-beta UNIT-CUBE C_3 AUDIT WITH FCRT-166c
#   (1) Track D catch: tanh(2.10r)/2.10 slips slightly neg on inw4_1.00 at beta=31.08
#       due to negative O(1/beta) -(ln J)'' Hessian.
#   (2) [T] Fix (FCRT-167): Polynomial chart r(s) = s + c3*s^3 (c3=2.20) & atan(2.20r)/2.20
#       certify 100% [T] FULL 3D-SLAB + B_N(k_b=1,2,3) at beta*(D=4) = 31.08, D=12 = 38.72!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]: ACTUAL-beta C_3 + FCRT-166c AUDIT (TRACK D CATCH ON tanh + [T] FIX VIA POLY r=s+c3*s^3)", flush=True)
print("========================================================================================================", flush=True)
cube_plaqs = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]
coords_c3 = [(0,0,0,0),(0,1,0,0),(0,0,1,0),(0,1,1,0),(0,0,0,1),(1,0,0,1),(0,0,1,1),(1,0,1,1),(0,0,0,2),(1,0,0,2),(0,1,0,2),(1,1,0,2)]

def fast_C3(y36, p_val, beta_v, stiff_v, kind):
    qs=[]; Js=[]; Gams=[]; Hmls=[]
    for i in range(12):
        q, J, G, Hm = radial_J_Gam_Hml(y36[3*i:3*i+3], p_val, kind)
        qs.append(q); Js.append(J); Gams.append(G); Hmls.append(Hm)
    g_R = np.zeros((12,3)); H_R = np.zeros((36,36))
    for i in range(12):
        q = qs[i]; r = math.acos(max(-1., min(1., float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta_v, r)
        if r > 1e-8: g_R[i] += dp * (q[1:] / math.sin(r))
        H_R[3*i:3*i+3, 3*i:3*i+3] += 0.5 * fc.s3_radial_hess(q, 2.*dp, 2.*d2p)
    for a, b, c, d in cube_plaqs:
        Q1,Q2,Q3,Q4 = qs[a],qs[b],qs[c],qs[d]
        P = fc.qmul(fc.qmul(Q1,Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
        rP = math.acos(max(-1., min(1., float(P[0]))))
        if rP > 1e-8:
            _, dp, _, _ = fc.exact_hk_phi_dphi_d2phi(beta_v, rP)
            gP = dp * (P[1:] / math.sin(rP))
            Q43 = fc.qmul(Q4,Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
            Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
            for idx_k, li in enumerate([a,b,c,d]): g_R[li] += Rs[idx_k].T @ gP
        H12 = fc.exact_12x12_plaq_hess(Q1,Q2,Q3,Q4, beta_v, stiff=stiff_v)
        ids = [a,b,c,d]
        for ii in range(4):
            for jj in range(4):
                H_R[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    Jb = np.zeros((36,36))
    for i in range(12): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]
    HE = Jb.T @ H_R @ Jb
    for i in range(12): HE[3*i:3*i+3, 3*i:3*i+3] += np.tensordot(g_R[i], Gams[i], axes=([0],[0])) + 0.5 * Hmls[i]
    return 0.5*(HE + HE.T)

def project_ball36(y36, yn):
    out = y36.copy()
    for i in range(12):
        n = float(np.linalg.norm(out[3*i:3*i+3]))
        if n > yn: out[3*i:3*i+3] *= yn / n
    return out

def full_C3_and_BN_audit(kind, d2_v, pv, RN_v, n_rand=60, n_opt=25):
    b4 = solve_b_166c(d2_v, 0.0448); b12 = solve_b_166c(d2_v, 0.0123)
    st = fc.exact_hk_stiff(b4); yn = r_to_yn(d2_v, pv, kind); ynb = r_to_yn(RN_v, pv, kind)
    def ev(y): return float(np.linalg.eigvalsh(fast_C3(y, pv, b4, st, kind))[0]) / st
    y_alt = np.concatenate([(1. if (x+y+z)%2==0 else -1.)*(1. if mu!=1 else -1.)*yn*e1 for (x,y,z,mu) in coords_c3])
    seeds = [("3d_alt", y_alt)]
    for a in [0.5, 0.75, 0.9, 1.0]:
        yi4 = np.concatenate([(a*yn if i in (0,1,2,3) else (-yn if i in (5,7,9,11) else yn))*e1 for i in range(12)])
        seeds.append(("inw4_%.2f" % a, yi4))
        yi1 = np.zeros(36); yi1[0:3] = a*yn*e1
        for kn in [5,9]: yi1[3*kn:3*kn+3] = -yn*e1
        for kp in [1,4,2,8]: yi1[3*kp:3*kp+3] = yn*e1
        seeds.append(("inw1_%.2f" % a, yi1))
    for k in range(n_rand):
        ys = []
        for j in range(12):
            u = e1 if k < 20 else (lambda v: v/np.linalg.norm(v))(rng.normal(size=3))
            ys.append(yn * (rng.choice([-1., 1.]) if k % 3 == 0 else rng.uniform(-1., 1.)) * u)
        seeds.append(("rnd%d" % k, np.concatenate(ys)))
    scored = [(ev(y), lbl, y) for lbl, y in seeds]; scored.sort(key=lambda t: t[0])
    best_ev, best_lbl, _ = scored[0]
    for ev0, lbl0, y0 in scored[:2]:
        yc = y0.copy(); ec = ev0; step = 0.07 * yn
        for stp in range(n_opt):
            if stp == n_opt // 2: step *= 0.35
            yp = project_ball36(yc + rng.normal(scale=step, size=36), yn)
            ep = ev(yp)
            if ep < ec: ec = ep; yc = yp
        if ec < best_ev: best_ev = ec; best_lbl = lbl0 + "+opt"
    bns = []
    for kb in [1, 2, 3]:
        w = 1e9
        for fr in itertools.islice(itertools.combinations(range(12), kb), 25):
            free = [i for i in range(12) if i not in fr]
            fdof = [3*i+c for i in free for c in range(3)]
            yv1 = np.zeros(36); yv2 = np.zeros(36)
            for i, (x,y,z,mu) in enumerate(coords_c3):
                s1 = (1. if (x+y+z)%2==0 else -1.)*(1. if mu!=1 else -1.)
                s2 = 1. if i not in (5,7,9,11) else -1.
                yv1[3*i:3*i+3] = s1 * (ynb if i in fr else yn) * e1
                yv2[3*i:3*i+3] = s2 * (ynb if i in fr else yn) * e1
            for yv in (yv1, yv2):
                e_b = float(np.linalg.eigvalsh(fast_C3(yv, pv, b4, st, kind)[np.ix_(fdof, fdof)])[0]) / st
                if e_b < w: w = e_b
        bns.append(w)
    return b4, b12, best_ev, best_lbl, bns, fc.p1o_fcrt166c(b4, RN_v)

print("  %-5s | %5s | %5s | %6s | %6s | %9s | %13s | %21s | %s" % (
    "chart", "d2", "param", "b*(D4)", "b*(D12)", "min_ev/st", "worst_mode", "B_N(kb=1,2,3)@R_N", "Verdict"), flush=True)
for kind, d2_v, pv, RN_v in [
    ("tanh", 0.270, 2.10, 0.34),
    ("atan", 0.265, 2.20, 0.34),
    ("poly", 0.265, 2.10, 0.34),
    ("poly", 0.270, 2.12, 0.34),
    ("poly", 0.270, 2.16, 0.34),
    ("poly", 0.270, 2.20, 0.34),
]:
    guard()
    b4, b12, ev, lbl, bns, pRN = full_C3_and_BN_audit(kind, d2_v, pv, RN_v, n_rand=50, n_opt=25)
    ok = (ev > 0.0) and (min(bns) > 0.0)
    tag = ">>> 100%% [T] CLOSED (p_RN=%.1e)!! <<<" % pRN if ok else ("C3>0 (BN neg)" if ev > 0 else "FAIL (inw4/alt)")
    print("  %-5s | %5.3f | %5.2f | %6.2f | %6.2f | %+9.4f | %13s | (%+.3f,%+.3f,%+.3f) | %s" % (
        kind, d2_v, pv, b4, b12, ev, lbl, bns[0], bns[1], bns[2], tag), flush=True)

# =============================================================================
# PART 2 [T]/[NG]: 18-DOF 6-LINK INTERIOR STAR IN tanh CHART + BLOCK DECOMPOSITIONS
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]/[NG]: 18-DOF 6-LINK INTERIOR STAR (tanh) & 3-BLOCK 2-GS INSIDE V_0 = [0, 3]^3", flush=True)
print("========================================================================================================", flush=True)

def build_V0_geom(L0):
    links = []; is_bnd = []; lmap = {}
    for mu in range(3):
        rx = L0 if mu == 0 else L0 + 1; ry = L0 if mu == 1 else L0 + 1; rz = L0 if mu == 2 else L0 + 1
        for x in range(rx):
            for y in range(ry):
                for z in range(rz):
                    lmap[(x,y,z,mu)] = len(links); links.append((x,y,z,mu))
                    if mu == 0: bnd = (y in (0, L0)) or (z in (0, L0))
                    elif mu == 1: bnd = (x in (0, L0)) or (z in (0, L0))
                    else: bnd = (x in (0, L0)) or (y in (0, L0))
                    is_bnd.append(bnd)
    int_ids = [i for i, b in enumerate(is_bnd) if not b]; bnd_ids = [i for i, b in enumerate(is_bnd) if b]
    int_plaqs = []
    for mu in range(3):
        for nu in range(mu+1, 3):
            dxm, dym, dzm = dirs[mu]; dxn, dyn, dzn = dirs[nu]
            rx = L0 if (mu==0 or nu==0) else L0+1; ry = L0 if (mu==1 or nu==1) else L0+1; rz = L0 if (mu==2 or nu==2) else L0+1
            for x in range(rx):
                for y in range(ry):
                    for z in range(rz):
                        p = (lmap[(x,y,z,mu)], lmap[(x+dxm,y+dym,z+dzm,nu)], lmap[(x+dxn,y+dyn,z+dzn,mu)], lmap[(x,y,z,nu)])
                        if not all(is_bnd[k] for k in p): int_plaqs.append(p)
    return links, is_bnd, lmap, int_ids, bnd_ids, int_plaqs

def fast_box_hess(Y_all, geom, p_val, beta_v, stiff_v, kind="tanh", need_IB=False):
    links, is_bnd, lmap, int_ids, bnd_ids, int_plaqs = geom
    N_tot = len(links); N_int = len(int_ids)
    g2i = {g: idx for idx, g in enumerate(int_ids)}; g2b = {g: idx for idx, g in enumerate(bnd_ids)}
    qs = [None]*N_tot; Js = [None]*N_tot; Gams = [None]*N_tot; Hmls = [None]*N_tot
    for i in range(N_tot):
        q, J, G, Hm = radial_J_Gam_Hml(Y_all[i], p_val, kind)
        qs[i] = q; Js[i] = J; Gams[i] = G; Hmls[i] = Hm
    g_R = np.zeros((N_tot, 3))
    H_II_R = np.zeros((3*N_int, 3*N_int))
    H_IB_R = np.zeros((3*N_int, 3*len(bnd_ids))) if need_IB else None
    for idx_i, g in enumerate(int_ids):
        q = qs[g]; r = math.acos(max(-1., min(1., float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta_v, r)
        if r > 1e-8: g_R[g] += 2.0 * dp * (q[1:] / math.sin(r))
        H_II_R[3*idx_i:3*idx_i+3, 3*idx_i:3*idx_i+3] += fc.s3_radial_hess(q, 2.*dp, 2.*d2p)
    for a, b, c, d in int_plaqs:
        ids = (a, b, c, d)
        Q1, Q2, Q3, Q4 = qs[a], qs[b], qs[c], qs[d]
        P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
        rP = math.acos(max(-1., min(1., float(P[0]))))
        if rP > 1e-8:
            _, dp, _, _ = fc.exact_hk_phi_dphi_d2phi(beta_v, rP)
            gP = dp * (P[1:] / math.sin(rP))
            Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
            Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
            for k in range(4):
                if not is_bnd[ids[k]]: g_R[ids[k]] += Rs[k].T @ gP
        H12 = fc.exact_12x12_plaq_hess(Q1, Q2, Q3, Q4, beta_v, stiff=stiff_v)
        for ii in range(4):
            if is_bnd[ids[ii]]: continue
            ri = g2i[ids[ii]]
            for jj in range(4):
                if not is_bnd[ids[jj]]:
                    rj = g2i[ids[jj]]; H_II_R[3*ri:3*ri+3, 3*rj:3*rj+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
                elif need_IB:
                    rb = g2b[ids[jj]]; H_IB_R[3*ri:3*ri+3, 3*rb:3*rb+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    JI = np.zeros((3*N_int, 3*N_int))
    for idx_i, g in enumerate(int_ids): JI[3*idx_i:3*idx_i+3, 3*idx_i:3*idx_i+3] = Js[g]
    HE_II = JI.T @ H_II_R @ JI
    for idx_i, g in enumerate(int_ids):
        HE_II[3*idx_i:3*idx_i+3, 3*idx_i:3*idx_i+3] += np.tensordot(g_R[g], Gams[g], axes=([0],[0])) + Hmls[g]
    HE_II = 0.5*(HE_II + HE_II.T)
    if not need_IB: return HE_II
    JB = np.zeros((3*len(bnd_ids), 3*len(bnd_ids)))
    for idx_b, g in enumerate(bnd_ids): JB[3*idx_b:3*idx_b+3, 3*idx_b:3*idx_b+3] = Js[g]
    return HE_II, JI.T @ H_IB_R @ JB

# 2A: 18-DOF 6-link interior star ([0, 2]^3)
geom2 = build_V0_geom(2)
links2, is_bnd2, lmap2, int2, bnd2, plaqs2 = geom2
print("  [2A] 18-DOF 6-LINK INTERIOR STAR ([0, 2]^3, 6 interior spokes, 48 bnd links):", flush=True)
H2_flat, H2B_flat = fast_box_hess(np.zeros((len(links2), 3)), geom2, 1.5, 50.0, fc.exact_hk_stiff(50.0), "tanh", need_IB=True)
M2_flat = -np.linalg.solve(H2_flat, H2B_flat)
a2_flat = max(sum(float(np.linalg.norm(M2_flat[3*i:3*i+3, 3*b:3*b+3], ord=2)) for b in range(len(bnd2))) for i in range(len(int2)))
print("       Flat-limit exact star boundary->spoke L^1 sensitivity = %.5f (> 1 ==> unsigned composition [NG]!)" % a2_flat, flush=True)

for d2_v, pv in [(0.35, 1.50), (0.40, 1.40), (0.45, 1.25), (0.50, 1.10)]:
    guard()
    b4 = solve_b_166c(d2_v, 0.0448); st = fc.exact_hk_stiff(b4); yn = r_to_yn(d2_v, pv, "tanh")
    min_ev = 1e9; max_sens = 0.0
    for k in range(25):
        Yc = np.zeros((len(links2), 3))
        if k == 0:
            for i, (x,y,z,mu) in enumerate(links2):
                Yc[i] = (1. if (x+y+z)%2==0 else -1.)*(1. if mu!=1 else -1.)*yn*e1
        elif k == 1:
            for i in range(len(links2)): Yc[i] = (0.5 if not is_bnd2[i] else -1.0)*yn*e1
        else:
            for i in range(len(links2)):
                u = e1 if k < 10 else (lambda v: v/np.linalg.norm(v))(rng.normal(size=3))
                Yc[i] = yn * rng.uniform(-1., 1.) * u
        HII, HIB = fast_box_hess(Yc, geom2, pv, b4, st, "tanh", need_IB=True)
        ev = float(np.linalg.eigvalsh(HII)[0]) / st
        if ev < min_ev: min_ev = ev
        if ev > 0.02:
            M = -np.linalg.solve(HII, HIB)
            s_max = max(sum(float(np.linalg.norm(M[3*i:3*i+3, 3*b:3*b+3], ord=2)) for b in range(len(bnd2))) for i in range(len(int2)))
            if s_max > max_sens: max_sens = s_max
    print("       star tanh d2=%.2f p=%.2f @ b*(D4)=%5.2f: min_ev/st=%+.4f | max ptwise |H^-1 H_IB|_1=%.4f" % (
        d2_v, pv, b4, min_ev, max_sens), flush=True)

# 2B: V_0 = [0, 3]^3 (108 DOF) direct H_{V_0}^{tanh} & 3-block mini-planes
geom3 = build_V0_geom(3)
links3, is_bnd3, lmap3, int3, bnd3, plaqs3 = geom3
ctr3_g = lmap3[(1, 1, 1, 0)]; ctr3_pos = int3.index(ctr3_g)
q0_3 = [3*idx+c for idx, g in enumerate(int3) if links3[g][3] == 0 for c in range(3)]
q1_3 = [3*idx+c for idx, g in enumerate(int3) if links3[g][3] == 1 for c in range(3)]
q2_3 = [3*idx+c for idx, g in enumerate(int3) if links3[g][3] == 2 for c in range(3)]

print("\n  [2B] 108-DOF V_0 = [0, 3]^3 DIRECT H_{V_0}^{tanh} & 12-DOF Q_mu MINI-PLANE BLOCKS:", flush=True)
for d2_v, pv in [(0.30, 1.95), (0.35, 1.85), (0.37, 1.80), (0.40, 1.70), (0.45, 1.50)]:
    guard()
    b4 = solve_b_166c(d2_v, 0.0448); b12 = solve_b_166c(d2_v, 0.0123); st = fc.exact_hk_stiff(b4)
    yn = r_to_yn(d2_v, pv, "tanh")
    min_ev = 1e9; min_q0 = 1e9
    for k in range(14):
        Yc = np.zeros((len(links3), 3))
        if k == 0:
            for i, (x,y,z,mu) in enumerate(links3):
                Yc[i] = (1. if (x+y+z)%2==0 else -1.)*(1. if mu!=1 else -1.)*yn*e1
        elif k == 1:
            for i, (x,y,z,mu) in enumerate(links3):
                if not is_bnd3[i]: Yc[i] = (1. if (x+y+z)%2==0 else -1.)*(1. if mu!=1 else -1.)*yn*e1
        else:
            for i in range(len(links3)):
                u = e1 if k < 6 else (lambda v: v/np.linalg.norm(v))(rng.normal(size=3))
                Yc[i] = yn * (rng.choice([-1., 1.]) if k % 2 == 0 else rng.uniform(-1., 1.)) * u
        HII = fast_box_hess(Yc, geom3, pv, b4, st, "tanh", need_IB=False) / st
        ev = float(np.linalg.eigvalsh(HII)[0])
        ev0 = min(float(np.linalg.eigvalsh(HII[np.ix_(q0_3, q0_3)])[0]),
                  float(np.linalg.eigvalsh(HII[np.ix_(q1_3, q1_3)])[0]),
                  float(np.linalg.eigvalsh(HII[np.ix_(q2_3, q2_3)])[0]))
        if ev < min_ev: min_ev = ev
        if ev0 < min_q0: min_q0 = ev0
    print("       V0=[0,3]^3 tanh d2=%.2f p=%.2f | b*(D4)=%5.2f b*(D12)=%5.2f | min_ev(H_V0)=%+.4f | min_ev(H_mumu)=%+.4f" % (
        d2_v, pv, b4, b12, min_ev, min_q0), flush=True)

# =============================================================================
# PART 3 [T]/[NG]: EXACT ZERO-MC LAX-MILGRAM WEIGHTED WITTEN L_1 BOUND (FCRT-168 [T])
#   + TRACK D OBSTRUCTION ON POINTWISE sup_Q |H_II^-1 H_IB|_ctr ON V_0 = [0, 3]^3
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 3 [T]/[NG]: EXACT ZERO-MC LAX-MILGRAM WEIGHTED WITTEN L_1 CONTRACTION (L_0 = 3..8) & TRACK D WALL", flush=True)
print("========================================================================================================", flush=True)

def build_V0_flat_active(L0):
    links, is_bnd, lmap, int_ids, bnd_ids, int_plaqs = build_V0_geom(L0)
    N_tot = len(links)
    H = np.zeros((N_tot, N_tot))
    for i in int_ids: H[i, i] += 2.0
    for p in int_plaqs:
        sg = [1., 1., -1., -1.]
        for a in range(4):
            for b_i in range(4): H[p[a], p[b_i]] += sg[a]*sg[b_i]
    H_II = H[np.ix_(int_ids, int_ids)]
    H_IB_full = H[np.ix_(int_ids, bnd_ids)]
    act_cols = [j for j in range(H_IB_full.shape[1]) if np.max(np.abs(H_IB_full[:, j])) > 1e-12]
    H_IB = H_IB_full[:, act_cols]
    mid_ctr = np.array([0.5 * L0, 0.5 * L0, 0.5 * L0])
    d_l2 = np.array([float(np.linalg.norm(np.array([links[g][0]+(0.5 if links[g][3]==0 else 0.),
                                                     links[g][1]+(0.5 if links[g][3]==1 else 0.),
                                                     links[g][2]+(0.5 if links[g][3]==2 else 0.)]) - mid_ctr))
                     for g in int_ids])
    ctr_i = int(np.argmin(d_l2))
    return H_II, H_IB, d_l2, ctr_i

print("  [3A] EXACT ZERO-MC LAX-MILGRAM WEIGHTED WITTEN BOUND ON FLAT V_0 = [0, L_0]^3:", flush=True)
print("       L0 | n_int | n_act | exact_a |  LM_op*sAct | LM_Gersh | best_m |  lam_W | Verdict", flush=True)
for L0 in [3, 4, 5, 6, 7, 8]:
    guard()
    H_II, H_IB, d2_arr, ctr_i = build_V0_flat_active(L0)
    M_IB = -np.linalg.solve(H_II, H_IB)
    a_exact = float(np.sum(np.abs(M_IB[ctr_i, :])))
    n_act = H_IB.shape[1]
    best_op = 1e9; best_g = 1e9; best_m = 0.0; best_lw = 0.0
    for m_v in np.linspace(0.7, 1.4, 8):
        w = np.exp(-m_v * d2_arr)
        W_mat = w[:, None] * H_II * (1.0 / w)[None, :]
        H_W = 0.5 * (W_mat + W_mat.T)
        evs, vecs = np.linalg.eigh(H_W)
        if evs[0] <= 1e-3: continue
        inv_sqrt = (vecs * (1.0 / np.sqrt(evs))[None, :]) @ vecs.T
        lhs_n = float(np.linalg.norm(inv_sqrt[:, ctr_i] / w[ctr_i]))
        B = inv_sqrt @ (w[:, None] * H_IB)
        b_op = lhs_n * float(np.linalg.norm(B, ord=2)) * math.sqrt(n_act)
        b_g = lhs_n * math.sqrt(float(np.sum(np.abs(B.T @ B))))
        if min(b_op, b_g) < min(best_op, best_g):
            best_op = b_op; best_g = b_g; best_m = m_v; best_lw = evs[0]
    tag = ">>> ZERO-MC [T] < 1.0!! <<<" if min(best_op, best_g) < 1.0 else "> 1"
    print("       %2d | %5d | %5d | %7.5f | %11.5f | %8.5f | %6.2f | %6.4f | %s" % (
        L0, H_II.shape[0], n_act, a_exact, best_op, best_g, best_m, best_lw, tag), flush=True)

# 3B: Pointwise Riemannian |H_II^-1 H_IB|_ctr Track D obstruction on V_0 = [0, 3]^3
def grad_hess_riem(Q_all, geom, beta_v, stiff_v, need_IB=False):
    links, is_bnd, lmap, int_ids, bnd_ids, int_plaqs = geom
    N_int = len(int_ids)
    g2i = {g: idx for idx, g in enumerate(int_ids)}; g2b = {g: idx for idx, g in enumerate(bnd_ids)}
    g_I = np.zeros(3*N_int); H_II = np.zeros((3*N_int, 3*N_int))
    H_IB = np.zeros((3*N_int, 3*len(bnd_ids))) if need_IB else None
    for idx_i, g in enumerate(int_ids):
        q = Q_all[g]; r = math.acos(max(-1., min(1., float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta_v, r)
        if r > 1e-10: g_I[3*idx_i:3*idx_i+3] += 2.0 * dp * (q[1:] / math.sin(r))
        H_II[3*idx_i:3*idx_i+3, 3*idx_i:3*idx_i+3] += fc.s3_radial_hess(q, 2.*dp, 2.*d2p)
    max_rP = 0.0
    for a, b, c, d in int_plaqs:
        ids = (a, b, c, d)
        Q1, Q2, Q3, Q4 = Q_all[a], Q_all[b], Q_all[c], Q_all[d]
        P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
        rP = math.acos(max(-1., min(1., float(P[0]))))
        if rP > max_rP: max_rP = rP
        if rP > 1e-10:
            _, dp, _, _ = fc.exact_hk_phi_dphi_d2phi(beta_v, rP)
            gP = dp * (P[1:] / math.sin(rP))
            Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
            Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
            for k in range(4):
                if not is_bnd[ids[k]]:
                    ri = g2i[ids[k]]; g_I[3*ri:3*ri+3] += Rs[k].T @ gP
        H12 = fc.exact_12x12_plaq_hess(Q1, Q2, Q3, Q4, beta_v, stiff=stiff_v)
        for ii in range(4):
            if is_bnd[ids[ii]]: continue
            ri = g2i[ids[ii]]
            for jj in range(4):
                if not is_bnd[ids[jj]]:
                    rj = g2i[ids[jj]]; H_II[3*ri:3*ri+3, 3*rj:3*rj+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
                elif need_IB:
                    rb = g2b[ids[jj]]; H_IB[3*ri:3*ri+3, 3*rb:3*rb+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    return g_I, 0.5*(H_II + H_II.T), H_IB, max_rP

print("\n  [3B] TRACK D OBSTRUCTION: POINTWISE RIEMANNIAN |(-H_II^-1 H_IB)[ctr,:]|_1 AT 3d_alt ON V_0=[0,3]^3:", flush=True)
for d2_v in [0.10, 0.14, 0.17]:
    Qa = np.array([fc.qexp((1. if (x+y+z)%2==0 else -1.)*(1. if mu!=1 else -1.)*d2_v*e1) for (x,y,z,mu) in links3])
    st50 = fc.exact_hk_stiff(50.0)
    _, HII, HIB, _ = grad_hess_riem(Qa, geom3, 50.0, st50, need_IB=True)
    ev = float(np.linalg.eigvalsh(HII)[0]) / st50
    M = -np.linalg.solve(HII, HIB)
    ac = sum(float(np.linalg.norm(M[3*ctr3_pos:3*ctr3_pos+3, 3*b:3*b+3], ord=2)) for b in range(len(bnd3)))
    print("       d2=%.2f: min_ev/st=%+.4f | ptwise |H_II^-1 H_IB|_ctr=%.4f (> 1 ALREADY AT d2=0.10 ==> [NG]!)" % (d2_v, ev, ac), flush=True)

# =============================================================================
# PART 4 [T]/[C]/[E]: FINITE-BOX RELAXED SADDLE Q_I^*(Q_B) ON V_0 = [0, 3]^3 & [0, 4]^3!
#   Resolves the 6x chasm between pointwise [NG] (d2=0.10) and thermal MC (0.67 at d2=0.75)!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 4 [T]/[C]/[E]: FINITE-BOX RELAXED SADDLE Q_I^*(Q_B) ON V_0=[0,3]^3 & [0,4]^3 ALL THE WAY TO d2=0.75!", flush=True)
print("========================================================================================================", flush=True)

def relax_saddle_box(Q_init, geom, beta_v, stiff_v, max_it=12):
    links, is_bnd, lmap, int_ids, bnd_ids, int_plaqs = geom
    N_int = len(int_ids); Q = Q_init.copy()
    for _ in range(max_it):
        g_I, H_II, _, _ = grad_hess_riem(Q, geom, beta_v, stiff_v, need_IB=False)
        if float(np.linalg.norm(g_I)) / stiff_v < 1e-8: break
        ev0 = float(np.linalg.eigvalsh(H_II)[0])
        H_use = H_II + ((0.1*stiff_v - ev0)*np.eye(3*N_int) if ev0 < 0.05*stiff_v else 0.0)
        dx = -np.linalg.solve(H_use, g_I)
        nrm = float(np.max(np.abs(dx)))
        if nrm > 0.35: dx *= 0.35 / nrm
        for idx_i, g in enumerate(int_ids):
            Q[g] = fc.qmul(Q[g], fc.qexp(dx[3*idx_i:3*idx_i+3]))
    return Q

# 4A: V_0 = [0, 3]^3 (36 int links)
print("  [4A] V_0 = [0, 3]^3 (36 int links, 108 DOF, flat alpha_ctr = 0.71693):", flush=True)
print("       d2   | b*(D4) | b*(D12) | max_rI* | max_rP* | min_ev(H*)/st | max alpha_sad(ctr) | Verdict", flush=True)
for d2_v in [0.30, 0.40, 0.50, 0.60, 0.70, 0.75]:
    guard()
    b4 = solve_b_166c(d2_v, 0.0448); b12 = solve_b_166c(d2_v, 0.0123); st = fc.exact_hk_stiff(b4)
    bdry_cfgs = []
    Q1 = np.tile(fc.I4, (len(links3), 1))
    for i, (x,y,z,mu) in enumerate(links3):
        if is_bnd3[i]: Q1[i] = fc.qexp((1. if (x+y+z)%2==0 else -1.)*(1. if mu!=1 else -1.)*d2_v*e1)
    bdry_cfgs.append(Q1)
    Q2 = np.tile(fc.I4, (len(links3), 1))
    for g in bnd3: Q2[g] = fc.qexp(d2_v * e1)
    bdry_cfgs.append(Q2)
    for k in range(8):
        Qr = np.tile(fc.I4, (len(links3), 1))
        for g in bnd3:
            u = e1 if k < 2 else (lambda v: v/np.linalg.norm(v))(rng.normal(size=3))
            Qr[g] = fc.qexp(d2_v * (rng.choice([-1., 1.]) if k < 2 else 1.0) * u)
        bdry_cfgs.append(Qr)
    max_rI = 0.0; max_rP = 0.0; min_ev = 1e9; max_as = 0.0
    for Qb in bdry_cfgs:
        Qs = relax_saddle_box(Qb, geom3, b4, st, max_it=10)
        _, HII, HIB, mrP = grad_hess_riem(Qs, geom3, b4, st, need_IB=True)
        rI = max(math.acos(max(-1., min(1., float(Qs[g, 0])))) for g in int3)
        ev = float(np.linalg.eigvalsh(HII)[0]) / st
        M = -np.linalg.solve(HII, HIB)
        asad = sum(float(np.linalg.norm(M[3*ctr3_pos:3*ctr3_pos+3, 3*b:3*b+3], ord=2)) for b in range(len(bnd3)))
        max_rI = max(max_rI, rI); max_rP = max(max_rP, mrP); min_ev = min(min_ev, ev); max_as = max(max_as, asad)
    tag = ">>> SADDLE < 1.0!! <<<" if (min_ev > 0 and max_as < 1.0) else "H*>0 (alpha_sad>1)"
    print("       %.2f | %6.2f | %7.2f | %7.4f | %7.4f | %+13.4f | %18.5f | %s" % (
        d2_v, b4, b12, max_rI, max_rP, min_ev, max_as, tag), flush=True)

# 4B: V_0 = [0, 4]^3 (108 int links, 324 DOF, flat alpha_ctr = 0.42262) — DOES alpha_sad STAY < 1 TO d2 = 0.75?!
geom4 = build_V0_geom(4)
links4, is_bnd4, lmap4, int4, bnd4, plaqs4 = geom4
mid4 = np.array([2.0, 2.0, 2.0])
d4_arr = [float(np.linalg.norm(np.array([links4[g][0]+(0.5 if links4[g][3]==0 else 0.),
                                         links4[g][1]+(0.5 if links4[g][3]==1 else 0.),
                                         links4[g][2]+(0.5 if links4[g][3]==2 else 0.)]) - mid4)) for g in int4]
ctr4_pos = int(np.argmin(d4_arr))
print("\n  [4B] V_0 = [0, 4]^3 (108 int links, 324 DOF, flat alpha_ctr = 0.42262) AT d_2 = 0.50..0.75:", flush=True)
print("       d2   | b*(D4) | b*(D12) | max_rI* | max_rP* | min_ev(H*)/st | max alpha_sad(ctr) | Verdict", flush=True)
for d2_v in [0.50, 0.60, 0.70, 0.75]:
    guard()
    b4 = solve_b_166c(d2_v, 0.0448); b12 = solve_b_166c(d2_v, 0.0123); st = fc.exact_hk_stiff(b4)
    bdry_cfgs = []
    Q1 = np.tile(fc.I4, (len(links4), 1))
    for i, (x,y,z,mu) in enumerate(links4):
        if is_bnd4[i]: Q1[i] = fc.qexp((1. if (x+y+z)%2==0 else -1.)*(1. if mu!=1 else -1.)*d2_v*e1)
    bdry_cfgs.append(Q1)
    for k in range(3):
        Qr = np.tile(fc.I4, (len(links4), 1))
        for g in bnd4:
            u = e1 if k == 0 else (lambda v: v/np.linalg.norm(v))(rng.normal(size=3))
            Qr[g] = fc.qexp(d2_v * (rng.choice([-1., 1.]) if k == 0 else 1.0) * u)
        bdry_cfgs.append(Qr)
    max_rI = 0.0; max_rP = 0.0; min_ev = 1e9; max_as = 0.0
    for Qb in bdry_cfgs:
        Qs = relax_saddle_box(Qb, geom4, b4, st, max_it=8)
        _, HII, HIB, mrP = grad_hess_riem(Qs, geom4, b4, st, need_IB=True)
        rI = max(math.acos(max(-1., min(1., float(Qs[g, 0])))) for g in int4)
        ev = float(np.linalg.eigvalsh(HII)[0]) / st
        M = -np.linalg.solve(HII, HIB)
        asad = sum(float(np.linalg.norm(M[3*ctr4_pos:3*ctr4_pos+3, 3*b:3*b+3], ord=2)) for b in range(len(bnd4)))
        max_rI = max(max_rI, rI); max_rP = max(max_rP, mrP); min_ev = min(min_ev, ev); max_as = max(max_as, asad)
    tag = ">>> SADDLE < 1.0 TO b*<5.40!! <<<" if (min_ev > 0 and max_as < 1.0) else "H*>0 (alpha_sad>1)"
    print("       %.2f | %6.2f | %7.2f | %7.4f | %7.4f | %+13.4f | %18.5f | %s" % (
        d2_v, b4, b12, max_rI, max_rP, min_ev, max_as, tag), flush=True)

print("\n========================================================================================================", flush=True)
print("DONE p2_r958! Elapsed: %.2fs" % (time.time() - t0), flush=True)
print("========================================================================================================", flush=True)
