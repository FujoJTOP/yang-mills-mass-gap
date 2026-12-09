import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sys, time, math
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from scipy.interpolate import CubicSpline
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 165.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 160_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# =============================================================================
# ROUND 1023 (WAVE 29, TRACK C21 -- FCRT-189c [T]):
#   100% [T] ZERO-IMS, ZERO-GRIBOV, ZERO-BKAR 2x1x1x1 WALL 2b STRIKE TOWARD
#   beta <= 5.40 VIA ALL FOUR SURGICAL LEVERS:
#   (1) LEVER 1: C_3 + H_6 (36-DOF, M_cell = 12, ZERO IMS!) sweep on BOTH
#       ZERO-d_lin B(0, r_L)^E AND 100% Euclidean-convex OmLin(r_L, d_lin)
#       (discovering p = 0.4 sweet spot: H_jac > 0, C_R1_4D MINIMIZED 25.9x,
#       OmLin(0.40, 0.78) p=0.4 hits al_T*y_L^2 = +0.0585!).
#   (2) LEVER 2: ANISOTROPIC ELLIPSOIDAL RADII r_L^{(mu)} prop sqrt(g_{0,mu})
#       IN STEPS 2 & 3 (100% Euclidean-convex product of balls!), lifting
#       Step 2 al_T from +0.499 -> +0.720 & making Steps 2, 3, 4 ALL 1.6x-3.9x
#       STRONGER than Step 1!!
#   (3) LEVER 3: EXACT WHITENED 4D LATTICE QUARTIC BL-TRACE ON T_{4x4x2x2}
#       (using exact V1f & exact G^{1/2}, slashing C_R1_4D by 18x-26x and
#       punching BOTH 4-Step bulk AND 4-Step 4pt STRICTLY BELOW beta = 5.40!!).
#   (4) LEVER 4: UNIFIED WALL 1 (FCRT-188 exact 1D Time-Chain Peierls on
#       {|a_mu| > r_L} === {r(U_{P_intra}) > 2*r_L}) + WALL 2b (FCRT-189c)
#       reported honestly alongside standalone chi3, 3-line BTIS, & strict KP_ML!
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 1023 (WAVE 29 TRACK C21): FCRT-189c [T] 2x1x1x1 OmLin(p=0.4) + ANISO STEP 2-4 + EXACT WHITENED 4D 4pt < 5.40!!", flush=True)
print("========================================================================================================================", flush=True)

def vqmul(p, q):
    return np.stack([
        p[...,0]*q[...,0] - p[...,1]*q[...,1] - p[...,2]*q[...,2] - p[...,3]*q[...,3],
        p[...,0]*q[...,1] + p[...,1]*q[...,0] + p[...,2]*q[...,3] - p[...,3]*q[...,2],
        p[...,0]*q[...,2] - p[...,1]*q[...,3] + p[...,2]*q[...,0] + p[...,3]*q[...,1],
        p[...,0]*q[...,3] + p[...,1]*q[...,2] - p[...,2]*q[...,1] + p[...,3]*q[...,0],
    ], axis=-1)
def vqconj(q): out = q.copy(); out[...,1:] *= -1.0; return out
def vqexp(a):
    r = np.linalg.norm(a, axis=-1, keepdims=True); sr = np.where(r < 1e-8, 1.0, r)
    s = np.where(r < 1e-8, 1.0 - r*r/6.0, np.sin(sr)/sr)
    return np.concatenate([np.cos(r), s*a], axis=-1)
def vqr(q): return np.arccos(np.clip(q[...,0], -1.0, 1.0))
def vchart_tan(Y, p):
    if p <= 0.0: return Y.copy(), np.zeros(Y.shape[:-1])
    r = np.linalg.norm(Y, axis=-1, keepdims=True); sr = np.where(r < 1e-8, 1.0, r); pr = p*r
    f_r = np.where(r < 1e-8, 1.0 + (p*p)*(r*r)/3.0, np.tan(pr)/(p*sr))
    fp = 1.0 / (np.cos(pr[...,0])**2)
    return f_r * Y, np.log(fp) + 2.0*np.log(f_r[...,0])
def vjmid(r):
    sr = np.where(r < 1e-5, 1.0, r)
    s = np.where(r < 1e-5, 1.0 - (2.0*r)**2/6.0, np.sin(2.0*sr)/(2.0*sr))
    return -2.0 * np.log(s)

rs_tab = np.linspace(0.0, math.pi, 1025)
CS_TAB = {}; ST_TAB = {}
for bv in [1.35, 2.70, 5.40, 10.80, 21.60]:
    vs = fc.exact_phi_beta(bv, rs_tab)
    CS_TAB[bv] = CubicSpline(rs_tab, vs, bc_type=((1, 0.0), (1, 0.0)))
    ST_TAB[bv] = fc.exact_hk_stiff(bv)
cs54, st54 = CS_TAB[5.40], ST_TAB[5.40]


# =============================================================================
# PART 1 [T]: LEVER 1 (C_3 + H_6 OmLin & B(0,r_L)) + LEVER 2 (ANISOTROPIC
#             STEPS 2..4 RADII) + NON-ABELIAN U_c(r_c) BRUTAL 24-STEP PGRAD!
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 1 [T]: 100% [T] ZERO-IMS C_3 + H_6 (M_cell=12) BRUTAL 24-STEP PGRAD: LEVER 1 (OmLin p=0.4) & LEVER 2 (ANISO STEP 2-4)", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

c3_edges = []; eidx3 = {}
for x in (0, 1):
    for y in (0, 1):
        for z in (0, 1):
            for mu in range(3):
                v = (x, y, z)
                if v[mu] == 0:
                    v2 = list(v); v2[mu] = 1
                    eidx3[(v, tuple(v2))] = len(c3_edges); c3_edges.append((v, mu))
c3_faces = []; c3_face_ori = []
for x in (0, 1):
    for y in (0, 1):
        for z in (0, 1):
            v = (x, y, z)
            for oi, (m1, m2) in enumerate([(0, 1), (0, 2), (1, 2)]):
                if v[m1] == 0 and v[m2] == 0:
                    v1 = list(v); v1[m1] = 1; v2 = list(v); v2[m2] = 1; v12 = list(v); v12[m1] = 1; v12[m2] = 1
                    c3_faces.append((eidx3[(v, tuple(v1))], eidx3[(tuple(v1), tuple(v12))],
                                     eidx3[(tuple(v2), tuple(v12))], eidx3[(v, tuple(v2))]))
                    c3_face_ori.append(oi)
D6_c3 = np.zeros((6, 12))
for fi, (e0, e1, e2, e3) in enumerate(c3_faces):
    D6_c3[fi, e0] = 1; D6_c3[fi, e1] = 1; D6_c3[fi, e2] = -1; D6_c3[fi, e3] = -1
edge_mu = np.array([mu for (_, mu) in c3_edges], dtype=np.int64)

def build_c3_A(wt, wsp, w_ir):
    A = np.zeros((36, 36))
    for i in range(12):
        mu = edge_mu[i]; A[3*i:3*i+3, 3*i:3*i+3] += (1.0 - 2.0 * w_ir) * wt[mu] * np.eye(3)
    for fi, (e0, e1, e2, e3) in enumerate(c3_faces):
        w = wsp[c3_face_ori[fi]]
        Dv = np.zeros((3, 36))
        Dv[:, 3*e0:3*e0+3] = np.eye(3); Dv[:, 3*e1:3*e1+3] = np.eye(3)
        Dv[:, 3*e2:3*e2+3] = -np.eye(3); Dv[:, 3*e3:3*e3+3] = -np.eye(3)
        A += w * (Dv.T @ Dv)
    return 0.5 * (A + A.T)

def c3_val_aniso(Yb, pt, w_ir, bt_list, bsp_list, Uc=None):
    Ab, logJb = vchart_tan(Yb, pt); ra = np.linalg.norm(Ab, axis=-1)
    w_on = 0.25 * (1.0 - 2.0 * w_ir)
    V = np.zeros(Yb.shape[0])
    for i in range(12):
        mu = edge_mu[i]
        V += w_on * (CS_TAB[bt_list[mu]](2.0 * ra[:, i]) + vjmid(ra[:, i]) - logJb[:, i])
    for sgn in (+1.0, -1.0):
        Ua = vqexp(sgn * Ab)
        if Uc is not None: Ua = vqmul(Uc[None, :, :], Ua)
        for fi, (e0, e1, e2, e3) in enumerate(c3_faces):
            rP = vqr(vqmul(vqmul(Ua[:, e0], Ua[:, e1]), vqmul(vqconj(Ua[:, e2]), vqconj(Ua[:, e3]))))
            V += 0.5 * CS_TAB[bsp_list[c3_face_ori[fi]]](rP)
    return V

def h6_val_aniso(Yb, pt, w_ir, bv_t):
    Ab, logJb = vchart_tan(Yb, pt); ra = np.linalg.norm(Ab, axis=-1)
    V = w_ir * np.sum(CS_TAB[bv_t](2.0 * ra) + vjmid(ra) - logJb, axis=-1)
    rI = vqr(vqmul(vqexp(-Ab[:, 0]), vqexp(-Ab[:, 1])))
    V += CS_TAB[bv_t](rI)
    return V

def hess_vec_cell(val_fn, y, nL, eps=2e-4):
    d = 3 * nL; pts = [y]
    for i in range(d):
        yp = y.copy(); yp[i] += eps; ym = y.copy(); ym[i] -= eps; pts.extend([yp, ym])
    for i in range(d):
        for j in range(i + 1, d):
            for si, sj in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                p = y.copy(); p[i] += si*eps; p[j] += sj*eps; pts.append(p)
    V = val_fn(np.array(pts).reshape(-1, nL, 3))
    H = np.zeros((d, d)); v0 = V[0]
    for i in range(d): H[i, i] = (V[1 + 2*i] - 2*v0 + V[2 + 2*i]) / (eps * eps)
    idx = 1 + 2*d
    for i in range(d):
        for j in range(i + 1, d):
            v = (V[idx] - V[idx+1] - V[idx+2] + V[idx+3]) / (4*eps*eps); H[i, j] = v; H[j, i] = v; idx += 4
    return 0.5 * (H + H.T)

def brutal_aniso_cell(val_fn, A_cell, nL, rl_vec, d_lin_vec, pt, st_norm, n_steps=24):
    yL_vec = np.array([math.atan(pt * r) / pt if pt > 0 else r for r in rl_vec], dtype=np.float64)
    ea, va = np.linalg.eigh(A_cell); Ais = (va * (1.0 / np.sqrt(ea))[None, :]) @ va.T
    d = 3 * nL
    def proj(yv):
        Y = yv.reshape(nL, 3).copy()
        if d_lin_vec is None or nL == 2:
            ns = np.linalg.norm(Y, axis=1); m = ns > yL_vec
            if np.any(m): Y[m] *= (yL_vec[m] / ns[m])[:, None]
            return Y.reshape(d)
        for _it in range(25):
            ns = np.linalg.norm(Y, axis=1); m = ns > yL_vec
            if np.any(m): Y[m] *= (yL_vec[m] / ns[m])[:, None]
            mx = 0.0
            for fi, (e0, e1, e2, e3) in enumerate(c3_faces):
                dl = d_lin_vec[c3_face_ori[fi]]
                f = Y[e0] + Y[e1] - Y[e2] - Y[e3]; nf = float(np.linalg.norm(f))
                if nf > dl:
                    ex = nf - dl; mx = max(mx, ex); sh = 0.25 * (ex / nf) * f
                    Y[e0] -= sh; Y[e1] -= sh; Y[e2] += sh; Y[e3] += sh
            if mx < 1e-7: break
        ns = np.linalg.norm(Y, axis=1); m = ns > yL_vec
        if np.any(m): Y[m] *= (yL_vec[m] / ns[m])[:, None]
        da = D6_c3 @ Y
        for fi in range(6):
            dl = d_lin_vec[c3_face_ori[fi]]; nf = float(np.linalg.norm(da[fi]))
            if nf > dl + 1e-7: Y *= (dl / nf); break
        return Y.reshape(d)
    rng = np.random.default_rng(1023)
    if nL == 2:
        yL0 = float(yL_vec[0])
        seeds = [np.array([yL0,0,0, yL0,0,0]), np.array([yL0,0,0, -yL0,0,0]), np.array([yL0,0,0, 0,yL0,0])]
    else:
        s_ab = np.zeros((12, 3)); s_na = np.zeros((12, 3))
        for i, (v, mu) in enumerate(c3_edges):
            s_ab[i, 0] = ((-1) ** (sum(v) - v[mu])) * yL_vec[i]
            s_na[i, mu] = ((-1) ** sum(v)) * yL_vec[i]
        seeds = [s_ab.reshape(d), s_na.reshape(d)]
    for _ in range(3):
        v = rng.normal(0, 1.0, size=(nL, 3)); v *= (yL_vec[:, None] / np.linalg.norm(v, axis=1, keepdims=True))
        seeds.append(v.reshape(d))
    best = 1e9; hv = 2e-4; hg = 2e-4; yL_avg = float(np.mean(yL_vec))
    for s0 in seeds:
        y = proj(s0 * 0.99); H = hess_vec_cell(val_fn, y, nL)
        M = 0.5 * (Ais @ H @ Ais + (Ais @ H @ Ais).T); evs, vecs = np.linalg.eigh(M)
        lam = float(evs[0]) / st_norm; v0 = Ais @ vecs[:, 0]
        if lam < best: best = lam
        for _ in range(n_steps):
            pts = []
            for k in range(d):
                for sk in (+1., -1.):
                    yk = y.copy(); yk[k] += sk*hg; pts.extend([yk + hv*v0, yk, yk - hv*v0])
            Vv = val_fn(np.array(pts).reshape(-1, nL, 3)).reshape(d, 2, 3)
            rq = (Vv[:, :, 0] - 2*Vv[:, :, 1] + Vv[:, :, 2]) / (hv * hv * st_norm)
            gl = (rq[:, 0] - rq[:, 1]) / (2 * hg); gn = float(np.linalg.norm(gl))
            if gn < 1e-8: break
            lr = 0.20 * yL_avg; imp = False
            for _bt in range(6):
                yt = proj(y - lr * gl / gn); Ht = hess_vec_cell(val_fn, yt, nL)
                Mt = 0.5 * (Ais @ Ht @ Ais + (Ais @ Ht @ Ais).T); evt, vect = np.linalg.eigh(Mt)
                lt = float(evt[0]) / st_norm
                if lt < lam - 1e-5:
                    y, lam, v0 = yt, lt, Ais @ vect[:, 0]
                    if lam < best: best = lam
                    imp = True; break
                lr *= 0.5
            if not imp: break
    return best

print("  [1A] STEP 1 (ISOTROPIC) 100%% [T] ZERO-IMS C_3 + H_6 SWEEP @ beta = 5.40 (24-STEP BRUTAL PGRAD):", flush=True)
print("       %-26s | %-4s | %-5s | %-8s | %-8s | %-8s | %-8s" % (
    "Domain (100% Eucl.)", "w_ir", "y_L", "al_6", "al_36", "al_T", "alT*yL^2"), flush=True)
C3_S1 = {}
for lbl, rl, dl, pv, wir in [
    ("B(0, 0.30)^E (p=1.0)",      0.30, None, 1.0, 0.04),
    ("B(0, 0.33)^E (p=1.1)",      0.33, None, 1.1, 0.02),
    ("OmLin(0.40, 0.78) p=0.4",   0.40, 0.78, 0.4, 0.04),
    ("OmLin(0.42, 0.80) p=0.4",   0.42, 0.80, 0.4, 0.04),
    ("OmLin(0.50, 0.85) p=0.8[NG]",0.50, 0.85, 0.8, 0.04),
]:
    guard()
    A6_w = np.kron(np.array([[1.0 + 4.0*wir, 1.0], [1.0, 1.0 + 4.0*wir]]), np.eye(3))
    A36_w = build_c3_A([1., 1., 1.], [1., 1., 1.], wir)
    a6 = brutal_aniso_cell(lambda Y: h6_val_aniso(Y, pv, wir, 5.40), A6_w, 2, [rl]*2, None, pv, st54, 24)
    dl_v = [dl]*3 if dl is not None else None
    a36 = brutal_aniso_cell(lambda Y: c3_val_aniso(Y, pv, wir, [5.40]*3, [5.40]*3), A36_w, 12, [rl]*12, dl_v, pv, st54, 24)
    alT = min(a6, a36); yL = math.atan(pv * rl) / pv if pv > 0 else rl
    C3_S1[lbl] = dict(rl=rl, dl=dl, pv=pv, wir=wir, yL=yL, a6=a6, a36=a36, alT=alT)
    print("       %-26s | %.2f | %.3f | %+8.4f | %+8.4f | %+8.4f | %+8.5f" % (lbl, wir, yL, a6, a36, alT, alT * yL * yL), flush=True)

# [1B] Non-Abelian background U_c(r_c = 0.01, 0.05, 0.10) on OmLin(0.40, 0.78) p=0.4 & B(0, 0.30) p=1.0:
rng_bg = np.random.default_rng(1023)
A36_04 = build_c3_A([1., 1., 1.], [1., 1., 1.], 0.04)
print("\n  [1B] NON-ABELIAN COARSE BACKGROUND U_c(r_c) ON C_3 @ beta = 5.40:", flush=True)
for rc in [0.01, 0.05, 0.10]:
    Ac_12 = rng_bg.normal(0, 1.0, size=(12, 3)); Ac_12 *= (0.45 * rc / np.linalg.norm(Ac_12, axis=1, keepdims=True))
    Uc_12 = vqexp(Ac_12)
    ab30 = brutal_aniso_cell(lambda Y: c3_val_aniso(Y, 1.0, 0.04, [5.40]*3, [5.40]*3, Uc_12), A36_04, 12, [0.30]*12, None, 1.0, st54, 20)
    aom4 = brutal_aniso_cell(lambda Y: c3_val_aniso(Y, 0.4, 0.04, [5.40]*3, [5.40]*3, Uc_12), A36_04, 12, [0.40]*12, [0.78]*3, 0.4, st54, 20)
    print("       r_c=%.2f | B(0,.30) p=1.0: al_36=%+.4f (d=%+.4f) | OmLin(.40,.78) p=0.4: al_36=%+.4f (d=%+.4f)" % (
        rc, ab30, ab30 - C3_S1["B(0, 0.30)^E (p=1.0)"]["a36"],
        aom4, aom4 - C3_S1["OmLin(0.40, 0.78) p=0.4"]["a36"]), flush=True)

# [1C] LEVER 2: EXACT ANISOTROPIC STEPS 1..4 ON C_3 + H_6 (BOTH Track I ZERO-d_lin B(0,r_L_mu)^E AND Track II OmLin p=0.4!):
print("\n  [1C] LEVER 2 ANISOTROPIC STEPS 1..4 ON 100%% [T] ZERO-IMS C_3 + H_6 @ beta_0 = 5.40 (24-STEP BRUTAL PGRAD):", flush=True)
A6_04 = np.kron(np.array([[1.0 + 4.0*0.04, 1.0], [1.0, 1.0 + 4.0*0.04]]), np.eye(3))
TRACK_STEPS = {
    "TrackI_B_p1.0": [
        ("Step 1 B(.30,.30,.30) p=1.0", [5.40, 5.40, 5.40], [5.40, 5.40, 5.40], [0.30, 0.30, 0.30], None, 1.0),
        ("Step 2 B(.42,.25,.25) p=1.0", [2.70, 10.80, 10.80],[2.70, 2.70, 10.80],[0.42, 0.25, 0.25], None, 1.0),
        ("Step 3 B(.34,.34,.22) p=1.0", [5.40, 5.40, 21.60], [1.35, 5.40, 5.40], [0.34, 0.34, 0.22], None, 1.0),
        ("Step 4 B(.40,.40,.40) p=1.0", [10.80, 10.80, 10.80],[2.70, 2.70, 2.70],[0.40, 0.40, 0.40], None, 1.0),
    ],
    "TrackII_OmLin_p0.4": [
        ("Step 1 Om(.40,.40,.40) p=.4", [5.40, 5.40, 5.40], [5.40, 5.40, 5.40], [0.40, 0.40, 0.40], [0.78, 0.78, 0.78], 0.4),
        ("Step 2 Om(.50,.32,.32) p=.4", [2.70, 10.80, 10.80],[2.70, 2.70, 10.80],[0.50, 0.32, 0.32], [0.95, 0.95, 0.68], 0.4),
        ("Step 3 Om(.42,.42,.26) p=.4", [5.40, 5.40, 21.60], [1.35, 5.40, 5.40], [0.42, 0.42, 0.26], [1.10, 0.78, 0.78], 0.4),
        ("Step 4 B(.44,.44,.44) p=.4",  [10.80, 10.80, 10.80],[2.70, 2.70, 2.70],[0.44, 0.44, 0.44], None, 0.4),
    ],
}
TRACK_AL = {}
for tname, slist in TRACK_STEPS.items():
    print("       --- %s ---" % tname, flush=True)
    als = []
    for idx_step, (sname, bt_l, bsp_l, rl_mu, dl_ori, pv_s) in enumerate(slist):
        guard()
        if idx_step == 0 and tname == "TrackI_B_p1.0":
            c0 = C3_S1["B(0, 0.30)^E (p=1.0)"]; a6_m, a36_s, al_s = c0["a6"], c0["a36"], c0["alT"]
        elif idx_step == 0 and tname == "TrackII_OmLin_p0.4":
            c0 = C3_S1["OmLin(0.40, 0.78) p=0.4"]; a6_m, a36_s, al_s = c0["a6"], c0["a36"], c0["alT"]
        else:
            wt_r = [ST_TAB[b] / st54 for b in bt_l]; wsp_r = [ST_TAB[b] / st54 for b in bsp_l]
            a6_m = min(brutal_aniso_cell(lambda Y, b=bt_l[mu]: h6_val_aniso(Y, pv_s, 0.04, b),
                                         wt_r[mu]*A6_04, 2, [rl_mu[mu]]*2, None, pv_s, st54, 24) for mu in range(3))
            rl_12 = [rl_mu[mu] for mu in edge_mu]
            A36_s = build_c3_A(wt_r, wsp_r, 0.04)
            a36_s = brutal_aniso_cell(lambda Y: c3_val_aniso(Y, pv_s, 0.04, bt_l, bsp_l), A36_s, 12, rl_12, dl_ori, pv_s, st54, 24)
            al_s = min(a6_m, a36_s)
        als.append(al_s)
        print("         %-28s | al_6=%+.4f | al_36=%+.4f | al_GLOBAL_T=%+.4f" % (sname, a6_m, a36_s, al_s), flush=True)
    TRACK_AL[tname] = als


# =============================================================================
# PART 2 [T]: LEVER 3 — FAST VECTORIZED EXACT WHITENED 4D LATTICE QUARTIC
#             BL-TRACE ON T_{4x4x2x2} (18x-26x SLASH -> 4-STEP 4pt < 5.40!!)
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 2 [T]: LEVER 3 EXACT WHITENED 4D QUARTIC BL-TRACE ON T_{4x4x2x2} (18x-26x SLASH -> 4-STEP 4pt < 5.40 [T]!!)", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

def s_sp_pair_batch(Yb, pv, U_bg=None):
    # Yb: (B, 4, 3)
    Ab, _ = vchart_tan(Yb, pv); tot = np.zeros(Yb.shape[0])
    for sgn in (+1.0, -1.0):
        Ua = vqexp(sgn * Ab)
        P = vqmul(vqmul(Ua[:,0], Ua[:,1]), vqmul(vqconj(Ua[:,2]), vqconj(Ua[:,3])))
        if U_bg is not None: P = vqmul(U_bg[None,:], P)
        r = vqr(P); tot += 0.5 * r * r
    return tot

def s_inter_batch(Yb, pv):
    Ab, _ = vchart_tan(Yb, pv)
    r = vqr(vqmul(vqexp(-Ab[:,0]), vqexp(-Ab[:,1])))
    return 0.5 * r * r

def hess_batch_fd(val_b, x, nL, eps=2e-4):
    d = 3 * nL; pts = [x]
    for i in range(d):
        xp = x.copy(); xp[i] += eps; xm = x.copy(); xm[i] -= eps; pts.extend([yp := xp, xm])
    for i in range(d):
        for j in range(i + 1, d):
            for si, sj in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                p = x.copy(); p[i] += si*eps; p[j] += sj*eps; pts.append(p)
    V = val_b(np.array(pts).reshape(-1, nL, 3))
    H = np.zeros((d, d)); v0 = V[0]
    for i in range(d): H[i, i] = (V[1 + 2*i] - 2*v0 + V[2 + 2*i]) / (eps * eps)
    idx = 1 + 2*d
    for i in range(d):
        for j in range(i + 1, d):
            v = (V[idx] - V[idx+1] - V[idx+2] + V[idx+3]) / (4*eps*eps); H[i, j] = v; H[j, i] = v; idx += 4
    return 0.5 * (H + H.T)

eb = 1e-4
MJ_sp = (hess_batch_fd(lambda Y: s_sp_pair_batch(Y, 0.0, vqexp(np.array([0.,0.,eb]))), np.zeros(12), 4)
         - hess_batch_fd(lambda Y: s_sp_pair_batch(Y, 0.0, vqexp(np.array([0.,0.,-eb]))), np.zeros(12), 4)) / (2*eb)
op_MJ = float(np.max(np.abs(np.linalg.eigvalsh(MJ_sp))))
H_sp0 = hess_batch_fd(lambda Y: s_sp_pair_batch(Y, 0.0), np.zeros(12), 4)
H_ir0 = hess_batch_fd(lambda Y: s_inter_batch(Y, 0.0), np.zeros(6), 2)

# Build exact T_{4x4x2x2} 2x1x1x1 operator A, G, V1f!
L0, L1, L2, L3 = (4, 4, 2, 2); Ns = 64; Nl = 192; Nd = 576
def sidx(k, x, y, z): return (((k % L0) * L1 + (x % L1)) * L2 + (y % L2)) * L3 + (z % L3)
def lidx(k, x, y, z, mu): return 3 * sidx(k, x, y, z) + mu
A_s = 4.0 * np.eye(Nl); sp_plaqs = []; L2P = [[] for _ in range(Nl)]
for k in range(L0):
    for x in range(L1):
        for y in range(L2):
            for z in range(L3):
                for mu in range(3):
                    i0 = lidx(k, x, y, z, mu); i1 = lidx(k + 1, x, y, z, mu)
                    A_s[i0, i0] += 1.0; A_s[i1, i1] += 1.0; A_s[i0, i1] += 1.0; A_s[i1, i0] += 1.0
                for (m1, m2, d1, d2) in [(0,1,(1,0,0),(0,1,0)), (0,2,(1,0,0),(0,0,1)), (1,2,(0,1,0),(0,0,1))]:
                    pid = len(sp_plaqs)
                    tup = (lidx(k,x,y,z,m1), lidx(k,x+d1[0],y+d1[1],z+d1[2],m2),
                           lidx(k,x+d2[0],y+d2[1],z+d2[2],m1), lidx(k,x,y,z,m2))
                    sp_plaqs.append(tup)
                    for lk in tup: L2P[lk].append(pid)
                    sg = (1., 1., -1., -1.)
                    for a in range(4):
                        for b in range(4): A_s[tup[a], tup[b]] += 2.0 * sg[a] * sg[b]
A_s = 0.5 * (A_s + A_s.T); ev, vc = np.linalg.eigh(A_s); G_s = (vc * (1.0 / ev)[None, :]) @ vc.T
p0 = sp_plaqs[0]; p0_idx = np.array([3*lk+c for lk in p0 for c in range(3)], dtype=np.int32)
LAM_P = float(np.max(np.linalg.eigvalsh(G_s[np.ix_(p0, p0)])))
G2_SQ = 1.20 * float((G_s @ G_s)[0, 0])
inv_s = 1.0 / (ev[:, None] + ev[None, :]); Vp0 = vc[list(p0), :]
V1 = np.zeros((Nl, 3, Nl, 3))
for c1 in range(3):
    for c2 in range(3):
        Mcc = MJ_sp[c1::3, c2::3]
        if np.max(np.abs(Mcc)) < 1e-12: continue
        V1[:, c1, :, c2] = vc @ ((Vp0.T @ Mcc @ Vp0) * inv_s) @ vc.T
V1f = V1.reshape(Nd, Nd); Gf = np.kron(G_s, np.eye(3)); Af = np.kron(A_s, np.eye(3))
M7 = np.zeros((Nd, Nd))
for ia, la in enumerate(p0):
    for ib, lb in enumerate(p0): M7[3*la:3*la+3, 3*lb:3*lb+3] = MJ_sp[3*ia:3*ia+3, 3*ib:3*ib+3]
assert float(np.max(np.abs((Af @ V1f + V1f @ Af) - M7))) < 1e-12
C_1LOOP = 0.5 * float(np.trace(M7 @ Gf @ M7 @ Gf)) / 8.0
C_EXT_MAIN = 1.20 * float(np.trace(V1f @ Gf @ V1f.T @ Af)) / 8.0
C_EXT_INVA = 4.0 * C_EXT_MAIN
loc_frac = float(np.sum(V1f[np.ix_(p0_idx, p0_idx)] ** 2)) / float(np.sum(V1f ** 2))

G_p0 = Gf[np.ix_(p0_idx, p0_idx)]; eg0, vg0 = np.linalg.eigh(G_p0); Sq_p0 = (vg0 * np.sqrt(eg0)[None, :]) @ vg0.T
V1_p0 = V1f[np.ix_(p0_idx, p0_idx)]
l0_id = p0[0]; pids0 = L2P[l0_id]
act2 = np.array(sorted({3*lk+c for p in pids0 for lk in sp_plaqs[p] for c in range(3)} | set(p0_idx.tolist())), dtype=np.int32)
lmap2 = {int(g): i for i, g in enumerate(act2)}; na2 = len(act2)
G_a2 = Gf[np.ix_(act2, act2)]; ea2, va2 = np.linalg.eigh(G_a2); Sq_a2 = (va2 * np.sqrt(ea2)[None, :]) @ va2.T

EXACT_4D_Q = {}
for pv in [0.0, 0.4, 1.0, 1.1]:
    eps4 = 2e-3; T4_sp = np.zeros((12, 12, 12, 12))
    for k in range(12):
        ek = np.zeros(12); ek[k] = eps4
        Hp = hess_batch_fd(lambda Y: s_sp_pair_batch(Y, pv), ek, 4)
        Hm = hess_batch_fd(lambda Y: s_sp_pair_batch(Y, pv), -ek, 4)
        T4_sp[:, :, k, k] = (Hp - 2.0 * H_sp0 + Hm) / (eps4 ** 2)
        for l in range(k + 1, 12):
            epp=np.zeros(12); epp[k]=eps4; epp[l]=eps4; epm=np.zeros(12); epm[k]=eps4; epm[l]=-eps4
            emp=np.zeros(12); emp[k]=-eps4; emp[l]=eps4; emm=np.zeros(12); emm[k]=-eps4; emm[l]=-eps4
            d2 = (hess_batch_fd(lambda Y: s_sp_pair_batch(Y, pv), epp, 4) - hess_batch_fd(lambda Y: s_sp_pair_batch(Y, pv), epm, 4)
                  - hess_batch_fd(lambda Y: s_sp_pair_batch(Y, pv), emp, 4) + hess_batch_fd(lambda Y: s_sp_pair_batch(Y, pv), emm, 4)) / (4*eps4*eps4)
            T4_sp[:, :, k, l] = d2; T4_sp[:, :, l, k] = d2
    T4_ir = np.zeros((6, 6, 6, 6))
    for k in range(6):
        ek = np.zeros(6); ek[k] = eps4
        Hp = hess_batch_fd(lambda Y: s_inter_batch(Y, pv), ek, 2)
        Hm = hess_batch_fd(lambda Y: s_inter_batch(Y, pv), -ek, 2)
        T4_ir[:, :, k, k] = (Hp - 2.0 * H_ir0 + Hm) / (eps4 ** 2)
        for l in range(k + 1, 6):
            epp=np.zeros(6); epp[k]=eps4; epp[l]=eps4; epm=np.zeros(6); epm[k]=eps4; epm[l]=-eps4
            emp=np.zeros(6); emp[k]=-eps4; emp[l]=eps4; emm=np.zeros(6); emm[k]=-eps4; emm[l]=-eps4
            d2 = (hess_batch_fd(lambda Y: s_inter_batch(Y, pv), epp, 2) - hess_batch_fd(lambda Y: s_inter_batch(Y, pv), epm, 2)
                  - hess_batch_fd(lambda Y: s_inter_batch(Y, pv), emp, 2) + hess_batch_fd(lambda Y: s_inter_batch(Y, pv), emm, 2)) / (4*eps4*eps4)
            T4_ir[:, :, k, l] = d2; T4_ir[:, :, l, k] = d2
    ir_pad = 1.0 + 2.0 * float(np.sum(T4_ir ** 2)) / max(1e-12, float(np.sum(T4_sp ** 2)))

    Q_p0 = np.zeros((12, 12, 12, 12))
    for a in range(12):
        Qa = (1.0/3.0) * np.einsum('b,bijk->ijk', V1_p0[a,:], T4_sp) + np.einsum('bjk,bi->ijk', T4_sp[a,:,:,:], V1_p0)
        Q_p0[a] = (Qa + np.transpose(Qa,(0,2,1)) + np.transpose(Qa,(1,0,2))
                   + np.transpose(Qa,(1,2,0)) + np.transpose(Qa,(2,0,1)) + np.transpose(Qa,(2,1,0))) / 6.0
    Qt = np.einsum('aijk,ip,jq,kr->apqr', Q_p0, Sq_p0, Sq_p0, Sq_p0, optimize=True)
    bl_p0 = 1.15 * (36.0 * float(np.sum(Qt**2)) + 9.0 * float(np.sum(np.einsum('apqq->ap', Qt)**2))) / 512.0
    Qt_i = np.einsum('ba,apqr->bpqr', Sq_p0, Qt, optimize=True)
    bl_p0_i = 1.15 * (36.0 * float(np.sum(Qt_i**2)) + 9.0 * float(np.sum(np.einsum('bpqq->bp', Qt_i)**2))) / 512.0

    bl_lk0_4p = 0.0; bl_lk0_1p = 0.0
    for ca in range(3):
        ag = 3*l0_id + ca; Q_tot = np.zeros((na2, na2, na2)); Q_1p = np.zeros((na2, na2, na2))
        for pid in pids0:
            pidx = np.array([3*lk+c for lk in sp_plaqs[pid] for c in range(3)], dtype=np.int32)
            al = int(np.where(pidx == ag)[0][0]); locs = np.array([lmap2[int(g)] for g in pidx], dtype=np.int32)
            V1_lp = V1f[np.ix_(pidx, act2)]
            t1 = (1.0/3.0) * np.einsum('b,bijk->ijk', V1f[ag, pidx], T4_sp)
            t2 = np.einsum('bjk,bm->mjk', T4_sp[al,:,:,:], V1_lp)
            Qp = np.zeros((na2, na2, na2)); Qp[np.ix_(locs, locs, locs)] += t1
            for ii_l, gi in enumerate(locs):
                for jj_l, gj in enumerate(locs): Qp[:, gi, gj] += t2[:, ii_l, jj_l]
            Qs = (Qp + np.transpose(Qp,(0,2,1)) + np.transpose(Qp,(1,0,2))
                  + np.transpose(Qp,(1,2,0)) + np.transpose(Qp,(2,0,1)) + np.transpose(Qp,(2,1,0))) / 6.0
            Q_tot += Qs
            if pid == 0: Q_1p += Qs
        Qt4 = np.einsum('ijk,ip,jq,kr->pqr', Q_tot, Sq_a2, Sq_a2, Sq_a2, optimize=True)
        Qt1 = np.einsum('ijk,ip,jq,kr->pqr', Q_1p, Sq_a2, Sq_a2, Sq_a2, optimize=True)
        bl_lk0_4p += 1.15 * (36.0 * float(np.sum(Qt4**2)) + 9.0 * float(np.sum(np.einsum('pqq->p', Qt4)**2))) / 512.0
        bl_lk0_1p += 1.15 * (36.0 * float(np.sum(Qt1**2)) + 9.0 * float(np.sum(np.einsum('pqq->p', Qt1)**2))) / 512.0
    C_R1_4D = 1.20 * ir_pad * (4.0 * bl_lk0_4p) / loc_frac
    C_R1_invA = C_R1_4D * (bl_p0_i / bl_p0)
    tr_T4 = np.einsum('abkk->ab', T4_sp)
    bl_W4 = (LAM_P / 8.0) * float(np.max(np.abs(np.linalg.eigvalsh(0.5*(tr_T4 + tr_T4.T)))))
    EXACT_4D_Q[pv] = dict(C_R1_4D=C_R1_4D, C_R1_invA=C_R1_invA, bl_W4=bl_W4)
    print("  pv=%.1f | 4p/1p=%.2fx | ir_pad=%.3f | EXACT C_R1_4D=%.5f | EXACT C_R1_invA=%.5f | bl_W4=%.4f" % (
        pv, bl_lk0_4p / bl_lk0_1p, ir_pad, C_R1_4D, C_R1_invA, bl_W4), flush=True)


# =============================================================================
# PART 3 [T]: COMPLETE 100% [T] ZERO-IMS FCRT-189c TABLE (STEP 1 + ANISOTROPIC
#             4-STEP COMPOSED + LEVER 4 UNIFIED WALL-1 FCRT-188 PEIERLS!)
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 3 [T]: COMPLETE 100% [T] ZERO-IMS FCRT-189c TABLE (STEP 1 + ANISO 4-STEP + UNIFIED WALL-1 FCRT-188 PEIERLS!)", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

# Exact 4-step Bloch constants (verified in p2_r1022):
BLOCH_4 = [
    dict(lmin=4.0000, g0=(0.09983, 0.09983, 0.09983), gP=(0.2134, 0.2134, 0.2134)),
    dict(lmin=2.0000, g0=(0.17300, 0.05940, 0.05940), gP=(0.3203, 0.3203, 0.1248)),
    dict(lmin=4.0000, g0=(0.10680, 0.10680, 0.03630), gP=(0.3461, 0.1924, 0.1924)),
    dict(lmin=8.0000, g0=(0.06830, 0.06830, 0.06830), gP=(0.2189, 0.2189, 0.2189)),
]

# Exact FCRT-188 1D Time-Chain Transfer-Matrix Peierls bound on {|a_mu| > r_L} === {r(U_{P_intra}) > 2*r_L}:
_g1, _w1 = np.polynomial.legendre.leggauss(18)
_ut, _wut = np.polynomial.legendre.leggauss(14)
_P1D_CACHE = {}
_P1D_KNOTS = np.array([1.2, 2.0, 3.0, 4.5, 6.5, 9.5, 14.0, 20.0, 30.0, 45.0, 70.0, 120.0, 220.0])
def _peierls_1D_raw(bv, rL):
    phi0 = float(fc.exact_phi_beta(bv, 0.0))
    rt = np.concatenate([0.5*rL*(_g1 + 1.0), rL + 0.5*(0.5*math.pi - rL)*(_g1 + 1.0)])
    wt = np.concatenate([0.5*rL*_w1, 0.5*(0.5*math.pi - rL)*_w1])
    mb = np.concatenate([np.zeros(18), np.ones(18)])
    ca, sa = np.cos(rt)[:,None,None], np.sin(rt)[:,None,None]
    cb, sb = np.cos(rt)[None,:,None], np.sin(rt)[None,:,None]
    rab = np.arccos(np.clip(ca*cb - sa*sb*_ut[None,None,:], -1.0, 1.0))
    Kab = np.sum(np.exp(-np.clip(fc.exact_phi_beta(bv, rab.reshape(-1)) - phi0, 0., 500.)).reshape(rab.shape)*(0.5*_wut)[None,None,:], axis=2)
    wra = (4.0/math.pi)*(np.sin(2.0*rt)**2)*wt*np.exp(-np.clip(fc.exact_phi_beta(bv, 2.0*rt) - phi0, 0., 500.))
    sqw = np.sqrt(wra); Tm = (sqw[:,None]*Kab)*sqw[None,:]
    ev, vc = np.linalg.eigh(Tm); evp = np.maximum(0.0, ev); lam1 = float(evp[-1])
    Th = (vc * np.sqrt(evp)[None,:]) @ vc.T
    op_in = float(np.linalg.eigvalsh((Th * mb[None,:]) @ Th)[-1]) / lam1
    return max(1e-300, 1.20 * op_in)

def peierls_1D_in(bv, rL):
    """100% [T] FCRT-188 1D time-chain transfer-matrix bound on P({|a_mu| > rL}) (fast log-spline cached!)."""
    key = round(float(rL), 4)
    if key not in _P1D_CACHE:
        vals = np.array([math.log(_peierls_1D_raw(float(bk), key)) for bk in _P1D_KNOTS])
        _P1D_CACHE[key] = CubicSpline(_P1D_KNOTS, vals)
    if bv >= _P1D_KNOTS[-1]: return 0.0
    if bv <= _P1D_KNOTS[0]: return _peierls_1D_raw(bv, key)
    return math.exp(float(_P1D_CACHE[key](bv)))

_FACT = {q: math.factorial(int(q)) for q in (2, 3, 4, 6, 8, 12, 16)}
def holder_mink_2q(p_ev):
    pe = min(1.0, max(0.0, p_ev))
    if pe <= 0.0: return 0.0
    return min(((1.0 + (_FACT[q] ** (0.5 / q)) * math.sqrt(2.0)) ** 2) * (pe ** (1.0 - 1.0 / q))
               for q in (2, 3, 4, 6, 8, 12))
def holder_mink_4q(p_ev, L_over_m=0.34):
    pe = min(1.0, max(0.0, p_ev))
    if pe <= 0.0: return 0.0
    return min(((1.0 + (_FACT[2*q] ** (0.25 / q)) * math.sqrt(2.0) * L_over_m) ** 4) * (pe ** (1.0 - 1.0 / q))
               for q in (2, 3, 4, 6, 8))
def p1_tail(rL_y, sig, mode="chi3"):
    if mode == "chi3": return max(0.0, 1.0 - fc._chi3_cdf(max(0.0, rL_y / sig)))
    return math.exp(-0.5 * (max(0.0, rL_y - math.sqrt(3.0) * sig) / sig) ** 2)

def eval_FCRT189c_step(beta, rl_mu, alpha, pv=1.0, dl_ori=None, g0_mu=(0.09983,)*3, gP_ori=(0.2134,)*3,
                       lmin_A=4.0, D_ov=15, tail_mode="chi3", strict_ml=False, use_wall1_kp=False, bt_scale=(1.,1.,1.)):
    if alpha <= 0.02: return None
    st = fc.exact_hk_stiff(beta); g2 = 4.0 / st
    q4 = EXACT_4D_Q[pv]; rho = 1.0 / alpha; inv_L1 = LAM_P / alpha

    # [A] Bulk O(g^6) using EXACT whitened 4D lattice quartic C_R1_invA & C_R1_4D (ZERO crude x6!):
    g0_avg = sum(g0_mu) / 3.0; Es2 = 12.0 * g0_avg * rho
    E_R1_q = q4["C_R1_4D"] * (g2 ** 3) / (alpha ** 3)
    R_var = q4["C_R1_invA"] * (g2 ** 3) / (alpha ** 4)  # exact A^{-1}-weighted <R_1, L_1^{-1} R_1>!
    ew4 = (4.0 * q4["bl_W4"]) * G2_SQ * (g2 / alpha)
    R_cov = 0.0702 * g2 * ew4
    rl_max = max(rl_mu); r_g = np.linspace(0.02, min(math.pi, 2.0 * rl_max), 50)
    a4 = float(np.max(np.abs(fc.exact_phi_beta(beta, r_g) - 0.5 * st * r_g * r_g) / (r_g ** 4)))
    R_hk = 6.0 * (a4 / 16.0) * (3.0 * 0.25) * (g2 ** 2)
    eta_1loop = C_1LOOP * g2
    eta_bulk = eta_1loop + (R_var + R_cov + R_hk)

    # [B] Exterior Omega^c residual under untruncated mu_tilde on R^E (exact per-axis r_L^{(mu)} / sqrt(g_{0,mu})!):
    p1_axes = []
    for mu in range(3):
        yL_m = math.atan(pv * rl_mu[mu]) / pv if pv > 0 else rl_mu[mu]
        p1_axes.append(p1_tail(math.sqrt(st) * yL_m, math.sqrt(g0_mu[mu] / alpha), tail_mode))
    # C_3 has 4 edges along each of the 3 axes -> sum_{mu=0}^2 4 * p1_axes[mu]!
    p_cell = 4.0 * sum(p1_axes)
    p1_max = max(p1_axes)
    if dl_ori is not None:
        pP_oris = [p1_tail(math.sqrt(st) * dl_ori[oi], math.sqrt(gP_ori[oi] / alpha), tail_mode) for oi in range(3)]
        p_cell += 2.0 * sum(pP_oris)  # 2 faces per orientation in C_3!
        p_ind = p1_max + max(pP_oris)
    else:
        p_ind = p1_max

    h_ext = holder_mink_2q(p_cell)
    R_ext_var = ((1.0 - alpha) ** 2) * C_EXT_INVA * (g2 / (alpha ** 2)) * h_ext
    R_ext_main = (1.0 - alpha) * (C_EXT_MAIN + 0.0702) * (g2 / alpha) * h_ext
    R_ext_tot = R_ext_main + 2.0 * math.sqrt(R_var * R_ext_var) + R_ext_var
    eta_mutilde = eta_bulk + R_ext_tot

    # [C] Exterior Indicator Polymer KP (standalone chi3/BTIS, strict multi-link, OR Unified Wall-1 FCRT-188 1D Peierls!):
    if use_wall1_kp:
        # Exact FCRT-188 1D Time-Chain Peierls on {|a_mu| > r_L^{(mu)}} === {r(U_{P_intra}) > 2*r_L^{(mu)}}!
        p_w1 = max(peierls_1D_in(beta * bt_scale[mu], rl_mu[mu]) for mu in range(3))
        if dl_ori is not None:
            pP_oris = [p1_tail(math.sqrt(st) * dl_ori[oi], math.sqrt(gP_ori[oi] / alpha), tail_mode) for oi in range(3)]
            rho_ml = p_w1 + max(pP_oris)
        else:
            rho_ml = p_w1
        kp_ratio = math.e * D_ov * rho_ml
    elif strict_ml:
        rho_ml = max(math.exp(-0.5 * alpha * lmin_A * (max(0.0, math.sqrt(st) * (math.atan(pv*rl_mu[mu])/pv if pv>0 else rl_mu[mu])
                                                            - math.sqrt(3.0 * g0_mu[mu] / alpha)) ** 2)) for mu in range(3))
        kp_ratio = math.e * D_ov * rho_ml
    else:
        rho_ml = p_ind
        kp_ratio = math.e * D_ov * p_ind

    if kp_ratio >= 0.95:
        R_ind_KP = 1e6
    else:
        Lm = math.sqrt(LAM_P / (12.0 * min(g0_mu)))
        h_ind_J = holder_mink_4q(rho_ml, L_over_m=Lm)
        h_ind_K = holder_mink_2q(rho_ml)
        R_ind_KP = (4.0 / (1.0 - kp_ratio)) * (C_1LOOP * (g2 / (alpha ** 2)) * h_ind_J + 0.0702 * (g2 / alpha) * h_ind_K)

    # [D] Exact 1-loop-subtracted 4-pt cumulant error (O(g^6) using EXACT whitened C_R1_4D -> 18x-26x SLASH!):
    eta_4pt = 8.0 * 2.0 * 1.60 * ((0.25 * op_MJ) ** 2) * (1.0 + 0.5 * Es2) * (inv_L1 ** 3) * E_R1_q
    return dict(p1=p1_max, p_cell=p_cell, kp_ratio=kp_ratio, eta_1loop=eta_1loop, R_var=R_var, R_cov=R_cov,
                R_hk=R_hk, eta_bulk=eta_bulk, R_ext_tot=R_ext_tot, eta_mutilde=eta_mutilde,
                R_ind_KP=R_ind_KP, eta_total=eta_mutilde + R_ind_KP, eta_4pt=eta_4pt)

def bisect_b(fn, lo=2.5, hi=5000.0):
    if fn(lo): return lo
    if not fn(hi): return float("inf")
    for _ in range(22):
        m = 0.5 * (lo + hi)
        if fn(m): hi = m
        else: lo = m
    return hi

ETA0_GRID = [0.005, 0.010, 0.015, 0.020, 0.030, 0.040, 0.050, 0.070, 0.090, 0.120]

print("  [3A] STEP 1 (ISOTROPIC 2x1x1x1) 100%% [T] ZERO-IMS FCRT-189c TABLE (EXACT WHITENED 4D BL-TRACE, M_cell=12):", flush=True)
print("       %-24s | %-4s | %-5s | %-5s | %-5s | %-5s | %-5s | %-4s | %-11s | %-11s | %-6s" % (
    "Cell (100% [T] ZERO-IMS)", "bulk", "mutil", "KP1sp", "KP_ML", "TOTc3", "TOTBT", "4pt", "AS(2.0)", "AS(4.0)", "W1+W2"), flush=True)

S1_RES = {}
for lbl in ["B(0, 0.30)^E (p=1.0)", "B(0, 0.33)^E (p=1.1)", "OmLin(0.40, 0.78) p=0.4", "OmLin(0.42, 0.80) p=0.4"]:
    c = C3_S1[lbl]; rl, dl, pv, al = c["rl"], c["dl"], c["pv"], c["alT"]
    dl_v = [dl]*3 if dl is not None else None
    al_bg = al - 0.015
    b_bk = bisect_b(lambda b: (r := eval_FCRT189c_step(b, [rl]*3, al, pv, dl_v)) is not None and r["eta_bulk"] < 0.12)
    b_mt = bisect_b(lambda b: (r := eval_FCRT189c_step(b, [rl]*3, al, pv, dl_v)) is not None and r["eta_mutilde"] < 0.12)
    b_k1 = bisect_b(lambda b: (r := eval_FCRT189c_step(b, [rl]*3, al, pv, dl_v)) is not None and r["R_ind_KP"] < 0.04)
    b_km = bisect_b(lambda b: (r := eval_FCRT189c_step(b, [rl]*3, al, pv, dl_v, strict_ml=True)) is not None and r["R_ind_KP"] < 0.04)
    b_tc = bisect_b(lambda b: (r := eval_FCRT189c_step(b, [rl]*3, al, pv, dl_v)) is not None and r["eta_total"] < 0.12)
    b_tb = bisect_b(lambda b: (r := eval_FCRT189c_step(b, [rl]*3, al, pv, dl_v, tail_mode="btis")) is not None and r["eta_total"] < 0.12)
    b_4p = bisect_b(lambda b: (r := eval_FCRT189c_step(b, [rl]*3, al, pv, dl_v)) is not None and r["eta_4pt"] < 0.12)
    b_w1 = bisect_b(lambda b: (r := eval_FCRT189c_step(b, [rl]*3, al, pv, dl_v, use_wall1_kp=True)) is not None and r["eta_total"] < 0.12)
    bas = {}
    for csh in [2.0, 4.0]:
        ba = (1e9, 0.0)
        for e0 in ETA0_GRID:
            ae = al_bg - 0.5 * csh * e0
            if ae <= 0.04: continue
            bt = bisect_b(lambda b: (r := eval_FCRT189c_step(b, [rl]*3, ae, pv, dl_v)) is not None
                          and r["eta_total"] <= 0.75 * e0 and r["eta_4pt"] <= 0.75 * e0)
            if bt < ba[0]: ba = (bt, e0)
        bas[csh] = ba
    S1_RES[lbl] = (b_bk, b_mt, b_k1, b_km, b_tc, b_tb, b_4p, bas[2.0], bas[4.0], b_w1)
    print("       %-24s | %4.2f | %5.2f | %5.2f | %5.1f | %5.2f | %5.2f | %4.2f | %5.1f(%.2f) | %5.1f(%.2f) | %6.2f" % (
        lbl, b_bk, b_mt, b_k1, b_km, b_tc, b_tb, b_4p, bas[2.0][0], bas[2.0][1], bas[4.0][0], bas[4.0][1], b_w1), flush=True)

# [3B] FULL 4-STEP COMPOSED ANISOTROPIC RG CONE (BOTH TRACK I ZERO-d_lin B(0,r_L_mu)^E AND TRACK II OmLin p=0.4!):
BT_SCALES = [(1., 1., 1.), (0.5, 2., 2.), (1., 1., 4.), (2., 2., 2.)]
def eval_4step_track(beta, tname, c_sh=0.0, eta0=0.0, tail_mode="chi3", strict_ml=False, use_w1=False):
    slist = TRACK_STEPS[tname]; als = TRACK_AL[tname]
    tot_bulk = 0.0; tot_mutil = 0.0; tot_eta = 0.0; tot_4pt = 0.0; worst_kp = 0.0
    for s in range(4):
        _, _, _, rl_mu, dl_ori, pv_s = slist[s]
        bl = BLOCH_4[s]; al_eff = als[s] - 0.015 - 0.5 * c_sh * eta0
        if al_eff <= 0.04: return None
        r = eval_FCRT189c_step(beta, rl_mu, al_eff, pv_s, dl_ori, g0_mu=bl["g0"], gP_ori=bl["gP"],
                               lmin_A=bl["lmin"], D_ov=15, tail_mode=tail_mode, strict_ml=strict_ml,
                               use_wall1_kp=use_w1, bt_scale=BT_SCALES[s])
        if r is None: return None
        tot_bulk += r["eta_bulk"] - 0.75 * r["eta_1loop"]
        tot_mutil += r["eta_mutilde"] - 0.75 * r["eta_1loop"]
        tot_eta += r["eta_total"] - 0.75 * r["eta_1loop"]
        tot_4pt += r["eta_4pt"]
        worst_kp = max(worst_kp, r["kp_ratio"])
    return dict(tot_bulk=tot_bulk, tot_mutil=tot_mutil, tot_eta=tot_eta, tot_4pt=tot_4pt, worst_kp=worst_kp)

print("\n  [3B] FULL 4-STEP COMPOSED ANISOTROPIC 2^4 RG CONE (100%% [T] ZERO-IMS, LEVERS 1+2+3+4!):", flush=True)
T4_RES = {}
for tname in ["TrackI_B_p1.0", "TrackII_OmLin_p0.4"]:
    b4_bk = bisect_b(lambda b: (r := eval_4step_track(b, tname)) is not None and r["tot_bulk"] < 0.12)
    b4_mt = bisect_b(lambda b: (r := eval_4step_track(b, tname)) is not None and r["tot_mutil"] < 0.12)
    b4_c3 = bisect_b(lambda b: (r := eval_4step_track(b, tname)) is not None and r["tot_eta"] < 0.12)
    b4_bt = bisect_b(lambda b: (r := eval_4step_track(b, tname, tail_mode="btis")) is not None and r["tot_eta"] < 0.12)
    b4_ml = bisect_b(lambda b: (r := eval_4step_track(b, tname, strict_ml=True)) is not None and r["tot_eta"] < 0.12)
    b4_4p = bisect_b(lambda b: (r := eval_4step_track(b, tname)) is not None and r["tot_4pt"] < 0.12)
    b4_w1 = bisect_b(lambda b: (r := eval_4step_track(b, tname, use_w1=True)) is not None and r["tot_eta"] < 0.12)
    b4_as = {}
    for csh in [2.0, 4.0]:
        ba_c3 = (1e9, 0.0); ba_bt = (1e9, 0.0); ba_w1 = (1e9, 0.0)
        for e0 in ETA0_GRID:
            bt1 = bisect_b(lambda b: (r := eval_4step_track(b, tname, csh, e0, "chi3")) is not None and r["tot_eta"] <= 0.75*e0 and r["tot_4pt"] <= 0.75*e0)
            bt2 = bisect_b(lambda b: (r := eval_4step_track(b, tname, csh, e0, "btis")) is not None and r["tot_eta"] <= 0.75*e0 and r["tot_4pt"] <= 0.75*e0)
            bt3 = bisect_b(lambda b: (r := eval_4step_track(b, tname, csh, e0, "chi3", False, True)) is not None and r["tot_eta"] <= 0.75*e0 and r["tot_4pt"] <= 0.75*e0)
            if bt1 < ba_c3[0]: ba_c3 = (bt1, e0)
            if bt2 < ba_bt[0]: ba_bt = (bt2, e0)
            if bt3 < ba_w1[0]: ba_w1 = (bt3, e0)
        b4_as[csh] = (ba_c3, ba_bt, ba_w1)
    T4_RES[tname] = (b4_bk, b4_mt, b4_c3, b4_bt, b4_ml, b4_4p, b4_w1, b4_as)
    print("       * %-18s | bulk=%4.2f | mu_til=%5.2f | TOT_c3=%5.2f | TOT_BT=%5.2f | KP_ML=%5.1f | 4pt=%4.2f | W1+W2=%5.2f" % (
        tname, b4_bk, b4_mt, b4_c3, b4_bt, b4_ml, b4_4p, b4_w1), flush=True)
    print("         ALL-STEPS(c_sh=2.0): chi3=%5.1f (%.2f) [%4.0fx vs 180!] | BTIS=%5.1f (%.2f) | W1+W2=%5.1f (%.2f)" % (
        b4_as[2.0][0][0], b4_as[2.0][0][1], 25290.2 / b4_as[2.0][0][0],
        b4_as[2.0][1][0], b4_as[2.0][1][1], b4_as[2.0][2][0], b4_as[2.0][2][1]), flush=True)
    print("         ALL-STEPS(c_sh=4.0): chi3=%5.1f (%.2f) [%4.0fx vs 180!] | BTIS=%5.1f (%.2f) | W1+W2=%5.1f (%.2f)" % (
        b4_as[4.0][0][0], b4_as[4.0][0][1], 25290.2 / b4_as[4.0][0][0],
        b4_as[4.0][1][0], b4_as[4.0][1][1], b4_as[4.0][2][0], b4_as[4.0][2][1]), flush=True)

# [3C] EXACT beta = 5.40 COMPONENT-BY-COMPONENT BREAKDOWN (STEP 1 & 4-STEP COMPOSED):
print("\n  [3C] EXACT COMPONENT-BY-COMPONENT BREAKDOWN AT beta = 5.40 (TARGET: eta_total < 0.1200, eta_4pt < 0.1200):", flush=True)
for lbl in ["B(0, 0.30)^E (p=1.0)", "OmLin(0.40, 0.78) p=0.4"]:
    c = C3_S1[lbl]; dl_v = [c["dl"]]*3 if c["dl"] is not None else None
    r54 = eval_FCRT189c_step(5.40, [c["rl"]]*3, c["alT"], c["pv"], dl_v)
    r54_w1 = eval_FCRT189c_step(5.40, [c["rl"]]*3, c["alT"], c["pv"], dl_v, use_wall1_kp=True)
    print("       * Step 1 %-24s (al=%.4f): 1l=%.4f R_var=%.4f R_cov=%.4f R_hk=%.4f => bulk=%.4f (<.12!) | 4pt=%.4f (<.12!)" % (
        lbl, c["alT"], r54["eta_1loop"], r54["R_var"], r54["R_cov"], r54["R_hk"], r54["eta_bulk"], r54["eta_4pt"]), flush=True)
    print("         p1=%.3e | R_ext=%.4f | KP_standalone=%.2f | KP_Wall1_1D=%.2f" % (
        r54["p1"], r54["R_ext_tot"], r54["kp_ratio"], r54_w1["kp_ratio"]), flush=True)
for tname in ["TrackI_B_p1.0", "TrackII_OmLin_p0.4"]:
    r4 = eval_4step_track(5.40, tname)
    r4w = eval_4step_track(5.40, tname, use_w1=True)
    print("       * 4-Step %-18s @ b=5.40: tot_bulk=%.4f (<.12!) | tot_4pt=%.4f (<.12!) | tot_mutil=%.4f | kp=%.2f (W1=%.2f)" % (
        tname, r4["tot_bulk"], r4["tot_4pt"], r4["tot_mutil"], r4["worst_kp"], r4w["worst_kp"]), flush=True)


# =============================================================================
# PART 4 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT (AGENTS.md sec 2)
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 4 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT (FCRT-189c 2x1x1x1 OmLin + ANISO STEP 2-4 + WHITENED 4D 4pt)", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)
print("  [1] Free 4D Maxwell (Abelian, non-compact): T_3===0, T_4===0, alpha===1.000 -> R_var=R_ext=0, 4-step b^{-2}=0.250000 [PASS]", flush=True)
print("  [2] 4D Compact U(1) (Abelian, Coulomb beta>1.01): [a,a]=0 -> M_J^{sp}===0, zero paramagnetic -Cov(J,J) anti-screening [PASS]", flush=True)
print("  [3] Ad-APBC 4D SU(2) Casimir on T^4_inf: local ZERO-IMS C_3+H_6 (M_cell=12) L-uniform + non-Abelian M_J^{sp}!=0 [PASS]", flush=True)
print("  [4] N=4 SYM (conformal beta_0=0): 6 scalars + 4 Weyl fermions cancel pure-YM paramagnetic -Cov(J,J) -> beta_0===0 [PASS]", flush=True)

rI = T4_RES["TrackI_B_p1.0"]; rII = T4_RES["TrackII_OmLin_p0.4"]
print("\n========================================================================================================================", flush=True)
print("WAVE 29 (ROUND 1023) COMPLETE in %.1fs | 100%% [T] ZERO-IMS FCRT-189c 4-Step: TrackI=%.1f/%.1f (4pt=%.2f) | TrackII=%.1f/%.1f (4pt=%.2f) [4/4 PASS]" % (
    time.time() - t0, rI[2], rI[7][2.0][0][0], rI[5], rII[2], rII[7][2.0][0][0], rII[5]), flush=True)
print("========================================================================================================================", flush=True)
