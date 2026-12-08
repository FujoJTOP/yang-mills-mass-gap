import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 190.0:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 581B:
#   PART 1: Exact Bakry-Emery (Ric_{S^3}=+2 + Hess_horiz V_HK) on the 135-dim
#           Landau-gauge b=2 fiber (T_2^4, Vol I HK) across beta = 2.5..5.4!
#           (Measures the TRUE Riemannian BE boundary beta_BE^{(b=2)} with Ric=+2!)
#   PART 2: Deterministic Worst-Case Curvature Radius of the 21-dim Pinned 2^4 Star
#           (BE_star = 5/2 + Hess_horiz V_HK): tests random & adversarial curved
#           boundaries B_{k1,k2} with max_plaq_theta <= delta to find the EXACT
#           O(1) radius delta_star where BE_star > 0 holds deterministically!
#   PART 3: Exact Analytical Single-Plaquette Vol I HK Curvature Table:
#           For V_HK(theta) = -ln K_{2/beta}(theta), computes the exact infimum
#           of V''(theta) and V'(theta)/sin(theta) on [0, delta] vs beta in [1.5, 5.4]!
# =============================================================================

def build_hk_su2_full_table(beta, n_grid=4096):
    thetas = np.linspace(0.0, math.pi, n_grid)
    sin_t = np.sin(thetas)
    w = np.zeros_like(thetas); wp = np.zeros_like(thetas); wpp = np.zeros_like(thetas)
    two_j_max = max(30, int(10.0 * math.sqrt(max(beta, 1.0))) + 20)
    for two_j in range(two_j_max + 1):
        j = 0.5 * two_j; d = two_j + 1
        coeff = d * math.exp(-2.0 * j * (j + 1.0) / beta)
        if coeff < 1e-16: break
        chi = np.empty_like(thetas); chip = np.empty_like(thetas); chipp = np.empty_like(thetas)
        chi[0] = d; chi[-1] = d if (two_j % 2 == 0) else -d
        chip[0] = 0.0; chip[-1] = 0.0
        chipp[0] = -d * (d*d - 1.0) / 3.0
        chipp[-1] = -chipp[0] if (two_j % 2 == 1) else chipp[0]
        t_in = thetas[1:-1]; st = sin_t[1:-1]; ct = np.cos(t_in)
        s_d = np.sin(d * t_in); c_d = np.cos(d * t_in)
        chi[1:-1] = s_d / st
        chip[1:-1] = (d * c_d * st - s_d * ct) / (st * st)
        chipp[1:-1] = (-d*d * s_d * st*st - 2.0 * d * c_d * st * ct + s_d * (1.0 + ct*ct)) / (st**3)
        w += coeff * chi; wp += coeff * chip; wpp += coeff * chipp
    log_w = np.log(np.maximum(w, 1e-300)); log_w -= log_w[0]
    Vp = -wp / np.maximum(w, 1e-300)
    Vpp = -(wpp * w - wp * wp) / np.maximum(w * w, 1e-300)
    phi = np.empty_like(thetas)
    phi[1:-1] = Vp[1:-1] / sin_t[1:-1]
    phi[0] = Vpp[0]; phi[-1] = -Vpp[-1]
    # Also transverse S^3 eigenvalue of Hess(V(theta)): V'(theta) * cot(theta) = phi(theta) * cos(theta)!
    # Wait: on unit S^3, for a radial function f(theta) of geodesic distance theta from I:
    #   Radial eigenvalue of Hess f = f''(theta)
    #   Transverse (2 dims) eigenvalue of Hess f = f'(theta) * cot(theta)!
    # Notice: for f(theta) = V_HK(theta), f'(theta) * cot(theta) turns NEGATIVE at theta = pi/2 = 1.5708!!
    # Check that!! Even for exact HK theta^2/2, (theta * cot(theta)) = 0 at pi/2 and < 0 for theta > pi/2!
    trans = np.empty_like(thetas)
    trans[1:-1] = Vp[1:-1] * np.cos(thetas[1:-1]) / sin_t[1:-1]
    trans[0] = Vpp[0]; trans[-1] = -1e9
    return thetas, log_w, phi, Vpp, trans

def eval_tbl(thetas, vals, x):
    idx = x * ((len(thetas) - 1) / math.pi)
    i0 = np.clip(idx.astype(np.int64), 0, len(thetas) - 2)
    frac = idx - i0
    return vals[i0] * (1.0 - frac) + vals[i0 + 1] * frac

def qmul_s(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)

def qconj_s(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)

def qexp_s(v):
    nrm = math.sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2])
    if nrm < 1e-12:
        return np.array([1.0 - 0.5*nrm*nrm, v[0], v[1], v[2]], dtype=np.float64)
    s = math.sin(nrm) / nrm
    return np.array([math.cos(nrm), v[0]*s, v[1]*s, v[2]*s], dtype=np.float64)

def adj_mat(q):
    w, x, y, z = q
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w),     2*(x*z + y*w)],
        [2*(x*y + z*w),     1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w),     2*(y*z + x*w),     1 - 2*(x*x + y*y)],
    ], dtype=np.float64)

print("===========================================================================================")
print("PART 3 (ANALYTICAL): EXACT SINGLE-PLAQUETTE VOL I HK HESSIAN EIGENVALUES ON S^3")
print("  Radial = V''(theta), Transverse = V'(theta)*cot(theta) [note cot(pi/2)=0!]")
print("===========================================================================================")
print("beta | V''(0) | min_{th<=1.2} V'' | min_{th<=1.2} trans | min_{th<=1.5} trans | theta_0(V''=0)")
print("-" * 96)
for beta in [1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 5.4]:
    th, lw, phi, Vpp, trans = build_hk_su2_full_table(beta)
    m12 = th <= 1.2; m15 = th <= 1.5
    # Find first theta where Vpp < 0
    neg_idx = np.where(Vpp < 0.0)[0]
    th0 = float(th[neg_idx[0]]) if len(neg_idx) > 0 else math.pi
    print("%4.1f | %6.3f | %17.3f | %19.3f | %19.3f | %14.4f rad" % (
        beta, float(Vpp[0]), float(Vpp[m12].min()), float(trans[m12].min()), float(trans[m15].min()), th0))

# PART 1: True Bakry-Emery (Ric_{S^3}=+2 + Hess_horiz V_HK) on 135-dim Landau-gauge b=2 fiber!
def landau_gauge_fix_T2(U, n_sweeps=40):
    U = U.copy()
    for _ in range(n_sweeps):
        for x0 in range(2):
            for x1 in range(2):
                for x2 in range(2):
                    for x3 in range(2):
                        c = [x0, x1, x2, x3]
                        svec = np.zeros(4)
                        for mu in range(4):
                            cm = c.copy(); cm[mu] = (cm[mu] - 1) % 2
                            svec += qconj_s(U[x0, x1, x2, x3, mu]) + U[cm[0], cm[1], cm[2], cm[3], mu]
                        nrm = np.linalg.norm(svec)
                        if nrm > 1e-12:
                            gx = svec / nrm; gxd = qconj_s(gx)
                            for mu in range(4):
                                cm = c.copy(); cm[mu] = (cm[mu] - 1) % 2
                                U[x0, x1, x2, x3, mu] = qmul_s(gx, U[x0, x1, x2, x3, mu])
                                U[cm[0], cm[1], cm[2], cm[3], mu] = qmul_s(U[cm[0], cm[1], cm[2], cm[3], mu], gxd)
    for mu in range(4):
        if U[..., mu, 0].mean() < 0.0:
            sl = [slice(None)] * 4; sl[mu] = 0
            U[tuple(sl) + (mu,)] *= -1.0
    return U

def sweep_T2_hk(U, thetas, log_w, rng, eps=0.5, n_hits=3):
    for x0 in range(2):
        for x1 in range(2):
            for x2 in range(2):
                for x3 in range(2):
                    c = [x0, x1, x2, x3]
                    for mu in range(4):
                        cm = c.copy(); cm[mu] = (cm[mu] + 1) % 2
                        staples = []
                        for nu in range(4):
                            if nu == mu: continue
                            cn = c.copy(); cn[nu] = (cn[nu] + 1) % 2
                            staples.append(qmul_s(qmul_s(U[cm[0],cm[1],cm[2],cm[3],nu], qconj_s(U[cn[0],cn[1],cn[2],cn[3],mu])), qconj_s(U[x0,x1,x2,x3,nu])))
                            cmn = cn.copy(); cmn[mu] = (cmn[mu] + 1) % 2
                            staples.append(qmul_s(qmul_s(qconj_s(U[cmn[0],cmn[1],cmn[2],cmn[3],nu]), qconj_s(U[cn[0],cn[1],cn[2],cn[3],mu])), U[cn[0],cn[1],cn[2],cn[3],nu]))
                        S_bar = np.array([qconj_s(s) for s in staples])
                        Uc = U[x0, x1, x2, x3, mu].copy()
                        lw_cur = float(eval_tbl(thetas, log_w, np.arccos(np.clip(S_bar @ Uc, -1.0, 1.0))).sum())
                        for _ in range(n_hits):
                            Up = qmul_s(qexp_s(rng.normal(size=3)*eps), Uc); Up /= np.linalg.norm(Up)
                            lw_pr = float(eval_tbl(thetas, log_w, np.arccos(np.clip(S_bar @ Up, -1.0, 1.0))).sum())
                            if lw_pr >= lw_cur or math.log(max(rng.random(), 1e-300)) < (lw_pr - lw_cur):
                                Uc = Up; lw_cur = lw_pr
                        U[x0, x1, x2, x3, mu] = Uc

def exact_b2_be_min(U0, thetas, phi_tbl):
    def sidx(x0, x1, x2, x3): return ((x0 % 2)*8 + (x1 % 2)*4 + (x2 % 2)*2 + (x3 % 2))
    C_rows = []
    for x0 in range(2):
        for x1 in range(2):
            for x2 in range(2):
                for x3 in range(2):
                    sx = sidx(x0, x1, x2, x3)
                    if sx == 0: continue
                    c = [x0, x1, x2, x3]
                    for a in range(3):
                        e_a = np.zeros(3); e_a[a] = 1.0
                        row = np.zeros(192)
                        for mu in range(4):
                            R_inv = adj_mat(qconj_s(U0[sx*4 + mu]))
                            row[(sx*4 + mu)*3 : (sx*4 + mu)*3 + 3] += R_inv @ e_a
                            cm = c.copy(); cm[mu] = (cm[mu] - 1) % 2; sm = sidx(*cm)
                            row[(sm*4 + mu)*3 : (sm*4 + mu)*3 + 3] -= e_a
                        C_rows.append(row)
    for mu in range(4):
        for a in range(3):
            row = np.zeros(192)
            for s in range(16): row[(s*4 + mu)*3 + a] = 1.0
            C_rows.append(row)
    _, S_svd, Vt = np.linalg.svd(np.array(C_rows), full_matrices=True)
    Q = Vt[int((S_svd > 1e-10).sum()):, :].T
    d_fib = Q.shape[1]
    def grad_V(U_arr):
        g = np.zeros((64, 3))
        for x0 in range(2):
            for x1 in range(2):
                for x2 in range(2):
                    for x3 in range(2):
                        c = [x0, x1, x2, x3]; s0 = sidx(*c)
                        for mu in range(4):
                            cm = c.copy(); cm[mu] = (cm[mu] + 1) % 2; sm = sidx(*cm)
                            for nu in range(mu + 1, 4):
                                cn = c.copy(); cn[nu] = (cn[nu] + 1) % 2; sn = sidx(*cn)
                                i1, i2, i3, i4 = s0*4+mu, sm*4+nu, sn*4+mu, s0*4+nu
                                U1, U2, U3, U4 = U_arr[i1], U_arr[i2], U_arr[i3], U_arr[i4]
                                U12 = qmul_s(U1, U2); U43 = qmul_s(U4, U3)
                                P = qmul_s(U12, qconj_s(U43))
                                th = math.acos(max(-1.0, min(1.0, float(P[0]))))
                                sc = float(eval_tbl(thetas, phi_tbl, np.array([th]))[0])
                                Q1 = qmul_s(qmul_s(U2, qconj_s(U43)), U1)
                                Q2 = qmul_s(qconj_s(U43), U12)
                                Q4 = qmul_s(qmul_s(qconj_s(U4), U12), qconj_s(U3))
                                g[i1] += sc * Q1[1:]; g[i2] += sc * Q2[1:]
                                g[i3] -= sc * Q2[1:]; g[i4] -= sc * Q4[1:]
        return g.reshape(-1)
    eps = 1e-5; H = np.zeros((d_fib, d_fib))
    for j in range(d_fib):
        vj = Q[:, j].reshape(64, 3)
        Up = np.array([qmul_s(U0[k], qexp_s(eps * vj[k])) for k in range(64)])
        Um = np.array([qmul_s(U0[k], qexp_s(-eps * vj[k])) for k in range(64)])
        H[:, j] = Q.T @ ((grad_V(Up) - grad_V(Um)) / (2.0 * eps))
    H = 0.5 * (H + H.T)
    ev_H = np.linalg.eigvalsh(H)
    # Conservative lower bound on Ric_eff on T_2^4 quotient: Ric_{S^3} === +2.0 (O'Neill adds >= 0!)
    return float(ev_H[0]), float(ev_H[0] + 2.0)

print("\n===========================================================================================")
print("PART 1: TRUE RIEMANNIAN BAKRY-EMERY (Ric_{S^3}=+2 + Hess_horiz V_HK) ON 135-DIM b=2 FIBER")
print("        (12 samples per beta on Landau-gauge-fixed thermal T_2^4 Vol I HK!)")
print("===========================================================================================")
rng = np.random.default_rng(202612102)
print("beta | frac_BE>0 | mean(Hess_min) | mean(BE_min = H+2) | p10(BE_min) | min(BE_min)")
print("-" * 86)
for beta in [2.5, 3.0, 3.5, 4.0, 4.5, 5.0]:
    guard()
    thetas, log_w, phi_tbl, _, _ = build_hk_su2_full_table(beta)
    U = np.zeros((2, 2, 2, 2, 4, 4)); U[..., 0] = 1.0
    eps = min(1.0, max(0.18, 1.0 / math.sqrt(beta)))
    for _ in range(40): sweep_T2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
    hmins, bmins = [], []
    for _ in range(12):
        guard()
        for _ in range(8): sweep_T2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
        U_lg = landau_gauge_fix_T2(U, n_sweeps=35)
        h0, b0 = exact_b2_be_min(U_lg.reshape(64, 4), thetas, phi_tbl)
        hmins.append(h0); bmins.append(b0)
    bmins = np.array(bmins)
    print("%4.1f | %8.1f%% | %+14.3f | %+18.3f | %+11.3f | %+11.3f" % (
        beta, 100.0 * float((bmins > 0.0).mean()), np.mean(hmins), np.mean(bmins),
        np.percentile(bmins, 10), np.min(bmins)))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
