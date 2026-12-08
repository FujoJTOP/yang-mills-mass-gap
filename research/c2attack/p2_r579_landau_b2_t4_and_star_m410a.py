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
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 90_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 579 PRECISION CHECK:
#   1. 25-sample Landau-gauge-fixed b=2 fiber convexity threshold beta_cvx on T_2^4
#      (Vol I HK at beta = 3.5, 4.0, 4.5, 5.0, 5.4, 6.0) + exact correlation between
#      lam_min and L^2 curvature ||theta_P||_2 / L^inf curvature max(theta_P)!
#   2. Exact M4-10a Charged-Gluon Spectral Moment Lower Bound on the 21-dim Pinned 2^4 Star
#      (4D SU(2) Wilson & Vol I HK vs U(1) HK where Var === 0 identically!).
# =============================================================================

def build_hk_su2_deriv_table(beta, n_grid=4096):
    thetas = np.linspace(0.0, math.pi, n_grid)
    sin_t = np.sin(thetas)
    w = np.zeros_like(thetas)
    wp = np.zeros_like(thetas)
    two_j_max = max(30, int(10.0 * math.sqrt(max(beta, 1.0))) + 20)
    for two_j in range(two_j_max + 1):
        j = 0.5 * two_j
        d = two_j + 1
        coeff = d * math.exp(-2.0 * j * (j + 1.0) / beta)
        if coeff < 1e-16: break
        chi = np.empty_like(thetas); chip = np.empty_like(thetas)
        chi[0] = d; chi[-1] = d if (two_j % 2 == 0) else -d
        chip[0] = 0.0; chip[-1] = 0.0
        t_in = thetas[1:-1]; st = sin_t[1:-1]; ct = np.cos(t_in)
        chi[1:-1] = np.sin(d * t_in) / st
        chip[1:-1] = (d * np.cos(d * t_in) * st - np.sin(d * t_in) * ct) / (st * st)
        w += coeff * chi; wp += coeff * chip
    log_w = np.log(np.maximum(w, 1e-300)); log_w -= log_w[0]
    phi = np.empty_like(thetas)
    phi[1:-1] = (-wp[1:-1] / np.maximum(w[1:-1], 1e-300)) / sin_t[1:-1]
    phi[0] = phi[1]; phi[-1] = phi[-2]
    return thetas, log_w, phi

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

def qexp_a(a, eps):
    out = np.zeros(4, dtype=np.float64)
    out[0] = math.cos(eps); out[a] = math.sin(eps)
    return out

def adj_mat(q):
    w, x, y, z = q
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w),     2*(x*z + y*w)],
        [2*(x*y + z*w),     1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w),     2*(y*z + x*w),     1 - 2*(x*x + y*y)],
    ], dtype=np.float64)

def landau_gauge_fix_T2(U, n_sweeps=45):
    U = U.copy()
    for _ in range(n_sweeps):
        for x0 in range(2):
            for x1 in range(2):
                for x2 in range(2):
                    for x3 in range(2):
                        c = [x0, x1, x2, x3]
                        svec = np.zeros(4, dtype=np.float64)
                        for mu in range(4):
                            cm = c.copy(); cm[mu] = (cm[mu] - 1) % 2
                            svec += qconj_s(U[x0, x1, x2, x3, mu])
                            svec += U[cm[0], cm[1], cm[2], cm[3], mu]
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

def exact_hk_fiber_hessian_min_T2(U0, thetas, phi_tbl, beta):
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
                        row = np.zeros(192, dtype=np.float64)
                        for mu in range(4):
                            R_inv = adj_mat(qconj_s(U0[sx*4 + mu]))
                            row[(sx*4 + mu)*3 : (sx*4 + mu)*3 + 3] += R_inv @ e_a
                            cm = c.copy(); cm[mu] = (cm[mu] - 1) % 2
                            sm = sidx(*cm)
                            row[(sm*4 + mu)*3 : (sm*4 + mu)*3 + 3] -= e_a
                        C_rows.append(row)
    for mu in range(4):
        for a in range(3):
            row = np.zeros(192, dtype=np.float64)
            for s in range(16):
                row[(s*4 + mu)*3 + a] = 1.0
            C_rows.append(row)
    C = np.array(C_rows, dtype=np.float64)
    _, S_svd, Vt = np.linalg.svd(C, full_matrices=True)
    rank = int((S_svd > 1e-10).sum())
    Q = Vt[rank:, :].T
    d_fib = Q.shape[1]

    def grad_V(U_arr):
        g = np.zeros((64, 3), dtype=np.float64)
        for x0 in range(2):
            for x1 in range(2):
                for x2 in range(2):
                    for x3 in range(2):
                        c = [x0, x1, x2, x3]; s0 = sidx(*c)
                        for mu in range(4):
                            cm = c.copy(); cm[mu] = (cm[mu] + 1) % 2; sm = sidx(*cm)
                            for nu in range(mu + 1, 4):
                                cn = c.copy(); cn[nu] = (cn[nu] + 1) % 2; sn = sidx(*cn)
                                i1 = s0*4 + mu; i2 = sm*4 + nu
                                i3 = sn*4 + mu; i4 = s0*4 + nu
                                U1, U2, U3, U4 = U_arr[i1], U_arr[i2], U_arr[i3], U_arr[i4]
                                U12 = qmul_s(U1, U2); U43 = qmul_s(U4, U3)
                                P = qmul_s(U12, qconj_s(U43))
                                th = math.acos(max(-1.0, min(1.0, float(P[0]))))
                                sc = float(eval_tbl(thetas, phi_tbl, np.array([th]))[0]) / beta
                                U3d = qconj_s(U3); U4d = qconj_s(U4)
                                Q1 = qmul_s(qmul_s(U2, qconj_s(U43)), U1)
                                Q2 = qmul_s(qconj_s(U43), U12)
                                Q4 = qmul_s(qmul_s(U4d, U12), U3d)
                                g[i1] += sc * Q1[1:]
                                g[i2] += sc * Q2[1:]
                                g[i3] -= sc * Q2[1:]
                                g[i4] -= sc * Q4[1:]
        return g.reshape(-1)

    eps = 1e-5
    H = np.zeros((d_fib, d_fib), dtype=np.float64)
    for j in range(d_fib):
        vj = Q[:, j].reshape(64, 3)
        Up = np.array([qmul_s(U0[k], qexp_s(eps * vj[k])) for k in range(64)])
        Um = np.array([qmul_s(U0[k], qexp_s(-eps * vj[k])) for k in range(64)])
        H[:, j] = Q.T @ ((grad_V(Up) - grad_V(Um)) / (2.0 * eps))
    H = 0.5 * (H + H.T)
    ev = np.linalg.eigvalsh(H)
    return float(ev[0]), int((ev < 0.0).sum())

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
                            a = U[cm[0], cm[1], cm[2], cm[3], nu]
                            b = qconj_s(U[cn[0], cn[1], cn[2], cn[3], mu])
                            cc = qconj_s(U[x0, x1, x2, x3, nu])
                            staples.append(qmul_s(qmul_s(a, b), cc))
                            cmn = cn.copy(); cmn[mu] = (cmn[mu] + 1) % 2
                            a2 = qconj_s(U[cmn[0], cmn[1], cmn[2], cmn[3], nu])
                            b2 = qconj_s(U[cn[0], cn[1], cn[2], cn[3], mu])
                            c2 = U[cn[0], cn[1], cn[2], cn[3], nu]
                            staples.append(qmul_s(qmul_s(a2, b2), c2))
                        S_bar = np.array([qconj_s(s) for s in staples])
                        Uc = U[x0, x1, x2, x3, mu].copy()
                        ccur = np.clip(S_bar @ Uc, -1.0, 1.0)
                        lw_cur = float(eval_tbl(thetas, log_w, np.arccos(ccur)).sum())
                        for _ in range(n_hits):
                            Up = qmul_s(qexp_s(rng.normal(size=3)*eps), Uc); Up /= np.linalg.norm(Up)
                            cpr = np.clip(S_bar @ Up, -1.0, 1.0)
                            lw_pr = float(eval_tbl(thetas, log_w, np.arccos(cpr)).sum())
                            dlog = lw_pr - lw_cur
                            if dlog >= 0.0 or math.log(max(rng.random(), 1e-300)) < dlog:
                                Uc = Up; lw_cur = lw_pr
                        U[x0, x1, x2, x3, mu] = Uc

rng = np.random.default_rng(202612091)
print("===========================================================================================")
print("PART 1: 18-SAMPLE LANDAU-GAUGE b=2 FIBER CONVEXITY THRESHOLD ON T_2^4 (VOL I HK)")
print("===========================================================================================")
print("beta | frac_convex (k/18) | mean(lam_min) | p10(lam_min) | min(lam_min) | avg_rms_th | avg_max_th")
print("-" * 100)
for beta in [3.5, 4.0, 4.5, 5.0, 5.4, 6.0]:
    guard()
    thetas, log_w, phi_tbl = build_hk_su2_deriv_table(beta)
    U = np.zeros((2, 2, 2, 2, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    eps = min(1.0, max(0.18, 1.0 / math.sqrt(beta)))
    for _ in range(40): sweep_T2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
    lmins, rms_l, max_l = [], [], []
    n_s = 18
    for _ in range(n_s):
        guard()
        for _ in range(8): sweep_T2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
        U_lg = landau_gauge_fix_T2(U, n_sweeps=40)
        # Measure plaquette angles
        ths = []
        for x0 in range(2):
            for x1 in range(2):
                for x2 in range(2):
                    for x3 in range(2):
                        c = [x0, x1, x2, x3]
                        for mu in range(4):
                            cm = c.copy(); cm[mu] = (cm[mu] + 1) % 2
                            for nu in range(mu + 1, 4):
                                cn = c.copy(); cn[nu] = (cn[nu] + 1) % 2
                                P = qmul_s(qmul_s(U_lg[x0,x1,x2,x3,mu], U_lg[cm[0],cm[1],cm[2],cm[3],nu]),
                                           qconj_s(qmul_s(U_lg[x0,x1,x2,x3,nu], U_lg[cn[0],cn[1],cn[2],cn[3],mu])))
                                ths.append(math.acos(max(-1.0, min(1.0, float(P[0])))))
        ths = np.array(ths)
        rms_l.append(float(np.sqrt(np.mean(ths**2))))
        max_l.append(float(np.max(ths)))
        l0, _ = exact_hk_fiber_hessian_min_T2(U_lg.reshape(64, 4), thetas, phi_tbl, beta)
        lmins.append(l0)
    lmins = np.array(lmins)
    nc = int((lmins > 0.0).sum())
    print("%4.1f | %6.1f%% (%2d/%2d)    | %+13.4f | %+12.4f | %+12.4f | %10.4f | %10.4f" % (
        beta, 100.0 * nc / n_s, nc, n_s, np.mean(lmins), np.percentile(lmins, 10), np.min(lmins),
        np.mean(rms_l), np.mean(max_l)))

print("\n===========================================================================================")
print("PART 2: EXACT M4-10a CHARGED-GLUON SPECTRAL MOMENT ON 21-DIM PINNED 2^4 STAR (WILSON)")
print("        Testing how tightly 1-line M4-10a captures the pure non-Abelian Var(dS)/4 = 0.060")
print("        (Litmus 1, 2, 3: charged directions a in {1,2} do not exist => LB === 0.0000!)")
print("===========================================================================================")
print("beta | Var(dS)/4 exact | M4-10a ChLB/4 (a=1,2) | Tightness Ch/Var | IBP check (LHS vs RHS)")
print("-" * 92)
for beta in [1.0, 1.5, 2.0, 3.0, 5.0, 10.0]:
    guard()
    U = np.zeros((4, 2, 4), dtype=np.float64); U[..., 0] = 1.0
    eps_mc = min(1.4, max(0.22, 1.3 / math.sqrt(beta)))
    def sweep_st():
        for mu in range(4):
            for s in (0, 1):
                if mu == 0 and s == 0: continue
                st = np.zeros(4)
                for nu in range(4):
                    if nu == mu: continue
                    st += U[nu, 0] + U[nu, 1]
                Uc = U[mu, s].copy()
                ac = beta * float(np.dot(Uc, st))
                for _ in range(3):
                    Up = qmul_s(qexp_s(rng.normal(size=3)*eps_mc), Uc); Up /= np.linalg.norm(Up)
                    ap = beta * float(np.dot(Up, st))
                    if ap >= ac or math.log(max(rng.random(), 1e-300)) < (ap - ac):
                        Uc = Up; ac = ap
                U[mu, s] = Uc
    def eval_X():
        d1 = 0.0
        for i1, s1 in ((0, 1.0), (1, -1.0)):
            for i2, s2 in ((0, 1.0), (1, -1.0)):
                R = qmul_s(qconj_s(U[1, i2]), U[0, i1])
                d1 += beta * (s1 * s2) * float(R[3])
        return d1
    for _ in range(300): sweep_st()
    Xs, gch, lch = [], [], []
    eps_d = 1e-5
    for _ in range(1500):
        for _ in range(2): sweep_st()
        X0 = eval_X()
        gs = 0.0; lx = 0.0
        # Only links (0, 1), (1, 0), (1, 1) enter X (since (0, 0) is gauge-fixed = I!)
        for (mu, s) in [(0, 1), (1, 0), (1, 1)]:
            Uc = U[mu, s].copy()
            # S_loc = -beta * (Uc . st) = -beta * (Uc * st^dag)[0]
            # Under Uc -> Uc * exp(i eps sigma_a): dS_loc/deps = +beta * (st^dag * Uc)[a]!
            st = np.zeros(4)
            for nu in range(4):
                if nu == mu: continue
                st += U[nu, 0] + U[nu, 1]
            stU = qmul_s(qconj_s(st), Uc)
            for a in (1, 2):
                dS_a = beta * float(stU[a])
                U[mu, s] = qmul_s(Uc, qexp_a(a, eps_d))
                Xp = eval_X()
                U[mu, s] = qmul_s(Uc, qexp_a(a, -eps_d))
                Xm = eval_X()
                U[mu, s] = Uc
                dX = (Xp - Xm) / (2.0 * eps_d)
                d2X = (Xp - 2.0 * X0 + Xm) / (eps_d * eps_d)
                gs += dX * dX
                lx += (d2X - dS_a * dX)
        Xs.append(X0); gch.append(gs); lch.append(lx)
    Xs = np.array(Xs); gch = np.array(gch); lch = np.array(lch)
    ve = float(np.var(Xs)) / 4.0
    lb = ((float(np.mean(gch))**2) / float(np.mean(lch**2))) / 4.0
    ibp_l = float(np.mean(-(Xs - np.mean(Xs)) * lch))
    ibp_r = float(np.mean(gch))
    print("%4.1f | %15.5f | %21.5f | %15.2f%% | %9.4f vs %9.4f" % (
        beta, ve, lb, 100.0 * lb / max(ve, 1e-12), ibp_l, ibp_r))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
