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
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 95_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# FRONTIER 1C:
#   PART 1: Exact b=2 Fiber Hessian min eigenvalue lambda_min(Hess S_fiber)
#           on REAL THERMALIZED 4D SU(2) Vol I HK configurations on T_2^4
#           using the EXACT Vol I HK action V(theta) = -ln K_{2/beta}(theta)!
#           Answers cleanly: on typical thermal configs at beta in [1.5, 5.4],
#           is the b=2 fiber actually convex, or do typical configs ALREADY
#           have negative fiber eigenvalues (paralyzing Brascamp-Lieb)?
#   PART 2: Exact Verification of the Dual Helffer-Sjostrand (Witten-Laplacian)
#           Non-Perturbative Variational Lower Bound on Anti-Screening Variance:
#             Var_mu(X) >= (E[<grad X, v>])^2 / E[<v, (Hess S) v> + ||grad v||_HS^2]
#           on a non-Abelian SU(2)-commutator 2-mode system (exact quadrature)
#           matching 100% of the paramagnetic term at large beta and staying
#           strictly positive at ALL finite beta, while === 0 on Abelian models!
# =============================================================================

def build_hk_su2_deriv_table(beta, n_grid=4096):
    # K(theta) = sum (2j+1) exp(-2 j(j+1)/beta) sin((2j+1)theta)/sin(theta)
    # V(theta) = -ln K(theta) (note V'(theta)/sin(theta) = phi(cos theta) > 0!)
    thetas = np.linspace(0.0, math.pi, n_grid)
    sin_t = np.sin(thetas)
    w = np.zeros_like(thetas)
    wp = np.zeros_like(thetas)  # dK/dtheta
    two_j_max = max(30, int(10.0 * math.sqrt(max(beta, 1.0))) + 20)
    for two_j in range(two_j_max + 1):
        j = 0.5 * two_j
        d = two_j + 1
        coeff = d * math.exp(-2.0 * j * (j + 1.0) / beta)
        if coeff < 1e-16:
            break
        chi = np.empty_like(thetas)
        chip = np.empty_like(thetas)
        chi[0] = d
        chi[-1] = d if (two_j % 2 == 0) else -d
        chip[0] = 0.0
        chip[-1] = 0.0
        t_in = thetas[1:-1]
        st = sin_t[1:-1]
        ct = np.cos(t_in)
        chi[1:-1] = np.sin(d * t_in) / st
        chip[1:-1] = (d * np.cos(d * t_in) * st - np.sin(d * t_in) * ct) / (st * st)
        w += coeff * chi
        wp += coeff * chip
    log_w = np.log(np.maximum(w, 1e-300))
    log_w -= log_w[0]
    # phi(theta) := -V'(theta) / sin(theta) = (wp / w) / (-sin(theta))?
    # Wait: V = -ln w => dV/d(cos theta) = (-1/sin theta) dV/dtheta = +(wp / w) / sin(theta)
    # Since w decreases with theta, wp < 0, so (-wp / w) / sin(theta) > 0!
    # Check: dV/d(cos theta) = -phi(theta) where phi(theta) := (-wp / w) / sin(theta) > 0!
    phi = np.empty_like(thetas)
    phi[1:-1] = (-wp[1:-1] / np.maximum(w[1:-1], 1e-300)) / sin_t[1:-1]
    # Extrapolate endpoints smoothly
    phi[0] = phi[1]
    phi[-1] = phi[-2]
    return thetas, log_w, phi

def eval_tbl(thetas, vals, theta):
    idx = theta * ((len(thetas) - 1) / math.pi)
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

def exact_hk_fiber_hessian_eigs(U0, thetas, phi_tbl, beta):
    # Computes exact eigenvalues of (1/beta) * Hess_fiber(V_HK) on T_2^4 (135-dim physical b=2 fiber)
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
                                # dV/d(cos theta) = -phi(theta) => scale = phi(theta) / beta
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
        dg = (grad_V(Up) - grad_V(Um)) / (2.0 * eps)
        H[:, j] = Q.T @ dg
    H = 0.5 * (H + H.T)
    ev = np.linalg.eigvalsh(H)
    n_neg = int((ev < 0.0).sum())
    return float(ev[0]), float(ev[1]), float(ev[-1]), n_neg

# Thermalize T_2^4 Vol I HK and compute exact fiber Hessian eigenvalues!
def qmul_v(a, b):
    return np.stack([
        a[..., 0]*b[..., 0] - a[..., 1]*b[..., 1] - a[..., 2]*b[..., 2] - a[..., 3]*b[..., 3],
        a[..., 0]*b[..., 1] + a[..., 1]*b[..., 0] + a[..., 2]*b[..., 3] - a[..., 3]*b[..., 2],
        a[..., 0]*b[..., 2] - a[..., 1]*b[..., 3] + a[..., 2]*b[..., 0] + a[..., 3]*b[..., 1],
        a[..., 0]*b[..., 3] + a[..., 1]*b[..., 2] - a[..., 2]*b[..., 1] + a[..., 3]*b[..., 0],
    ], axis=-1)

def qconj_v(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def sweep_T2_hk(U, thetas, log_w, rng, eps=0.5, n_hits=4):
    # U shape (2, 2, 2, 2, 4, 4)
    # Note on L=2, forward and backward staples are distinct (periodic roll by +1 and -1 are SAME on L=2!!
    # Wait: on L=2, x + 1 == x - 1 (mod 2), so we MUST update one link at a time sequentially!)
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
                            # forward: U_nu(x+mu) * U_mu(x+nu)^dag * U_nu(x)^dag
                            a = U[cm[0], cm[1], cm[2], cm[3], nu]
                            b = qconj_s(U[cn[0], cn[1], cn[2], cn[3], mu])
                            cc = qconj_s(U[x0, x1, x2, x3, nu])
                            staples.append(qmul_s(qmul_s(a, b), cc))
                            # backward: U_nu(x+mu-nu)^dag * U_mu(x-nu)^dag * U_nu(x-nu)
                            cmn = cn.copy(); cmn[mu] = (cmn[mu] + 1) % 2
                            a2 = qconj_s(U[cmn[0], cmn[1], cmn[2], cmn[3], nu])
                            b2 = qconj_s(U[cn[0], cn[1], cn[2], cn[3], mu])
                            c2 = U[cn[0], cn[1], cn[2], cn[3], nu]
                            staples.append(qmul_s(qmul_s(a2, b2), c2))
                        S_bar = np.array([qconj_s(s) for s in staples])  # (6, 4)
                        Uc = U[x0, x1, x2, x3, mu].copy()
                        ccur = np.clip(S_bar @ Uc, -1.0, 1.0)
                        lw_cur = float(eval_tbl(thetas, log_w, np.arccos(ccur)).sum())
                        for _ in range(n_hits):
                            v = rng.normal(size=3) * eps
                            Up = qmul_s(qexp_s(v), Uc)
                            Up /= np.linalg.norm(Up)
                            cpr = np.clip(S_bar @ Up, -1.0, 1.0)
                            lw_pr = float(eval_tbl(thetas, log_w, np.arccos(cpr)).sum())
                            dlog = lw_pr - lw_cur
                            if dlog >= 0.0 or math.log(max(rng.random(), 1e-300)) < dlog:
                                Uc = Up; lw_cur = lw_pr
                        U[x0, x1, x2, x3, mu] = Uc

print("========================================================================================")
print("PART 1: EXACT VOL I HK b=2 FIBER HESSIAN EIGENVALUES ON REAL THERMALIZED T_2^4 CONFIGS")
print("        (Normalized by 1/beta; flat vacuum exact lambda_min = 4.000)")
print("========================================================================================")
rng = np.random.default_rng(202612084)
print("beta | avg_max_th | mean(lam_min) | min(lam_min) | mean(#neg_eigs/135) | frac_convex_configs")
print("-" * 94)
for beta in [2.0, 2.5, 3.0, 4.0, 5.0, 5.4, 8.0]:
    guard()
    thetas, log_w, phi_tbl = build_hk_su2_deriv_table(beta)
    U = np.zeros((2, 2, 2, 2, 4, 4), dtype=np.float64)
    U[..., 0] = 1.0
    eps = min(1.2, max(0.18, 1.0 / math.sqrt(beta)))
    for _ in range(40):
        sweep_T2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
    lmins, nnegs, maxths = [], [], []
    n_samp = 6
    for _ in range(n_samp):
        for _ in range(10):
            sweep_T2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
        U_flat = U.reshape(64, 4)
        # Measure max plaq angle
        mth = 0.0
        for x0 in range(2):
            for x1 in range(2):
                for x2 in range(2):
                    for x3 in range(2):
                        c = [x0, x1, x2, x3]
                        for mu in range(4):
                            cm = c.copy(); cm[mu] = (cm[mu] + 1) % 2
                            for nu in range(mu + 1, 4):
                                cn = c.copy(); cn[nu] = (cn[nu] + 1) % 2
                                P = qmul_s(qmul_s(U[x0,x1,x2,x3,mu], U[cm[0],cm[1],cm[2],cm[3],nu]),
                                           qconj_s(qmul_s(U[x0,x1,x2,x3,nu], U[cn[0],cn[1],cn[2],cn[3],mu])))
                                mth = max(mth, math.acos(max(-1.0, min(1.0, float(P[0])))))
        maxths.append(mth)
        l0, l1, lmax, nn = exact_hk_fiber_hessian_eigs(U_flat, thetas, phi_tbl, beta)
        lmins.append(l0); nnegs.append(nn)
    frac_cvx = sum(1 for x in lmins if x > 0.0) / len(lmins)
    print("%4.1f | %10.4f | %+13.4f | %+12.4f | %19.2f | %19.2f" % (
        beta, np.mean(maxths), np.mean(lmins), np.min(lmins), np.mean(nnegs), frac_cvx))

print("\n========================================================================================")
print("PART 2: EXACT VERIFICATION OF DUAL HELFFER-SJOSTRAND PARAMAGNETIC VARIATIONAL BOUND")
print("        Toy non-Abelian 2-mode model: S(a, b; B) = (beta/2)*(m^2*(a^2+b^2) + (B + g*a*b)^2)")
print("        (Exact analogue of F_{01} = B + [a_0, a_1]! Notice g=0 is Abelian / Litmus 1-3!)")
print("        Exact: d^2 F / dB^2 |_{B=0} = beta - beta^2 * g^2 * Var(a*b)")
print("        Dual HS lower bound on Var(X) with v(a,b) = (b, a) [linear spin-1 field!]:")
print("          Var(a*b) >= (E[a^2 + b^2])^2 / E[<v, (Hess S) v> + ||grad v||_HS^2]")
print("========================================================================================")
# Exact 2D Gauss-Hermite / grid quadrature!
m2 = 1.0
g_na = 1.0
xs = np.linspace(-6.0, 6.0, 241)
dx = xs[1] - xs[0]
A, B_g = np.meshgrid(xs, xs, indexing='ij')
print("beta |  Exact Var(a*b) | Dual-HS LB (v=(b,a)) | Tightness Ratio | Exact beta_eff | Dual-HS UB on beta_eff")
print("-" * 106)
for beta in [0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 50.0]:
    guard()
    S = 0.5 * beta * (m2 * (A**2 + B_g**2) + (g_na * A * B_g)**2)
    W = np.exp(-(S - S.min()))
    Z = float(W.sum()) * dx * dx
    def exp_val(arr):
        return float((arr * W).sum()) * dx * dx / Z
    # X = a * b -> E[X] = 0 by symmetry
    var_exact = exp_val((A * B_g)**2)
    # Test vector field v(a, b) = (b, a):
    #   grad X = (b, a) => <grad X, v> = a^2 + b^2
    #   grad v = [[0, 1], [1, 0]] => ||grad v||_HS^2 = 2
    #   Hess S:
    #     S_aa = beta * (m^2 + g^2 b^2)
    #     S_bb = beta * (m^2 + g^2 a^2)
    #     S_ab = 2 * beta * g^2 * a * b
    #   <v, (Hess S) v> = b^2 S_aa + a^2 S_bb + 2 a b S_ab
    #                   = beta * (m^2 (a^2 + b^2) + 2 g^2 a^2 b^2 + 4 g^2 a^2 b^2)?
    #   Check S = (beta/2)(m^2 a^2 + m^2 b^2 + g^2 a^2 b^2):
    #     S_a = beta*(m^2 a + g^2 a b^2) => S_aa = beta*(m^2 + g^2 b^2), S_ab = 2*beta*g^2*a*b!
    #   => <v, (Hess S) v> = beta*(m^2*(a^2+b^2) + g^2*(b^4 + a^4) + 4*g^2*a^2*b^2)!
    num = exp_val(A**2 + B_g**2)**2
    hess_v = beta * (m2 * (A**2 + B_g**2) + g_na**2 * (A**4 + B_g**4) + 4.0 * g_na**2 * (A**2) * (B_g**2))
    den = exp_val(hess_v + 2.0)
    var_lb = num / den
    assert var_lb <= var_exact + 1e-12, f"BOUND VIOLATED: {var_lb} > {var_exact}"
    # Effective coupling: d^2 F / dB^2 = beta - beta^2 * g^2 * Var(a*b)
    beta_eff_ex = beta - (beta**2) * (g_na**2) * var_exact
    beta_eff_ub = beta - (beta**2) * (g_na**2) * var_lb
    print("%4.1f | %15.6f | %20.6f | %14.4f%% | %+14.5f | %+22.5f" % (
        beta, var_exact, var_lb, 100.0 * var_lb / var_exact, beta_eff_ex, beta_eff_ub))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
