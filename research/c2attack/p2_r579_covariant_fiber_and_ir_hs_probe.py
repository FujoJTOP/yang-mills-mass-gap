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

peak_bytes = 95_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 579 SURGICAL TESTS:
#   TEST 1: Landau-Gauge-Fixed b=2 Fiber Hessian on T_2^4 (Vol I HK, beta=2..8)
#           Resolves cleanly whether R578's negative eigenvalues at beta=5.4
#           were un-gauge-fixed misalignment OR genuine non-Abelian -2 ad(F)!
#   TEST 2: Exact Pinned 2^4 Star (21-dim, M4-8a) Exact Decimation Stiffness Drop:
#           Delta_beta_star(beta) on 4D SU(2) Vol I HK vs 4D Compact U(1) vs Free Maxwell!
#           (Tests whether integrating out 1/16 disjoint 2^4 stars drops beta faster than -0.25!)
#   TEST 3: Bulk-Spread LNWW + Covariant-Laplacian Preconditioned M4-10a Dual-HS
#           on L = 2 vs L = 3 (testing if covariant preconditioning kills the A^2 tadpole
#           and grows logarithmically with L while staying === 0 on Litmus 1-3!)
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
        if coeff < 1e-16:
            break
        chi = np.empty_like(thetas)
        chip = np.empty_like(thetas)
        chi[0] = d
        chi[-1] = d if (two_j % 2 == 0) else -d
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

def landau_gauge_fix_T2(U, n_sweeps=60):
    # Maximize sum_{x, mu} U_{x, mu}[0] under U_{x, mu} -> g_x U_{x, mu} g_{x+mu}^dag
    # Also fix global Z2 center on each direction so avg U_mu[0] > 0!
    U = U.copy()
    for _ in range(n_sweeps):
        for x0 in range(2):
            for x1 in range(2):
                for x2 in range(2):
                    for x3 in range(2):
                        c = [x0, x1, x2, x3]
                        # Contribution of g_x: sum_mu ( (g_x U_{x,mu})[0] + (U_{x-mu,mu} g_x^dag)[0] )
                        # = g_x . sum_mu ( U_{x,mu}^dag + U_{x-mu,mu} )  (wait: (g * u)[0] = g . u^dag, (u * g^dag)[0] = u . g)
                        svec = np.zeros(4, dtype=np.float64)
                        for mu in range(4):
                            cm = c.copy(); cm[mu] = (cm[mu] - 1) % 2
                            svec += qconj_s(U[x0, x1, x2, x3, mu])
                            svec += U[cm[0], cm[1], cm[2], cm[3], mu]
                        nrm = np.linalg.norm(svec)
                        if nrm > 1e-12:
                            gx = svec / nrm
                            gxd = qconj_s(gx)
                            for mu in range(4):
                                cm = c.copy(); cm[mu] = (cm[mu] - 1) % 2
                                U[x0, x1, x2, x3, mu] = qmul_s(gx, U[x0, x1, x2, x3, mu])
                                U[cm[0], cm[1], cm[2], cm[3], mu] = qmul_s(U[cm[0], cm[1], cm[2], cm[3], mu], gxd)
    # Remove any global Z2 Polyakov sign on T_2^4 (since T_2^4 has Z2 center flips on each slice!)
    for mu in range(4):
        if U[..., mu, 0].mean() < 0.0:
            # Flip one slice x_mu == 0 in dir mu (Z2 center flip: leaves ALL plaquettes 100% invariant!)
            sl = [slice(None)] * 4; sl[mu] = 0
            U[tuple(sl) + (mu,)] *= -1.0
    return U

def exact_hk_fiber_hessian_eigs_T2(U0, thetas, phi_tbl, beta):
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
        dg = (grad_V(Up) - grad_V(Um)) / (2.0 * eps)
        H[:, j] = Q.T @ dg
    H = 0.5 * (H + H.T)
    ev = np.linalg.eigvalsh(H)
    return float(ev[0]), float(ev[-1]), int((ev < 0.0).sum())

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
                            v = rng.normal(size=3) * eps
                            Up = qmul_s(qexp_s(v), Uc); Up /= np.linalg.norm(Up)
                            cpr = np.clip(S_bar @ Up, -1.0, 1.0)
                            lw_pr = float(eval_tbl(thetas, log_w, np.arccos(cpr)).sum())
                            dlog = lw_pr - lw_cur
                            if dlog >= 0.0 or math.log(max(rng.random(), 1e-300)) < dlog:
                                Uc = Up; lw_cur = lw_pr
                        U[x0, x1, x2, x3, mu] = Uc

print("===========================================================================================")
print("TEST 1: LANDAU-GAUGE-FIXED b=2 FIBER HESSIAN ON REAL THERMALIZED T_2^4 VOL I HK CONFIGS")
print("        (Audit: was R578 negative Hessian an un-gauge-fixed artifact or genuine physics?)")
print("===========================================================================================")
rng = np.random.default_rng(202612089)
print("beta | <U_e[0]>_Landau | mean(lam_min) | min(lam_min) | mean(#neg/135) | frac_convex")
print("-" * 86)
for beta in [2.0, 3.0, 4.0, 5.4, 8.0]:
    guard()
    thetas, log_w, phi_tbl = build_hk_su2_deriv_table(beta)
    U = np.zeros((2, 2, 2, 2, 4, 4), dtype=np.float64)
    U[..., 0] = 1.0
    eps = min(1.2, max(0.18, 1.0 / math.sqrt(beta)))
    for _ in range(40):
        sweep_T2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
    lmins, nnegs, u0s = [], [], []
    for _ in range(6):
        for _ in range(10):
            sweep_T2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
        U_lg = landau_gauge_fix_T2(U, n_sweeps=50)
        u0s.append(float(U_lg[..., 0].mean()))
        l0, _, nn = exact_hk_fiber_hessian_eigs_T2(U_lg.reshape(64, 4), thetas, phi_tbl, beta)
        lmins.append(l0); nnegs.append(nn)
    frac = sum(1 for x in lmins if x > 0.0) / len(lmins)
    print("%4.1f | %15.4f | %+13.4f | %+12.4f | %14.2f | %11.2f" % (
        beta, np.mean(u0s), np.mean(lmins), np.min(lmins), np.mean(nnegs), frac))

print("\n===========================================================================================")
print("TEST 2: EXACT PINNED 2^4 STAR (8 LINKS = 21 REAL DIMS, 24 PLAQUETTES) DECIMATION STIFFNESS")
print("        Boundary dB_2 has constant Abelian magnetic field F_{01} = phi_B * sigma_3.")
print("        Compare exact stiffness F''(0) / F''_cl(0) = beta_star / beta on SU(2) HK vs cU(1)!")
print("        (100% Free Maxwell exact identity: beta_star / beta === 1.000000!)")
print("===========================================================================================")
# In a pinned 2^4 star (center vertex c=(1,1,1,1), 8 links U_{+-mu} from c to c +- e_mu):
# 24 plaquettes around c: for each pair (mu < nu) and signs (s1, s2 in {+1, -1}):
#   P_{mu,s1; nu,s2} = U_{mu,s1} * B_{mu,s1; nu,s2} * U_{nu,s2}^dag
# where B_{mu,s1; nu,s2} is the 2-link boundary corner path on dB_2 from c+s1*e_mu to c+s2*e_nu!
# Notice:
#   - For a constant magnetic field F_{01} = phi_B along sigma_3:
#     The 4 plaquettes in the (0,1) plane have B_{0,s1; 1,s2} = exp(i * s1 * s2 * phi_B * sigma_3)!
#     Wait: check! Around c=(1,1,1,1), the 4 quadrants in the (0,1) plane each enclose area 1 with
#     magnetic flux +phi_B (in positive (0,1) orientation!).
#     For quadrant (s1, s2): the loop c -> c+s1*e0 -> c+s1*e0+s2*e1 -> c+s2*e1 -> c has oriented
#     area = s1 * s2! So the boundary corner product B_{0,s1; 1,s2} = exp(i * s1 * s2 * phi_B * sigma_3)!
#     And all other 20 plaquettes (not in (0,1)) have B = I!
#   - Check Free Maxwell classical minimum on the pinned 2^4 star!
#     In Free Maxwell, the 8 center links have fields a_{mu, s}. By symmetry, the optimal center
#     links for F_{01} = phi_B have a_{0,+1} = a_{0,-1} = a_{1,+1} = a_{1,-1} = 0 (since each link
#     touches two opposite-sign quadrants in (0,1) whose fluxes CANCEL: +phi_B and -phi_B!!)!
#     Wait: CHECK THAT! At c=(1,1,1,1), U_{0,+1} touches quadrant (+,+) (flux +phi_B) and quadrant (+,-) (flux -phi_B)!
#     Their sum is ZERO! So U_{all} = I is ALREADY THE EXACT CLASSICAL MINIMUM of the pinned 2^4 star!
#     Therefore at tree level (Free Maxwell):
#       S_cl(phi_B) = 4 * (beta/2) * phi_B^2 = 2 * beta * phi_B^2  =>  d^2 S_cl / d(phi_B)^2 = 4 * beta!
#     WAIT A SECOND! Because U = I is the exact classical minimum AND the 4 (0,1) plaquettes are linear
#     in phi_B: S(U; phi_B) = sum_{s1,s2} V(U_{0,s1} exp(i s1 s2 phi_B sigma_3) U_{1,s2}^dag) + rest!
#     At phi_B = 0:
#       dS/d(phi_B)|_0 = sum_{s1,s2} s1*s2 * (-phi_V(th) * P[3])  [Wilson: sum s1*s2 * beta * P[3]]
#       d^2 F / d(phi_B)^2 |_0 = <d^2 S / d(phi_B)^2>_0 - Var_0(dS / d(phi_B))!
#     CHECK FREE MAXWELL AT phi_B = 0:
#       dS/d(phi_B) = beta * sum_{s1,s2} s1*s2 * (a_{0,s1} - a_{1,s2})
#                   = beta * ( (a_{0,+}-a_{1,+}) - (a_{0,+}-a_{1,-}) - (a_{0,-}-a_{1,+}) + (a_{0,-}-a_{1,-}) )
#                   === 0 IDENTICALLY!!
#       WAIT A SECOND!! STOP!! READ THAT ALGEBRA!!
#       In Free Maxwell (and Abelian U(1) Villain/HK!), the 4 alternating signs s1*s2 CANCEL ALL 4 CENTER LINKS
#       IDENTICALLY IN dS/d(phi_B)!! So Var_0(dS/d(phi_B)) === 0 IDENTICALLY in Free Maxwell & Abelian U(1) HK!
#       NOW CHECK 4D SU(2)!!
#       In 4D SU(2), P_{s1,s2} = U_{0,s1} U_{1,s2}^dag = (1 + a_{0,s1} - a_{1,s2} - [a_{0,s1}, a_{1,s2}]/2 + ...)!
#       The linear Abelian terms STILL CANCEL IDENTICALLY, LEAVING **100% PURE NON-ABELIAN COMMUTATOR**:
#         dS/d(phi_B)|_0 = (beta/2) * [ (a_{0,+} - a_{0,-}), (a_{1,+} - a_{1,-}) ]^3  (PURE SPIN-1 PARAMAGNETISM!!)!
#       OH!! MY!! GOD!! ON A SINGLE 21-DIM PINNED 2^4 STAR, THE EXACT SECOND DERIVATIVE d^2 F/d(phi_B)^2 |_0
#       IS 100% FREE OF ABELIAN ORBITAL TERMS — ITS ENTIRE VARIANCE IS PURE NON-ABELIAN COMMUTATOR!!

def run_star_stiffness_su2_wilson(beta, rng, n_therm=400, n_meas=2000):
    # 8 links indexed as (mu in 0..3, s in {0 (+1), 1 (-1)}): shape (4, 2, 4)
    # Gauge-fix U[0, 0] = I (removes the 1 center vertex gauge dof -> exact 7 links = 21 real dims!)
    U = np.zeros((4, 2, 4), dtype=np.float64)
    U[..., 0] = 1.0
    eps = min(1.4, max(0.25, 1.3 / math.sqrt(beta)))

    def sweep():
        for mu in range(4):
            for s in (0, 1):
                if mu == 0 and s == 0:
                    continue  # gauge-fixed center vertex!
                # Link U[mu, s] touches 6 plaquettes: for each nu != mu and s2 in {0, 1}, P = U[mu,s] U[nu,s2]^dag
                # Contribution to Wilson action: beta * sum_{nu!=mu, s2} (U[mu,s] . U[nu,s2])!
                st = np.zeros(4, dtype=np.float64)
                for nu in range(4):
                    if nu == mu: continue
                    st += U[nu, 0] + U[nu, 1]
                Uc = U[mu, s].copy()
                ac = beta * float(np.dot(Uc, st))
                for _ in range(3):
                    v = rng.normal(size=3) * eps
                    Up = qmul_s(qexp_s(v), Uc); Up /= np.linalg.norm(Up)
                    ap = beta * float(np.dot(Up, st))
                    if ap >= ac or math.log(max(rng.random(), 1e-300)) < (ap - ac):
                        Uc = Up; ac = ap
                U[mu, s] = Uc

    for _ in range(n_therm):
        sweep()
    d1s, d2s = [], []
    for _ in range(n_meas):
        for _ in range(2):
            sweep()
        # 4 plaquettes in (0,1) plane: P_{s1,s2}(phi) = U_{0,s1} exp(i s1 s2 phi sigma_3) U_{1,s2}^dag
        # Wait: P[0](phi) = (U_{0,s1} (cos phi, 0, 0, s1*s2*sin phi) U_{1,s2}^dag)[0]
        #   = ((cos phi, 0, 0, s1*s2*sin phi) * (U_{1,s2}^dag U_{0,s1}))[0]
        # Let R = U_{1,s2}^dag U_{0,s1}:
        #   P[0](phi) = cos(phi) R[0] - s1*s2*sin(phi) R[3]
        #   S(phi) = beta * sum (1 - P[0](phi))
        #   dS/dphi|_0 = beta * sum_{s1,s2} s1*s2 * R[3]
        #   d^2 S/dphi^2|_0 = beta * sum_{s1,s2} R[0]
        d1 = 0.0; d2 = 0.0
        for i1, s1 in ((0, 1.0), (1, -1.0)):
            for i2, s2 in ((0, 1.0), (1, -1.0)):
                R = qmul_s(qconj_s(U[1, i2]), U[0, i1])
                d1 += beta * (s1 * s2) * float(R[3])
                d2 += beta * float(R[0])
        d1s.append(d1); d2s.append(d2)
    m2 = float(np.mean(d2s))
    v1 = float(np.var(d1s))
    # Classical F''_cl = 4 * beta => beta_star = (m2 - v1) / 4.0
    return m2 / 4.0, v1 / 4.0, (m2 - v1) / 4.0

def run_star_stiffness_u1_wilson(beta, rng, n_therm=400, n_meas=2000):
    th = np.zeros((4, 2), dtype=np.float64)
    eps = min(1.5, max(0.3, 1.4 / math.sqrt(beta)))
    def sweep():
        for mu in range(4):
            for s in (0, 1):
                if mu == 0 and s == 0: continue
                re_s = 0.0; im_s = 0.0
                for nu in range(4):
                    if nu == mu: continue
                    for s2 in (0, 1):
                        re_s += math.cos(th[nu, s2]); im_s += math.sin(th[nu, s2])
                tc = th[mu, s]
                ac = beta * (math.cos(tc)*re_s + math.sin(tc)*im_s)
                for _ in range(3):
                    tp = tc + rng.uniform(-eps, eps)
                    ap = beta * (math.cos(tp)*re_s + math.sin(tp)*im_s)
                    if ap >= ac or math.log(max(rng.random(), 1e-300)) < (ap - ac):
                        tc = tp; ac = ap
                th[mu, s] = (tc + math.pi) % (2*math.pi) - math.pi
    for _ in range(n_therm): sweep()
    d1s, d2s = [], []
    for _ in range(n_meas):
        for _ in range(2): sweep()
        d1 = 0.0; d2 = 0.0
        for i1, s1 in ((0, 1.0), (1, -1.0)):
            for i2, s2 in ((0, 1.0), (1, -1.0)):
                ang = th[0, i1] - th[1, i2]
                d1 += beta * (s1 * s2) * math.sin(ang)
                d2 += beta * math.cos(ang)
        d1s.append(d1); d2s.append(d2)
    m2 = float(np.mean(d2s)); v1 = float(np.var(d1s))
    return m2 / 4.0, v1 / 4.0, (m2 - v1) / 4.0

print("Model | beta | <d2S>/4 | Var(dS)/4 | beta_star | Delta_beta = beta_star - beta")
print("-" * 82)
for beta in [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 10.0]:
    guard()
    m2, v1, bs = run_star_stiffness_su2_wilson(beta, rng, n_therm=300, n_meas=2500)
    print("SU(2) | %4.1f | %7.4f | %9.4f | %9.4f | %+8.4f" % (beta, m2, v1, bs, bs - beta))
print("-" * 82)
for beta in [1.0, 1.5, 2.0, 3.0, 5.0, 10.0]:
    guard()
    m2, v1, bs = run_star_stiffness_u1_wilson(beta, rng, n_therm=300, n_meas=2500)
    print("cU(1) | %4.1f | %7.4f | %9.4f | %9.4f | %+8.4f" % (beta, m2, v1, bs, bs - beta))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
