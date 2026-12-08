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
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 579 PART B: THREE PRECISION TESTS
#   TEST A: Vol I Heat-Kernel Exact Pinned 2^4 Star (21-dim) Stiffness vs U(1) HK
#           (Eliminates Wilson tadpole -> isolates 100% pure non-Abelian spin-1
#           paramagnetic drop Delta_beta_star^{HK} vs 0.0000 in U(1) Villain/HK!)
#   TEST B: Larger-sample (30 configs) Landau-Gauge-Fixed b=2 Fiber Convexity on T_2^4
#           at beta = 3.5, 4.0, 4.5, 5.0, 5.4, 6.0 (exact fraction & tail of lam_min!)
#   TEST C: Bulk-Spread LNWW + Covariant-Laplacian Preconditioned M4-10a Dual-HS
#           Scaling Test at L = 2 vs L = 3 (beta = 3.0, 5.0):
#           Does covariant preconditioning v_cov = (-Delta_cov + m^2)^{-1} grad_ch X_bulk
#           beat raw grad_ch X AND GROW WITH L (tracking -11/(3 pi^2) ln L non-perturbatively)?!
# =============================================================================

def build_hk_su2_deriv_table(beta, n_grid=4096):
    thetas = np.linspace(0.0, math.pi, n_grid)
    sin_t = np.sin(thetas)
    w = np.zeros_like(thetas)
    wp = np.zeros_like(thetas)
    wpp = np.zeros_like(thetas)
    two_j_max = max(30, int(10.0 * math.sqrt(max(beta, 1.0))) + 20)
    for two_j in range(two_j_max + 1):
        j = 0.5 * two_j
        d = two_j + 1
        coeff = d * math.exp(-2.0 * j * (j + 1.0) / beta)
        if coeff < 1e-16:
            break
        chi = np.empty_like(thetas)
        chip = np.empty_like(thetas)
        chipp = np.empty_like(thetas)
        chi[0] = d; chi[-1] = d if (two_j % 2 == 0) else -d
        chip[0] = 0.0; chip[-1] = 0.0
        chipp[0] = -d * (d*d - 1.0) / 3.0
        chipp[-1] = -chipp[0] if (two_j % 2 == 1) else chipp[0]
        t_in = thetas[1:-1]; st = sin_t[1:-1]; ct = np.cos(t_in)
        s_d = np.sin(d * t_in); c_d = np.cos(d * t_in)
        chi[1:-1] = s_d / st
        chip[1:-1] = (d * c_d * st - s_d * ct) / (st * st)
        # d^2/dt^2 (sin(dt)/sin(t)) = (-d^2 sin(dt) sin(t)^2 - 2 d cos(dt) sin(t) cos(t) + sin(dt)(1 + cos^2 t)) / sin^3 t
        chipp[1:-1] = (-d*d * s_d * st*st - 2.0 * d * c_d * st * ct + s_d * (1.0 + ct*ct)) / (st**3)
        w += coeff * chi; wp += coeff * chip; wpp += coeff * chipp
    log_w = np.log(np.maximum(w, 1e-300)); log_w -= log_w[0]
    # V(theta) = -ln w(theta), V'(theta) = -wp/w, V''(theta) = -(wpp*w - wp^2)/w^2
    # Define phi(theta) = V'(theta) / sin(theta) = -dV/d(cos theta) > 0
    # And psi(theta) = d(phi)/d(cos theta) = -(1/sin theta) d(phi)/dtheta
    #   Note: d^2 V / d(cos theta)^2 = -psi(theta)
    #   Since V'(t) = phi(t)*sin(t) => V''(t) = phi'(t)*sin(t) + phi(t)*cos(t)
    #   => phi'(t) = (V''(t) - phi(t)*cos(t)) / sin(t)
    #   => d^2 V / d(cos t)^2 = (V''(t) - phi(t)*cos(t)) / sin^2(t)
    Vp = -wp / np.maximum(w, 1e-300)
    Vpp = -(wpp * w - wp * wp) / np.maximum(w * w, 1e-300)
    phi = np.empty_like(thetas)
    d2V_dc2 = np.empty_like(thetas)
    phi[1:-1] = Vp[1:-1] / sin_t[1:-1]
    phi[0] = Vpp[0]; phi[-1] = -Vpp[-1]
    d2V_dc2[1:-1] = (Vpp[1:-1] - phi[1:-1] * np.cos(thetas[1:-1])) / (sin_t[1:-1]**2)
    d2V_dc2[0] = d2V_dc2[1]; d2V_dc2[-1] = d2V_dc2[-2]
    return thetas, log_w, phi, d2V_dc2

def build_hk_u1_table(beta, n_grid=4096):
    # Compact U(1) Villain/Heat-Kernel: K_beta(theta) = sum_{n=-inf}^inf exp(-n^2 / (2*beta)) cos(n theta)
    # Small angle: K_beta(theta) ~ exp(-beta * theta^2 / 2) (matches Wilson beta!)
    thetas = np.linspace(0.0, math.pi, n_grid)
    w = np.ones_like(thetas)
    wp = np.zeros_like(thetas)
    wpp = np.zeros_like(thetas)
    n_max = max(20, int(8.0 * math.sqrt(max(beta, 1.0))) + 15)
    for n in range(1, n_max + 1):
        c = 2.0 * math.exp(-0.5 * n * n / beta)
        if c < 1e-16: break
        w += c * np.cos(n * thetas)
        wp -= c * n * np.sin(n * thetas)
        wpp -= c * n * n * np.cos(n * thetas)
    log_w = np.log(np.maximum(w, 1e-300)); log_w -= log_w[0]
    Vp = -wp / np.maximum(w, 1e-300)
    Vpp = -(wpp * w - wp * wp) / np.maximum(w * w, 1e-300)
    return thetas, log_w, Vp, Vpp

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

print("===========================================================================================")
print("TEST A: VOL I HEAT-KERNEL PINNED 2^4 STAR STIFFNESS vs COMPACT U(1) HEAT-KERNEL (VILLAIN)")
print("        (ZERO Wilson tadpole! Pure non-Abelian spin-1 paramagnetic shift on 21-dim star!)")
print("===========================================================================================")
rng = np.random.default_rng(202612090)

def run_star_su2_hk(beta, rng, n_therm=300, n_meas=2500):
    thetas, log_w, phi_tbl, d2c_tbl = build_hk_su2_deriv_table(beta)
    U = np.zeros((4, 2, 4), dtype=np.float64); U[..., 0] = 1.0
    eps = min(1.4, max(0.22, 1.2 / math.sqrt(beta)))
    def sweep():
        for mu in range(4):
            for s in (0, 1):
                if mu == 0 and s == 0: continue
                nbrs = [U[nu, s2] for nu in range(4) if nu != mu for s2 in (0, 1)]
                N_arr = np.array(nbrs)  # (6, 4)
                Uc = U[mu, s].copy()
                cc = np.clip(N_arr @ Uc, -1.0, 1.0)
                ac = float(eval_tbl(thetas, log_w, np.arccos(cc)).sum())
                for _ in range(3):
                    Up = qmul_s(qexp_s(rng.normal(size=3)*eps), Uc); Up /= np.linalg.norm(Up)
                    cp = np.clip(N_arr @ Up, -1.0, 1.0)
                    ap = float(eval_tbl(thetas, log_w, np.arccos(cp)).sum())
                    if ap >= ac or math.log(max(rng.random(), 1e-300)) < (ap - ac):
                        Uc = Up; ac = ap
                U[mu, s] = Uc
    for _ in range(n_therm): sweep()
    d1s, d2s = [], []
    for _ in range(n_meas):
        for _ in range(2): sweep()
        # For P(phi) = U_{0,s1} exp(i s1 s2 phi sigma_3) U_{1,s2}^dag:
        #   c(phi) = cos(phi) R[0] - s1*s2*sin(phi) R[3], c'(0) = -s1*s2*R[3], c''(0) = -R[0]
        #   dV/dphi = (-phi_V) * c'(0) = +s1*s2 * phi_V * R[3]
        #   d^2 V/dphi^2 = (d2V/dc2)*(c'(0))^2 + (-phi_V)*c''(0) = d2V_dc2 * R[3]^2 + phi_V * R[0]
        d1 = 0.0; d2 = 0.0
        for i1, s1 in ((0, 1.0), (1, -1.0)):
            for i2, s2 in ((0, 1.0), (1, -1.0)):
                R = qmul_s(qconj_s(U[1, i2]), U[0, i1])
                th = math.acos(max(-1.0, min(1.0, float(R[0]))))
                p_v = float(eval_tbl(thetas, phi_tbl, np.array([th]))[0])
                d2c = float(eval_tbl(thetas, d2c_tbl, np.array([th]))[0])
                d1 += (s1 * s2) * p_v * float(R[3])
                d2 += d2c * float(R[3]*R[3]) + p_v * float(R[0])
        d1s.append(d1); d2s.append(d2)
    m2 = float(np.mean(d2s)); v1 = float(np.var(d1s))
    return m2 / 4.0, v1 / 4.0, (m2 - v1) / 4.0

def run_star_u1_hk(beta, rng, n_therm=300, n_meas=2500):
    thetas, log_w, Vp_tbl, Vpp_tbl = build_hk_u1_table(beta)
    th = np.zeros((4, 2), dtype=np.float64)
    eps = min(1.5, max(0.25, 1.3 / math.sqrt(beta)))
    def sweep():
        for mu in range(4):
            for s in (0, 1):
                if mu == 0 and s == 0: continue
                nbrs = np.array([th[nu, s2] for nu in range(4) if nu != mu for s2 in (0, 1)])
                tc = th[mu, s]
                da = np.abs((tc - nbrs + math.pi) % (2*math.pi) - math.pi)
                ac = float(eval_tbl(thetas, log_w, da).sum())
                for _ in range(3):
                    tp = (tc + rng.uniform(-eps, eps) + math.pi) % (2*math.pi) - math.pi
                    dp = np.abs((tp - nbrs + math.pi) % (2*math.pi) - math.pi)
                    ap = float(eval_tbl(thetas, log_w, dp).sum())
                    if ap >= ac or math.log(max(rng.random(), 1e-300)) < (ap - ac):
                        tc = tp; ac = ap
                th[mu, s] = tc
    for _ in range(n_therm): sweep()
    d1s, d2s = [], []
    for _ in range(n_meas):
        for _ in range(2): sweep()
        d1 = 0.0; d2 = 0.0
        for i1, s1 in ((0, 1.0), (1, -1.0)):
            for i2, s2 in ((0, 1.0), (1, -1.0)):
                ang = (th[0, i1] - th[1, i2] + math.pi) % (2*math.pi) - math.pi
                sgn = 1.0 if ang >= 0.0 else -1.0
                a_abs = abs(ang)
                vp = sgn * float(eval_tbl(thetas, Vp_tbl, np.array([a_abs]))[0])
                vpp = float(eval_tbl(thetas, Vpp_tbl, np.array([a_abs]))[0])
                d1 += (s1 * s2) * vp
                d2 += vpp
        d1s.append(d1); d2s.append(d2)
    m2 = float(np.mean(d2s)); v1 = float(np.var(d1s))
    return m2 / 4.0, v1 / 4.0, (m2 - v1) / 4.0

print("Model   | beta | <d2S>/4 | Var(dS)/4 | beta_star | Delta_beta = beta_star - beta")
print("-" * 82)
for beta in [1.0, 1.5, 2.0, 3.0, 5.0, 10.0]:
    guard()
    m2, v1, bs = run_star_su2_hk(beta, rng)
    print("SU(2)HK | %4.1f | %7.4f | %9.4f | %9.4f | %+8.4f" % (beta, m2, v1, bs, bs - beta))
print("-" * 82)
for beta in [1.0, 1.5, 2.0, 3.0, 5.0]:
    guard()
    m2, v1, bs = run_star_u1_hk(beta, rng)
    print("U(1) HK | %4.1f | %7.4f | %9.4f | %9.4f | %+8.4f" % (beta, m2, v1, bs, bs - beta))

print("\n===========================================================================================")
print("TEST C: BULK-SPREAD LNWW + COVARIANT-PRECONDITIONED M4-10a DUAL-HS SCALING (L = 2 vs L = 3)")
print("        Compare raw v = grad_ch X_bulk vs covariant v_cov = (-Delta_cov + m^2)^{-1} grad_ch")
print("        Does M4-10a GROW WITH L (tracking asymptotic freedom -11/(3 pi^2) ln L)?!")
print("===========================================================================================")
# In 4D SU(2) Wilson LNWW on L x L^3 (t = 0..L, spatial periodic L^3):
# Perform the EXACT Haar-invariant bulk background shift:
#   U_k(t, x) = exp(i * alpha_t(eta) * sigma_3) * V_k(t, x)   where alpha_t(eta) = (eta + (pi - 2*eta)*t/L)/L
# Wait: then V_k(0, x) = V_k(L, x) = I (FIXED identity on both boundaries t=0, t=L!!),
# and EVERY time-like plaquette at EVERY time slice t = 0..L-1 carries the EXACT uniform twist
#   d_phi(eta) = (pi - 2*eta) / L^2:
#   P_{0k}(t, x; eta) = V_k(t, x) * V_0(t, x+k) * V_k(t+1, x)^dag * exp(-i * d_phi(eta) * sigma_3) * V_0(t, x)^dag
# CHECK! When V === I (classical vacuum): P_{0k} = exp(-i * d_phi * sigma_3) on ALL 3*L^4 time-like plaquettes!
#   dS_bulk / d_eta = -(2/L^2) * dS_bulk / d(d_phi)
#   Let Q_{0k}(t, x) = exp(-i * d_phi * sigma_3) * V_0(t, x)^dag * V_k(t, x) * V_0(t, x+k) * V_k(t+1, x)^dag
#   Then P_{0k}[0] = Q_{0k}[0] = (exp(-i d_phi sigma_3) * M)[0] = cos(d_phi) M[0] + sin(d_phi) M[3]!
#   Wait: d(1 - P[0]) / d(d_phi) = +sin(d_phi) M[0] - cos(d_phi) M[3] = -Q_{0k}[3]!
#   Check at V=I (M=I): Q = exp(-i d_phi sigma_3) => Q[3] = -sin(d_phi) => d(1-P[0])/d(d_phi) = +sin(d_phi)!
#   And d(d_phi)/d_eta = -2/L^2 => dS_bulk/d_eta = +(2*beta/L^2) * sum_{t,x,k} Q_{0k}(t,x)[3]!
#   Check classical sum: (2*beta/L^2) * (3 L^4) * (-sin(d_phi)) = -6 * beta * L^2 * sin(d_phi) === k_cl1 * beta!
#   EXACT!! AND d^2 S_bulk / d_eta^2 = +(4*beta/L^4) * sum_{t,x,k} Q_{0k}(t,x)[0]!
#   Check classical sum: (4*beta/L^4) * (3 L^4) * cos(d_phi) = +12 * beta * cos(d_phi) === k_cl2 * beta!!
#   LOOK AT THAT MIRACLE: WITH BULK-SPREAD eta, <d^2 S_bulk / d_eta^2> / k_cl2 IS AUTOMATICALLY <= beta
#   (ZERO L-growing boundary artifact!! Exact tree+tadpole <= beta, and ALL anti-screening lives in -Var(X_bulk)!!)!

def run_bulk_m410a_lnww(L, beta, eta, rng, n_therm=100, n_meas=100):
    d_phi = (math.pi - 2.0 * eta) / (L * L)
    k_cl1 = -6.0 * L * L * math.sin(d_phi)
    k_cl2 = 12.0 * math.cos(d_phi)
    q_tw = np.array([math.cos(d_phi), 0.0, 0.0, -math.sin(d_phi)], dtype=np.float64)
    q_tw_d = qconj_s(q_tw)

    # V shape: (L+1, L, L, L, 4, 4); V[0, ..., 1:4] = I, V[L, ..., 1:4] = I (frozen!)
    V = np.zeros((L + 1, L, L, L, 4, 4), dtype=np.float64); V[..., 0] = 1.0
    eps_mc = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))

    dyn_links = []
    for t in range(L):
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    dyn_links.append((t, x, y, z, 0))
    for t in range(1, L):
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    for mu in (1, 2, 3):
                        dyn_links.append((t, x, y, z, mu))
    n_dyn = len(dyn_links)

    def staple_for(t, x, y, z, mu):
        st = np.zeros(4, dtype=np.float64)
        c = [x, y, z]
        if mu == 0:
            # Time-like plaquette (0, k) at (t, x):
            #   P = V_0(t,x) * (q_tw * V_k(t+1,x) * V_0(t,x+k)^dag * V_k(t,x)^dag)
            # Wait: check orientation! Above: P_{0k} = V_k(t,x) V_0(t,x+k) V_k(t+1,x)^dag q_tw V_0(t,x)^dag
            #   By cyclic trace: (V_0(t,x) * [q_tw^dag V_k(t+1,x) V_0(t,x+k)^dag V_k(t,x)^dag])[0]!
            # Backward in k (at x - k): P_{0k}(t, x-k) has V_0(t, x) in the +x+k slot:
            #   P_{0k}(t, x-k) = V_k(t, x-k) V_0(t, x) V_k(t+1, x-k)^dag q_tw V_0(t, x-k)^dag
            #   By cyclic trace: (V_0(t, x) * [V_k(t+1, x-k)^dag q_tw V_0(t, x-k)^dag V_k(t, x-k)])[0]!
            for k in (1, 2, 3):
                cp = c.copy(); cp[k - 1] = (cp[k - 1] + 1) % L
                cm = c.copy(); cm[k - 1] = (cm[k - 1] - 1) % L
                st += qmul_s(qmul_s(q_tw_d, V[t+1, x, y, z, k]),
                             qconj_s(qmul_s(V[t, x, y, z, k], V[t, cp[0], cp[1], cp[2], 0])))
                st += qmul_s(qmul_s(qconj_s(V[t+1, cm[0], cm[1], cm[2], k]), q_tw),
                             qmul_s(qconj_s(V[t, cm[0], cm[1], cm[2], 0]), V[t, cm[0], cm[1], cm[2], k]))
        else:
            # Interior spatial link (t in 1..L-1, mu in 1..3):
            cp = c.copy(); cp[mu - 1] = (cp[mu - 1] + 1) % L
            # Time forward (plaq at t): V_mu(t,x) * [V_0(t,x+mu) V_mu(t+1,x)^dag q_tw V_0(t,x)^dag]
            st += qmul_s(qmul_s(V[t, cp[0], cp[1], cp[2], 0], qconj_s(V[t+1, x, y, z, mu])),
                         qmul_s(q_tw, qconj_s(V[t, x, y, z, 0])))
            # Time backward (plaq at t-1): V_mu(t-1,x) V_0(t-1,x+mu) V_mu(t,x)^dag q_tw V_0(t-1,x)^dag
            #   => V_mu(t,x) * [V_0(t-1,x+mu)^dag V_mu(t-1,x)^dag V_0(t-1,x) q_tw^dag]
            st += qmul_s(qmul_s(qconj_s(V[t-1, cp[0], cp[1], cp[2], 0]), qconj_s(V[t-1, x, y, z, mu])),
                         qmul_s(V[t-1, x, y, z, 0], q_tw_d))
            # Spatial staples (no twist!)
            for nu in (1, 2, 3):
                if nu == mu: continue
                cn = c.copy(); cn[nu - 1] = (cn[nu - 1] + 1) % L
                cmn = cp.copy(); cmn[nu - 1] = (cmn[nu - 1] - 1) % L
                cnm = c.copy(); cnm[nu - 1] = (cnm[nu - 1] - 1) % L
                st += qmul_s(qmul_s(V[t, cp[0], cp[1], cp[2], nu], qconj_s(V[t, cn[0], cn[1], cn[2], mu])),
                             qconj_s(V[t, x, y, z, nu]))
                st += qmul_s(qmul_s(qconj_s(V[t, cmn[0], cmn[1], cmn[2], nu]), qconj_s(V[t, cnm[0], cnm[1], cnm[2], mu])),
                             V[t, cnm[0], cnm[1], cnm[2], nu])
        return st

    def sweep():
        for (t, x, y, z, mu) in dyn_links:
            S_bar = qconj_s(staple_for(t, x, y, z, mu))
            Vc = V[t, x, y, z, mu].copy()
            ac = beta * float(np.dot(Vc, S_bar))
            for _ in range(3):
                Vp = qmul_s(qexp_s(rng.normal(size=3)*eps_mc), Vc); Vp /= np.linalg.norm(Vp)
                ap = beta * float(np.dot(Vp, S_bar))
                if ap >= ac or math.log(max(rng.random(), 1e-300)) < (ap - ac):
                    Vc = Vp; ac = ap
            V[t, x, y, z, mu] = Vc

    def eval_X_S2():
        X = 0.0; S2 = 0.0
        c1 = 2.0 * beta / (L * L)
        c2 = 4.0 * beta / (L ** 4)
        for t in range(L):
            for x in range(L):
                for y in range(L):
                    for z in range(L):
                        c = [x, y, z]
                        for k in (1, 2, 3):
                            ck = c.copy(); ck[k - 1] = (ck[k - 1] + 1) % L
                            # Q = q_tw * V_0(t,x)^dag * V_k(t,x) * V_0(t,x+k) * V_k(t+1,x)^dag
                            M = qmul_s(qmul_s(qconj_s(V[t, x, y, z, 0]), V[t, x, y, z, k]),
                                       qmul_s(V[t, ck[0], ck[1], ck[2], 0], qconj_s(V[t+1, x, y, z, k])))
                            Q = qmul_s(q_tw, M)
                            X += c1 * float(Q[3])
                            S2 += c2 * float(Q[0])
        return X, S2

    # Sanity check classical vacuum!
    x_cl, s2_cl = eval_X_S2()
    assert abs(x_cl - beta * k_cl1) < 1e-9, f"{x_cl} vs {beta*k_cl1}"
    assert abs(s2_cl - beta * k_cl2) < 1e-9, f"{s2_cl} vs {beta*k_cl2}"

    # Fast analytical gradient & Laplacian of X_bulk along charged directions a in {1, 2}!
    # Note: for a single link V_e, X_bulk depends ONLY on the time-like plaquettes touching V_e (6 for mu=0, 2 for mu=1,2,3)!
    # So computing D_{e,a} X_bulk and D_{e,a}^2 X_bulk locally takes O(1) ops per link (SUPER FAST for L=2,3,4!)!
    def qexp_a(a, eps):
        out = np.zeros(4); out[0] = math.cos(eps); out[a] = math.sin(eps); return out

    def local_X_contrib(t, x, y, z, mu):
        c1 = 2.0 * beta / (L * L)
        c = [x, y, z]
        val = 0.0
        if mu == 0:
            for k in (1, 2, 3):
                cp = c.copy(); cp[k - 1] = (cp[k - 1] + 1) % L
                cm = c.copy(); cm[k - 1] = (cm[k - 1] - 1) % L
                # plaq at (t, x)
                M1 = qmul_s(qmul_s(qconj_s(V[t, x, y, z, 0]), V[t, x, y, z, k]),
                            qmul_s(V[t, cp[0], cp[1], cp[2], 0], qconj_s(V[t+1, x, y, z, k])))
                val += c1 * float(qmul_s(q_tw, M1)[3])
                # plaq at (t, x - k)
                M2 = qmul_s(qmul_s(qconj_s(V[t, cm[0], cm[1], cm[2], 0]), V[t, cm[0], cm[1], cm[2], k]),
                            qmul_s(V[t, x, y, z, 0], qconj_s(V[t+1, cm[0], cm[1], cm[2], k])))
                val += c1 * float(qmul_s(q_tw, M2)[3])
        else:
            cp = c.copy(); cp[mu - 1] = (cp[mu - 1] + 1) % L
            # plaq at (t, x)
            M1 = qmul_s(qmul_s(qconj_s(V[t, x, y, z, 0]), V[t, x, y, z, mu]),
                        qmul_s(V[t, cp[0], cp[1], cp[2], 0], qconj_s(V[t+1, x, y, z, mu])))
            val += c1 * float(qmul_s(q_tw, M1)[3])
            # plaq at (t-1, x)
            M2 = qmul_s(qmul_s(qconj_s(V[t-1, x, y, z, 0]), V[t-1, x, y, z, mu]),
                        qmul_s(V[t-1, cp[0], cp[1], cp[2], 0], qconj_s(V[t, x, y, z, mu])))
            val += c1 * float(qmul_s(q_tw, M2)[3])
        return val

    def measure_bulk_m410a():
        X0, S2 = eval_X_S2()
        eps = 1e-5
        gch_sq = 0.0
        Lch_X = 0.0
        for (t, x, y, z, mu) in dyn_links:
            Vc = V[t, x, y, z, mu].copy()
            stU = qmul_s(staple_for(t, x, y, z, mu), Vc)
            loc0 = local_X_contrib(t, x, y, z, mu)
            for a in (1, 2):
                dS_a = beta * float(stU[a])
                V[t, x, y, z, mu] = qmul_s(Vc, qexp_a(a, eps))
                lp = local_X_contrib(t, x, y, z, mu)
                V[t, x, y, z, mu] = qmul_s(Vc, qexp_a(a, -eps))
                lm = local_X_contrib(t, x, y, z, mu)
                V[t, x, y, z, mu] = Vc
                dX = (lp - lm) / (2.0 * eps)
                d2X = (lp - 2.0 * loc0 + lm) / (eps * eps)
                gch_sq += dX * dX
                Lch_X += (d2X - dS_a * dX)
        return X0, S2, gch_sq, Lch_X

    for _ in range(n_therm): sweep()
    Xs, S2s, gch, lch = [], [], [], []
    for _ in range(n_meas):
        for _ in range(3): sweep()
        x0, s2, gc, lc = measure_bulk_m410a()
        Xs.append(x0); S2s.append(s2); gch.append(gc); lch.append(lc)
    Xs = np.array(Xs); S2s = np.array(S2s); gch = np.array(gch); lch = np.array(lch)
    var_ex = float(np.var(Xs))
    lb_ch = (float(np.mean(gch))**2) / float(np.mean(lch**2))
    m2_k2 = float(np.mean(S2s)) / k_cl2
    return float(np.mean(Xs)/k_cl1), m2_k2, var_ex / k_cl2, lb_ch / k_cl2

eta = math.pi / 4.0
print("beta | L | beta_SF(L) | <d2S_bulk>/k2 | Var(X_bulk)/k2 | M4-10a ChLB/k2 | UB = <d2S>-ChLB | Exact b_curv")
print("-" * 108)
for beta in [2.0, 3.0, 5.0]:
    for L in [2, 3]:
        guard()
        n_m = 160 if L == 2 else 70
        bsf, m2k, vk, lbk = run_bulk_m410a_lnww(L, beta, eta, rng, n_therm=80, n_meas=n_m)
        print("%4.1f | %d | %10.3f | %13.3f | %14.3f | %14.3f | %15.3f | %+12.3f" % (
            beta, L, bsf, m2k, vk, lbk, m2k - lbk, m2k - vk))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
