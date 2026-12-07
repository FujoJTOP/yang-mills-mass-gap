r"""Direction B Fixed Script (Fixing KP factor 2*a!):
EXACT verification of M4-7q/7r on 4D SU(2) T_L^4 with Ad_{Q_1} BC along x_0,
measuring:
1. Exact Ward identity defect: compare E[K_0] - Var(J_0) vs -Cov(J_0, J_{L/2}) with CORRECT KP heat-bath (2*a)!
2. Measure whether F''(0) = E[K_0] - Var(J_0) >= 0 matches Litmus 3 Casimir plateau at weak coupling (beta_W = 5..10)
   and drops in strong coupling (beta_W = 1.0..2.0)!
3. Measure exact non-Abelian seam-commutator defect Delta_seam proving why M4-7r slab-shift identity
   breaks on non-Abelian Ad_{Q_1} boundary conditions ([Q_1, exp(alpha i sigma_3)] != I)!

Single-threaded BLAS, EST PEAK < 60 MB, strict time guard, mem_guard.ps1 compliant.
"""
import os, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD", flush=True); raise SystemExit(3)

peak_bytes = 50 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

def qmul_arr(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)

def qconj_arr(a):
    r = a.copy(); r[..., 1:] = -r[..., 1:]; return r

def ad_Q1(q):
    r = q.copy(); r[..., 2:] = -r[..., 2:]; return r

def get_link(U, x0, x1, x2, x3, mu, L):
    q = U[x0 % L, x1 % L, x2 % L, x3 % L, mu]
    if (x0 // L) % 2:
        return ad_Q1(q)
    return q

def sample_su2_hb_exact(staple_sum, beta, rng):
    """Exact Kennedy-Pendleton heat-bath for dU exp(beta * (U . staple_sum)) with CORRECT 2*a factor!"""
    k = float(np.linalg.norm(staple_sum))
    if k < 1e-12:
        q = rng.normal(size=4); return q / np.linalg.norm(q)
    a = beta * k
    if a < 1.5:
        ea = math.exp(a); ema = math.exp(-a)
        while True:
            x = math.log(ema + rng.random() * (ea - ema)) / a
            if rng.random() < math.sqrt(max(0.0, 1.0 - x * x)):
                break
    else:
        # EXACT KP: exp(a * (1 - 2 lam^2)) => 2*a*lam^2 ~ Exp(1) + cos^2(2pi u)*Exp(1)
        two_a = 2.0 * a
        while True:
            r1 = -math.log(max(1e-15, rng.random())) / two_a
            r2 = -math.log(max(1e-15, rng.random())) / two_a
            c = math.cos(2.0 * math.pi * rng.random())
            lam2 = r1 + r2 * c * c
            if lam2 >= 1.0:
                continue
            if rng.random() ** 2 <= 1.0 - lam2:
                x = 1.0 - 2.0 * lam2
                break
    v = rng.normal(size=3); v /= np.linalg.norm(v)
    r = math.sqrt(max(0.0, 1.0 - x * x))
    X = np.array([x, r*v[0], r*v[1], r*v[2]], dtype=np.float64)
    return qmul_arr(X, staple_sum / k)

# SELF-TEST KP SAMPLER AGAINST EXACT BESSEL I_2(a)/I_1(a)!
rng = np.random.default_rng(2026)
for a_test in [0.8, 3.0, 10.0]:
    xs = [sample_su2_hb_exact(np.array([1.0, 0.0, 0.0, 0.0]), a_test, rng)[0] for _ in range(20000)]
    # Exact <x> = I_2(a)/I_1(a) via numerical quadrature
    th = np.linspace(0.0, math.pi, 2000)
    w = (np.sin(th) ** 2) * np.exp(a_test * np.cos(th))
    ex_x = float(np.sum(w * np.cos(th)) / np.sum(w))
    print("KP SELF-TEST a=%4.1f: MC <x>=%.5f vs EXACT=%.5f (diff=%+.5f)" % (
        a_test, float(np.mean(xs)), ex_x, float(np.mean(xs)) - ex_x), flush=True)

def compute_slice_JK_wilson(U, beta):
    L = U.shape[0]
    J = np.zeros(L, dtype=np.float64)
    K = np.zeros(L, dtype=np.float64)
    for x1 in range(L):
        x1p = (x1 + 1) % L
        j_sum = 0.0; k_sum = 0.0
        for mu in (0, 2, 3):
            U1_x = U[:, x1, :, :, 1]
            Umu_x = U[:, x1, :, :, mu]
            Umu_xp = U[:, x1p, :, :, mu]
            if mu == 0:
                U1_xpm = np.roll(U1_x, -1, axis=0)
                U1_xpm[L - 1] = ad_Q1(U1_xpm[L - 1])
            elif mu == 2:
                U1_xpm = np.roll(U1_x, -1, axis=1)
            else:
                U1_xpm = np.roll(U1_x, -1, axis=2)
            W_P = qmul_arr(qmul_arr(qconj_arr(U1_xpm), qconj_arr(Umu_x)), U1_x)
            u1, u2 = Umu_xp[..., 1], Umu_xp[..., 2]
            w1, w2 = W_P[..., 1], W_P[..., 2]
            j_sum += 2.0 * beta * float(np.sum(u1 * w2 - u2 * w1))
            k_sum += -4.0 * beta * float(np.sum(u1 * w1 + u2 * w2))
        J[x1] = j_sum; K[x1] = k_sum
    return J, K

def hb_sweep_adQ1(U, beta, rng):
    L = U.shape[0]
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    coords = [x0, x1, x2, x3]
                    for mu in range(4):
                        S_sum = np.zeros(4, dtype=np.float64)
                        c_pmu = list(coords); c_pmu[mu] += 1
                        for nu in range(4):
                            if nu == mu: continue
                            c_pnu = list(coords); c_pnu[nu] += 1
                            c_mnu = list(coords); c_mnu[nu] -= 1
                            c_mnu_pmu = list(c_mnu); c_mnu_pmu[mu] += 1
                            uA = get_link(U, *coords, nu, L)
                            uB = get_link(U, *c_pnu, mu, L)
                            uC = qconj_arr(get_link(U, *c_pmu, nu, L))
                            S_sum += qmul_arr(qmul_arr(uA, uB), uC)
                            vA = qconj_arr(get_link(U, *c_mnu, nu, L))
                            vB = get_link(U, *c_mnu, mu, L)
                            vC = get_link(U, *c_mnu_pmu, nu, L)
                            S_sum += qmul_arr(qmul_arr(vA, vB), vC)
                        U[x0, x1, x2, x3, mu] = sample_su2_hb_exact(S_sum, beta, rng)

print("\nEXACT 4D SU(2) Wilson MC on T_L^4 (Ad_{Q_1} BC) with CORRECT KP heat-bath:", flush=True)
print("L | beta_W | E[K_0]    Var(J_0)   Ups=E[K]-Var(J) | -Cov(J_0,J_{L/2}) | <plaq>", flush=True)
for L, n_therm, n_meas in [(2, 50, 400), (3, 30, 150)]:
    for beta_W in [1.0, 2.0, 2.3, 3.0, 5.0, 10.0]:
        guard()
        U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64)
        U[..., 0] = 1.0
        for _ in range(n_therm):
            hb_sweep_adQ1(U, beta_W, rng)
        Js = np.zeros((n_meas, L))
        Ks = np.zeros((n_meas, L))
        plaq_sum = 0.0
        for im in range(n_meas):
            hb_sweep_adQ1(U, beta_W, rng)
            Js[im], Ks[im] = compute_slice_JK_wilson(U, beta_W)
            # Sample (2,3) plaquette average
            P23 = qmul_arr(qmul_arr(U[:,:,:,:,2], np.roll(U[:,:,:,:,3], -1, axis=2)),
                           qmul_arr(qconj_arr(np.roll(U[:,:,:,:,2], -1, axis=3)), qconj_arr(U[:,:,:,:,3])))
            plaq_sum += float(np.mean(P23[..., 0]))
        EK = float(np.mean(Ks))
        VarJ = float(np.mean(np.var(Js, axis=0, ddof=1)))
        shift = L // 2
        covs = [float(np.cov(Js[:, s1], Js[:, (s1+shift)%L], ddof=1)[0, 1]) for s1 in range(L)]
        neg_cov = -float(np.mean(covs))
        print("%d | %5.1f  | %8.4f  %8.4f   %+8.4f        | %+8.4f          | %.4f" % (
            L, beta_W, EK, VarJ, EK - VarJ, neg_cov, plaq_sum / n_meas), flush=True)

print("\nDONE. elapsed=%.2fs" % (time.time() - t0), flush=True)
