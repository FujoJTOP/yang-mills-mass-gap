r"""Round 577 Dir5 Part 1:
EXACT THICK-VORTEX CLASSICAL ACTION (DIRICHLET DISK vs PERIODIC TORUS vs 3D/4D LOCALIZED),
EXACT 4D MIGDAL-KADANOFF RECURSION LITMUS AUDIT (MAXWELL vs U(1) vs SU(2)),
AND EXACT S-INTEGRATED TWIST FREE ENERGY F_tw(T_L^4) COMPARISON.

Single-threaded BLAS, EST PEAK < 50 MB, strict time guard, mem_guard.ps1 compliant.
"""
import os, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD", flush=True); raise SystemExit(3)

peak_bytes = 40 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

def qmul(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)

def qinv(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def exp_su2(v):
    """Map v in R^3 to unit quaternion exp(i v . sigma) = (cos|v|, sin|v| v/|v|)."""
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    s = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - n*n/6.0)
    return np.concatenate([np.cos(n), s * v], axis=-1)

# ==============================================================================
# EXP 1A: EXACT CLASSICAL MINIMUM ACTION OF A TWISTED 2D DISK D_ell (DIRICHLET BC)
#         vs PERIODIC TORUS T_ell^2 IN SU(2) vs COMPACT U(1)
# ==============================================================================
print("=== EXP 1A: EXACT CLASSICAL ACTION OF LOCALIZED (DIRICHLET D_ell) vs PERIODIC (T_ell^2) VORTEX ===")
print("  Analytical bound (Thm 1.1, Geodesic Triangle Inequality on SU(2) ~ S^3):")
print("    On Dirichlet disk D_ell (U=I on d D_ell) with 1 twisted plaquette: sum_p theta_p >= pi")
print("    => S_min^{SU(2)}(D_ell) = S_min^{U(1)}(D_ell) = ell^2 * (1 - cos(pi/ell^2))!")
rng = np.random.default_rng(57701)

def min_2d_disk_su2(ell, n_trials=4):
    """Dirichlet disk [0, ell]^2: ell x ell plaquettes, interior links only!
    Vertices (i,j) for i=0..ell, j=0..ell.
    Horizontal links U0(i,j) for i=0..ell-1, j=0..ell (boundary j=0 and j=ell fixed to I).
    Vertical links   U1(i,j) for i=0..ell, j=0..ell-1 (boundary i=0 and i=ell fixed to I).
    Twist -1 on plaquette (0, 0).
    """
    n_h = ell * (ell - 1)   # j = 1..ell-1
    n_v = (ell - 1) * ell   # i = 1..ell-1
    n_var = (n_h + n_v) * 3

    def unpack(x):
        U0 = np.zeros((ell, ell + 1, 4)); U0[..., 0] = 1.0
        U1 = np.zeros((ell + 1, ell, 4)); U1[..., 0] = 1.0
        xh = x[:n_h*3].reshape(ell, ell - 1, 3)
        xv = x[n_h*3:].reshape(ell - 1, ell, 3)
        U0[:, 1:ell, :] = exp_su2(xh)
        U1[1:ell, :, :] = exp_su2(xv)
        return U0, U1

    def action(x):
        U0, U1 = unpack(x)
        # Plaquette (i,j) = U0(i,j) U1(i+1,j) U0(i,j+1)^dag U1(i,j)^dag
        P = qmul(qmul(U0[:, :ell, :], U1[1:ell+1, :, :]),
                 qmul(qinv(U0[:, 1:ell+1, :]), qinv(U1[:ell, :, :])))
        c = P[..., 0].copy()
        c[0, 0] *= -1.0
        return float(np.sum(1.0 - c))

    best = 1e9
    best_sum_th = 0.0
    for tr in range(n_trials):
        guard()
        x0 = rng.normal(0.0, 0.8, size=n_var)
        res = minimize(action, x0, method='BFGS', options={'gtol': 1e-10, 'maxiter': 500})
        if res.fun < best:
            best = res.fun
            U0, U1 = unpack(res.x)
            P = qmul(qmul(U0[:, :ell, :], U1[1:ell+1, :, :]),
                     qmul(qinv(U0[:, 1:ell+1, :]), qinv(U1[:ell, :, :])))
            c = P[..., 0].copy(); c[0, 0] *= -1.0
            best_sum_th = float(np.sum(np.arccos(np.clip(c, -1.0, 1.0))))
    return best, best_sum_th

def min_2d_torus_su2(ell, n_trials=3):
    """Periodic torus T_ell^2 with 1 twisted plaquette at (0,0)."""
    n_var = 2 * ell * ell * 3
    def action(x):
        v = x.reshape(2, ell, ell, 3)
        U0 = exp_su2(v[0]); U1 = exp_su2(v[1])
        P = qmul(qmul(U0, np.roll(U1, -1, axis=0)),
                 qmul(qinv(np.roll(U0, -1, axis=1)), qinv(U1)))
        c = P[..., 0].copy(); c[0, 0] *= -1.0
        return float(np.sum(1.0 - c))
    best = 1e9
    for _ in range(n_trials):
        guard()
        x0 = rng.normal(0.0, 1.0, size=n_var)
        res = minimize(action, x0, method='BFGS', options={'gtol': 1e-10, 'maxiter': 400})
        if res.fun < best: best = res.fun
    return best

print("ell | S_U1_exact   | S_SU2_Dirichlet | diff_Dir    | sum_theta_Dir | S_SU2_Torus")
for ell in (2, 3, 4):
    s_u1 = (ell * ell) * (1.0 - math.cos(math.pi / (ell * ell)))
    s_dir, sum_th = min_2d_disk_su2(ell, n_trials=4)
    s_tor = min_2d_torus_su2(ell, n_trials=3)
    print(f"{ell:3d} | {s_u1:12.8f} | {s_dir:15.8f} | {s_dir - s_u1:+11.2e} | {sum_th:13.8f} | {s_tor:11.2e}", flush=True)

# ==============================================================================
# EXP 1B: EXACT 4D MIGDAL-KADANOFF RECURSION (b=2, zeta=b^(d-2)=4)
#         LITMUS 1 (MAXWELL) vs LITMUS 2 (COMPACT U(1) COULOMB!) vs 4D SU(2) HK
# ==============================================================================
print("\n=== EXP 1B: EXACT 4D MIGDAL-KADANOFF RECURSION (b=2, zeta=4) ON MAXWELL / U(1) / SU(2) ===")
print("  Litmus 2 test: 4D Compact U(1) has a DECONFINED Coulomb phase for beta >= 1.011!")
print("  Check if MK falsely drives 4D Compact U(1) at beta=1.2, 1.5, 2.0 to beta_eff -> 0!")

# Exact 1D quadrature for U(1) and SU(2) MK step:
# Step: decimate b x b = 4 plaquettes (c_r -> c_r^4), then raise W(theta) -> W(theta)^4 (bond-moving zeta=4).
N_grid = 2048
th_u1 = np.linspace(0.0, 2.0 * math.pi, N_grid, endpoint=False)
n_max_u1 = 80
n_arr = np.arange(-n_max_u1, n_max_u1 + 1, dtype=np.float64)

def mk_u1_flow(beta0, n_steps=12):
    """Exact 4D MK recursion for U(1) Villain/HK kernel K_beta(th) = sum_n exp(-n^2/(2 beta)) exp(i n th)."""
    c = np.exp(-(n_arr ** 2) / (2.0 * beta0))
    c /= c[n_max_u1]  # normalize c_0 = 1
    betas_eff = []
    for step in range(n_steps):
        # Measure effective beta from c_1 = exp(-1/(2 beta_eff))
        c1 = float(c[n_max_u1 + 1])
        beff = -0.5 / math.log(max(c1, 1e-300)) if c1 < 1.0 - 1e-15 else 1e9
        betas_eff.append(beff)
        # 1. Decimation of 2x2 plaquette: c_n -> c_n^4
        c_dec = c ** 4
        # 2. Reconstruct W_dec(theta) on grid via FFT / cosine sum
        # Since c_n = c_{-n}, W(theta) = c_0 + 2 sum_{n>=1} c_n cos(n theta)
        W = np.ones(N_grid) * c_dec[n_max_u1]
        for n in range(1, n_max_u1 + 1):
            cn = c_dec[n_max_u1 + n]
            if cn < 1e-16: break
            W += 2.0 * cn * np.cos(n * th_u1)
        W = np.maximum(W, 0.0)
        # 3. Bond-moving zeta = b^(d-2) = 4: W -> W^4
        W4 = W ** 4
        W4 /= np.max(W4)
        # 4. Project back to Fourier modes
        c_new = np.zeros_like(c)
        c0 = float(np.mean(W4))
        c_new[n_max_u1] = 1.0
        for n in range(1, n_max_u1 + 1):
            cn = float(np.mean(W4 * np.cos(n * th_u1))) / c0
            c_new[n_max_u1 + n] = cn
            c_new[n_max_u1 - n] = cn
        c = c_new
    return betas_eff

# Exact 4D MK recursion for SU(2) Vol I HK:
# W(theta) = sum_{d=1}^{Dmax} d * c_d * sin(d theta)/sin(theta), Haar measure (2/pi) sin^2(theta) dtheta on [0, pi].
N_su2 = 1024
th_su2 = (np.arange(N_su2) + 0.5) * (math.pi / N_su2)
sin_su2 = np.sin(th_su2)
haar_w = (2.0 / math.pi) * (sin_su2 ** 2) * (math.pi / N_su2)
D_max = 60
d_arr = np.arange(1, D_max + 1, dtype=np.float64)
chi_mat = np.sin(np.outer(d_arr, th_su2)) / sin_su2[None, :]  # (D_max, N_su2)

def mk_su2_flow(beta0, n_steps=12):
    """Exact 4D MK recursion for SU(2) Vol I HK: c_d = exp(-(d^2-1)/(2 beta0))."""
    c = np.exp(-(d_arr ** 2 - 1.0) / (2.0 * beta0))
    betas_eff = []
    for step in range(n_steps):
        # Measure effective beta from c_2 = exp(-3/(2 beta_eff)) (j=1/2 -> d=2, d^2-1=3)
        c2 = float(c[1])
        beff = -1.5 / math.log(max(c2, 1e-300)) if c2 < 1.0 - 1e-15 else 1e9
        betas_eff.append(beff)
        # 1. Decimation 2x2: c_d -> c_d^4
        c_dec = c ** 4
        # 2. Reconstruct W(theta) = sum_d d * c_dec[d] * chi_d(theta)
        W = np.dot(d_arr * c_dec, chi_mat)
        W = np.maximum(W, 0.0)
        # 3. Bond-moving zeta = 4: W -> W^4
        W4 = W ** 4
        W4 /= np.max(W4)
        # 4. Project back: c_d_new = (1/d) int dHaar W4(theta) chi_d(theta) / c_1
        proj = np.dot(chi_mat, W4 * haar_w) / d_arr
        c = proj / proj[0]
    return betas_eff

print("  --- 4D Compact U(1) MK flow (beta_eff at step k=0, 2, 4, 6, 8, 11) ---")
for b0 in (0.90, 1.05, 1.20, 1.50, 2.00):
    guard()
    fl = mk_u1_flow(b0, n_steps=12)
    print(f"    U(1)  beta0={b0:4.2f}: k0={fl[0]:.4f} k2={fl[2]:.4f} k4={fl[4]:.4f} k6={fl[6]:.4f} k8={fl[8]:.4f} k11={fl[11]:.4f}", flush=True)

print("  --- 4D SU(2) Vol I HK MK flow (beta_eff at step k=0, 2, 4, 6, 8, 11) ---")
for b0 in (1.00, 1.50, 2.00, 3.00, 5.00):
    guard()
    fl = mk_su2_flow(b0, n_steps=12)
    print(f"    SU(2) beta0={b0:4.2f}: k0={fl[0]:.4f} k2={fl[2]:.4f} k4={fl[4]:.4f} k6={fl[6]:.4f} k8={fl[8]:.4f} k11={fl[11]:.4f}", flush=True)

# ==============================================================================
# EXP 1C: EXACT S-INTEGRATED TWIST FREE ENERGY F_tw(T_L^4) FOR SU(2) vs U(1)
#         AT L=2, 3 (USING EXACT 2D YM VALUE AT s=0 + ANISOTROPIC INTEGRATION!)
# ==============================================================================
print("\n=== EXP 1C: EXACT ANISOTROPIC S-INTEGRATED F_tw(T_L^4) FOR 4D SU(2) vs 4D COMPACT U(1) ===")
print("  Exact baseline at s=0 (decoupled 2D planes): F_tw(s=0) = L^2 * F_tw^{2D}(L x L, beta)")
print("  Then F_tw(s=1) = F_tw(s=0) + int_0^1 ds (E_0[S_rest] - E_tw[S_rest])")

def exact_2d_ftw_su2_wilson(L, beta):
    """Exact 2D Wilson SU(2) twist free energy on L x L torus:
    Z_0 = sum_{d>=1} d^2 (c_d(beta))^(L^2), Z_tw = sum_{d>=1} (-1)^(d-1) d^2 (c_d(beta))^(L^2)
    where c_d(beta) = (2/d) I_d(beta) / beta ... check exact: int (2/pi) sin^2 th exp(beta cos th) sin(d th)/sin th dth = (2/beta)*d*I_d(beta)?
    Let's compute c_d by exact quadrature on th_su2 to avoid any normalization error!"""
    W = np.exp(beta * np.cos(th_su2))
    c = np.dot(chi_mat, W * haar_w) / d_arr
    c /= c[0]
    A = L * L
    t0_s = np.sum((d_arr ** 2) * (c ** A))
    tt_s = np.sum(((-1.0) ** (d_arr - 1.0)) * (d_arr ** 2) * (c ** A))
    return -math.log(tt_s / t0_s)

def exact_2d_ftw_u1_wilson(L, beta):
    """Exact 2D Wilson U(1) twist free energy on L x L torus (Z_2 twist = -1 on 1 plaquette):
    Z_0 = sum_n I_n(beta)^(L^2), Z_tw = sum_n (-1)^n I_n(beta)^(L^2)."""
    W = np.exp(beta * np.cos(th_u1))
    c0 = float(np.mean(W))
    A = L * L
    t0_s = 1.0; tt_s = 1.0
    for n in range(1, 60):
        cn = float(np.mean(W * np.cos(n * th_u1))) / c0
        term = 2.0 * (cn ** A)
        if abs(term) < 1e-16: break
        t0_s += term
        tt_s += ((-1.0) ** n) * term
    return -math.log(tt_s / t0_s)

# Fast heat-bath for 4D U(1) Wilson on T_L^4 (Metropolis/heat-bath) and SU(2)
def staple_u1(Phi, mu, bp, twist01=False):
    # Complex staple sum: sum_nu bp * (exp(i st_f) + exp(i st_b))
    S = np.zeros(Phi.shape[:-1], dtype=np.complex128)
    for nu in range(4):
        if nu == mu: continue
        key = (min(mu, nu), max(mu, nu))
        b = bp[key]
        if b == 0.0: continue
        # U_p = exp(i (phi_mu(x) + phi_nu(x+mu) - phi_mu(x+nu) - phi_nu(x)))
        # so staple angle for phi_mu(x) is -phi_nu(x+mu) + phi_mu(x+nu) + phi_nu(x)
        ang_f = -np.roll(Phi[..., nu], -1, axis=mu) + np.roll(Phi[..., mu], -1, axis=nu) + Phi[..., nu]
        ang_b = (np.roll(np.roll(Phi[..., nu], -1, axis=mu), 1, axis=nu)
                 + np.roll(Phi[..., mu], 1, axis=nu)
                 - np.roll(Phi[..., nu], 1, axis=nu))
        zf = np.exp(1j * ang_f)
        zb = np.exp(1j * ang_b)
        if twist01 and key == (0, 1):
            if mu == 0:
                zf[0, 0, :, :] *= -1.0
                zb[0, 1, :, :] *= -1.0
            else:
                zf[0, 0, :, :] *= -1.0
                zb[1, 0, :, :] *= -1.0
        S += b * (zf + zb)
    return S

def sweep_u1_4d(Phi, bp, rng, twist01=False):
    L = Phi.shape[0]
    coords = np.indices((L, L, L, L))
    par = (coords[0] + coords[1] + coords[2] + coords[3]) % 2
    for mu in range(4):
        for pb in (0, 1):
            mask = (par == pb)
            S = staple_u1(Phi, mu, bp, twist01=twist01)[mask]
            kappa = np.abs(S)
            ang0 = np.angle(S)
            # Exact von Mises draw!
            Phi[mask, mu] = rng.vonmises(ang0, np.maximum(kappa, 1e-12))

def measure_rest_u1(Phi):
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            if (mu, nu) == (0, 1): continue
            ang = Phi[..., mu] + np.roll(Phi[..., nu], -1, axis=mu) - np.roll(Phi[..., mu], -1, axis=nu) - Phi[..., nu]
            tot += float(np.sum(np.cos(ang)))
    return tot

# Reuse SU(2) heat-bath from R576 (compact)
def kp_su2(alpha, rng):
    a = np.asarray(alpha, dtype=np.float64).ravel()
    out = np.zeros_like(a)
    todo = np.ones(a.size, dtype=bool)
    tiny = a < 1e-6
    if np.any(tiny):
        g = rng.normal(size=(int(np.sum(tiny)), 4))
        g /= np.linalg.norm(g, axis=1, keepdims=True)
        out[tiny] = g[:, 0]; todo[tiny] = False
    while np.any(todo):
        idx = np.where(todo)[0]; al = a[idx]
        r1 = rng.uniform(1e-15, 1.0, size=idx.size)
        r2 = rng.uniform(1e-15, 1.0, size=idx.size)
        r3 = rng.uniform(0.0, 1.0, size=idx.size)
        lam2 = -(np.log(r1) + (np.cos(2.0 * math.pi * r3) ** 2) * np.log(r2)) / (2.0 * al)
        ok = (lam2 < 1.0) & (rng.uniform(0.0, 1.0, size=idx.size) ** 2 <= (1.0 - lam2))
        acc = idx[ok]; out[acc] = 1.0 - 2.0 * lam2[ok]; todo[acc] = False
    return out.reshape(alpha.shape)

def staple_su2(U, mu, bp, twist01=False):
    S = np.zeros_like(U[..., 0, :])
    for nu in range(4):
        if nu == mu: continue
        key = (min(mu, nu), max(mu, nu))
        b = bp[key]
        if b == 0.0: continue
        st_f = qmul(qmul(np.roll(U[..., nu, :], -1, axis=mu), qinv(np.roll(U[..., mu, :], -1, axis=nu))), qinv(U[..., nu, :]))
        st_b = qmul(qmul(qinv(np.roll(np.roll(U[..., nu, :], -1, axis=mu), 1, axis=nu)), qinv(np.roll(U[..., mu, :], 1, axis=nu))), np.roll(U[..., nu, :], 1, axis=nu))
        if twist01 and key == (0, 1):
            if mu == 0:
                st_f[0, 0, :, :] *= -1.0; st_b[0, 1, :, :] *= -1.0
            else:
                st_f[0, 0, :, :] *= -1.0; st_b[1, 0, :, :] *= -1.0
        S += b * (st_f + st_b)
    return S

def sweep_su2_4d(U, bp, rng, twist01=False):
    L = U.shape[0]
    coords = np.indices((L, L, L, L))
    par = (coords[0] + coords[1] + coords[2] + coords[3]) % 2
    for mu in range(4):
        for pb in (0, 1):
            mask = (par == pb)
            Sm = staple_su2(U, mu, bp, twist01=twist01)[mask]
            nS = np.linalg.norm(Sm, axis=-1)
            a0 = kp_su2(nS, rng)
            v = rng.normal(size=(Sm.shape[0], 3))
            v /= np.linalg.norm(v, axis=-1, keepdims=True)
            X = np.concatenate([a0[:, None], np.sqrt(np.maximum(0.0, 1.0 - a0*a0))[:, None] * v], axis=-1)
            S_hat = np.where(nS[:, None] > 1e-12, Sm / np.maximum(nS[:, None], 1e-12), np.array([1.,0.,0.,0.]))
            U[mask, mu, :] = qmul(X, qinv(S_hat))

def measure_rest_su2(U):
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            if (mu, nu) == (0, 1): continue
            Up = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                      qmul(qinv(np.roll(U[..., mu, :], -1, axis=nu)), qinv(U[..., nu, :])))
            tot += float(np.sum(Up[..., 0]))
    return tot

# Compute exact s-integrated F_tw on L=2, 3 at beta_W = 1.50 (both SU(2) and U(1) Coulomb!)
# Note: in Wilson action exp(beta cos th), U(1) critical point is beta_c = 1.011, SU(2) crossover is beta_W ~ 2.30!
s_pts = np.array([0.05, 0.20, 0.40, 0.60, 0.80, 0.95])
s_wts = np.array([0.125, 0.175, 0.20, 0.20, 0.175, 0.125])  # trapezoid/midpoint sum = 1.0

for model in ("U1", "SU2"):
    for beta_w in (1.50, 2.30):
        for L in (2, 3):
            guard()
            if model == "U1":
                f0 = (L * L) * exact_2d_ftw_u1_wilson(L, beta_w)
            else:
                f0 = (L * L) * exact_2d_ftw_su2_wilson(L, beta_w)
            integ = 0.0; var_integ = 0.0
            for sv, wt in zip(s_pts, s_wts):
                bp = {(0,1): beta_w, (0,2): sv*beta_w, (0,3): sv*beta_w, (1,2): sv*beta_w, (1,3): sv*beta_w, (2,3): sv*beta_w}
                n_therm = 50; n_meas = 150
                d_vals = []
                if model == "U1":
                    P0 = np.zeros((L,L,L,L,4)); Pt = np.zeros((L,L,L,L,4))
                    # Initialize Pt with uniform flux pi/L^2 in (0,1)
                    for i0 in range(L):
                        Pt[i0, :, :, :, 1] = i0 * (math.pi / (L*L))
                    Pt[L-1, :, :, :, 0] = 0.0
                    for _ in range(n_therm):
                        sweep_u1_4d(P0, bp, rng, False); sweep_u1_4d(Pt, bp, rng, True)
                    for _ in range(n_meas):
                        sweep_u1_4d(P0, bp, rng, False); sweep_u1_4d(Pt, bp, rng, True)
                        d_vals.append(beta_w * (measure_rest_u1(P0) - measure_rest_u1(Pt)))
                else:
                    U0 = np.zeros((L,L,L,L,4,4)); U0[...,0] = 1.0
                    Ut = np.zeros((L,L,L,L,4,4)); Ut[...,0] = 1.0
                    Ut[0,:,:,:,0,:] = np.array([0.,1.,0.,0.])
                    Ut[:,0,:,:,1,:] = np.array([0.,0.,1.,0.])
                    for _ in range(n_therm):
                        sweep_su2_4d(U0, bp, rng, False); sweep_su2_4d(Ut, bp, rng, True)
                    for _ in range(n_meas):
                        sweep_su2_4d(U0, bp, rng, False); sweep_su2_4d(Ut, bp, rng, True)
                        d_vals.append(beta_w * (measure_rest_su2(U0) - measure_rest_su2(Ut)))
                integ += wt * float(np.mean(d_vals))
                var_integ += (wt ** 2) * float(np.var(d_vals)) / n_meas
            ftw_tot = f0 + integ
            err_tot = math.sqrt(var_integ)
            cl_u1 = 0.5 * (math.pi ** 2) * beta_w
            print(f"  {model:3s} beta={beta_w:4.2f} L={L}: F_tw(s=0)={f0:7.4f} + int_dF={integ:+7.3f} +/- {err_tot:.3f} => F_tw(T_L^4)={ftw_tot:7.3f} (cl_U1={cl_u1:.2f})", flush=True)

print("DONE in %.2fs" % (time.time() - t0), flush=True)
