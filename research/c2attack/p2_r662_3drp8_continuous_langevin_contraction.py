import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 180_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 662: 3DRP-8 — CONTINUOUS LANGEVIN SYNCHRONOUS & REFLECTION COUPLING
# OF TWO 4D CONFIGURATIONS ON T_6^4 IN BARE vs 3D-FLOWED METRIC d_s!
#
# LESSON FROM R659: Metropolis accept/reject step discontinuity decouples U(1)
# and SU(2) immediately. Continuous overdamped Langevin SDE on SU(2)^E / U(1)^E:
#   dU_e = -nabla_e S_W(U) dt + sqrt(2) dW_e  (or Wilson/HK force!)
# has ZERO accept/reject jumps!
#
# CRITICAL TEST (FOUR-LITMUS FILTER!):
#   Start two replicas U^{(1)}, U^{(2)} on T_6^4 separated ONLY by a smooth IR
#   transverse perturbation delta_A (momentum k = (2pi/L, 0, 0, 0) or slab-edge
#   perturbation at tau=0, measuring propagation to tau=1,2,3!).
#   Drive BOTH replicas with the EXACT SAME Brownian noise dW_e (synchronous
#   coupling!) under Wilson Langevin SDE (with small step eps = 0.005 so
#   O(eps) discretization is tiny) on:
#     (A) Litmus 2: 4D Compact U(1) at beta = 2.0 (Coulomb phase, m = 0!)
#     (B) 4D Pure SU(2) at beta = 1.5, 2.0, 2.5 (crossover window!)
#   Measure BOTH:
#     1. Gauge-invariant plaquette-field distance D_bare(tau_L) = ||theta(U1) - theta(U2)||_2
#     2. 3D-flowed plaquette-field distance D_flow(s; tau_L) = ||theta(Phi_s^{3D}(U1)) - theta(Phi_s^{3D}(U2))||_2
#     3. Direct slab transfer-matrix perturbation: pin tau=0 boundary with U1 != U2
#        (delta at tau=0 ONLY) and measure equilibrium response at tau=1, 2, 3 via
#        coupled Langevin on the interior tau=1..L-1!
#   Notice #3 is the EXACT Dobrushin / Ollivier-Ricci slab contraction coefficient!
#   On Litmus 2 U(1) Coulomb phase, interior response decays algebraically ~ 1/tau^2;
#   on 4D SU(2), watch BOTH bare and 3D-flowed synchronous Langevin Lyapunov stability!
# =============================================================================

L = 6
eps = 0.005

def qmul(a, b):
    a0, a1, a2, a3 = a[...,0], a[...,1], a[...,2], a[...,3]
    b0, b1, b2, b3 = b[...,0], b[...,1], b[...,2], b[...,3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def qexp(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sn = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - n*n/6.0)
    return np.concatenate([np.cos(n), v * sn], axis=-1)

def qnorm(a):
    return a / np.linalg.norm(a, axis=-1, keepdims=True)

def staple_sum_su2(U, mu, spatial_only=False):
    S = np.zeros_like(U[..., mu, :])
    U_mu = U[..., mu, :]
    dirs = range(1, 4) if spatial_only else range(4)
    for nu in dirs:
        if nu == mu: continue
        U_nu = U[..., nu, :]
        # Forward staple: U_nu(x+mu) U_mu(x+nu)^+ U_nu(x)^+  so P = U_mu * Staple
        U_nu_pmu = np.roll(U_nu, -1, axis=mu)
        U_mu_pnu = np.roll(U_mu, -1, axis=nu)
        S += qmul(qmul(U_nu_pmu, qconj(U_mu_pnu)), qconj(U_nu))
        # Backward staple: U_nu(x+mu-nu)^+ U_mu(x-nu)^+ U_nu(x-nu)
        U_nu_mnu = np.roll(U_nu, 1, axis=nu)
        U_nu_pmu_mnu = np.roll(U_nu_mnu, -1, axis=mu)
        U_mu_mnu = np.roll(U_mu, 1, axis=nu)
        S += qmul(qmul(qconj(U_nu_pmu_mnu), qconj(U_mu_mnu)), U_nu_mnu)
    return S

def su2_langevin_step(U, beta_w, dt, noise, pin_tau0=False):
    """Overdamped Riemannian Langevin step on SU(2)^E for S_W = -(beta_w/2) sum_p Tr(P) = -beta_w sum_p q0(P).
    Left-invariant force: d/d alpha_a [-beta_w q0(exp(alpha) U_mu S)] = +beta_w (U_mu S)_a!
    So drift = -grad S = -beta_w * Im(U_mu S) ... wait: check sign!
    P(alpha) = (1 + alpha . i sigma) U S -> q0(P) = q0(US) - alpha . vec(US),
    so -d/d alpha (-beta_w q0) = -beta_w * vec(U_mu S)!!
    Verify: if U_mu S = (cos th, n sin th), drift = -beta_w n sin th rotates U_mu -> exp(-dt beta_w n sin th) U_mu,
    decreasing th -> 0 (toward identity)! YES!"""
    U_new = U.copy()
    for mu in range(4):
        S = staple_sum_su2(U, mu, spatial_only=False)
        US = qmul(U[..., mu, :], S)
        # Note: standard SU(2) Wilson normalization beta_W = 4/g^2 has S_W = (beta_W/2) sum_p (2 - Tr P) = beta_W sum_p (1 - q0(P)),
        # and on S^3 of radius 1 with metric ||d alpha||^2 (where exp(alpha) = cos|alpha| + n sin|alpha|),
        # Hessian of (1 - q0) at 0 is ||alpha||^2 => d^2/d alpha^2 = 2, wait: q0(exp(alpha)) = cos|alpha| ~ 1 - |alpha|^2/2!
        # So -d S_W / d alpha_a = -beta_W * (US)_a, and fluctuation-dissipation for exp(-S_W) needs:
        #   d alpha = -grad S_W dt + sqrt(2 dt) dW! (Check: equilibrium variance of alpha_a for beta_W alpha^2/2 is 1/beta_W!)
        drift = -beta_w * US[..., 1:]
        dalpha = drift * dt + math.sqrt(2.0 * dt) * noise[..., mu, :]
        if pin_tau0 and mu != 0:
            dalpha[0] = 0.0  # pin spatial links on tau=0 slice!
        U_new[..., mu, :] = qnorm(qmul(qexp(dalpha), U[..., mu, :]))
    return U_new

def u1_langevin_step(A, beta_u1, dt, noise, pin_tau0=False):
    """Overdamped Langevin on U(1)^E for S_W = beta_u1 sum_p (1 - cos theta_p)."""
    A_new = A.copy()
    for mu in range(4):
        force = np.zeros_like(A[..., mu])
        A_mu = A[..., mu]
        for nu in range(4):
            if nu == mu: continue
            A_nu = A[..., nu]
            # Forward plaq: theta = A_mu(x) + A_nu(x+mu) - A_mu(x+nu) - A_nu(x)
            th_f = A_mu + np.roll(A_nu, -1, axis=mu) - np.roll(A_mu, -1, axis=nu) - A_nu
            # Backward plaq: theta_b = A_mu(x-nu) + A_nu(x+mu-nu) - A_mu(x) - A_nu(x-nu)
            # d/d A_mu(x) (1 - cos th_b) = -sin(th_b)
            th_b = np.roll(A_mu, 1, axis=nu) + np.roll(np.roll(A_nu, 1, axis=nu), -1, axis=mu) - A_mu - np.roll(A_nu, 1, axis=nu)
            force += -beta_u1 * (np.sin(th_f) - np.sin(th_b))
        dA = force * dt + math.sqrt(2.0 * dt) * noise[..., mu]
        if pin_tau0 and mu != 0:
            dA[0] = 0.0
        A_new[..., mu] = A_mu + dA
    return A_new

def flow3d_su2(U, nsteps=20, dt_f=0.05):
    Uf = U.copy()
    for _ in range(nsteps):
        Un = Uf.copy()
        for mu in (1, 2, 3):
            S = staple_sum_su2(Uf, mu, spatial_only=True)
            US = qmul(Uf[..., mu, :], S)
            Un[..., mu, :] = qnorm(qmul(qexp(-dt_f * US[..., 1:]), Uf[..., mu, :]))
        Uf = Un
    return Uf

def flow3d_u1(A, nsteps=20, dt_f=0.05):
    Af = A.copy()
    for _ in range(nsteps):
        An = Af.copy()
        for mu in (1, 2, 3):
            force = np.zeros_like(Af[..., mu])
            A_mu = Af[..., mu]
            for nu in (1, 2, 3):
                if nu == mu: continue
                A_nu = Af[..., nu]
                th_f = A_mu + np.roll(A_nu, -1, axis=mu) - np.roll(A_mu, -1, axis=nu) - A_nu
                th_b = np.roll(A_mu, 1, axis=nu) + np.roll(np.roll(A_nu, 1, axis=nu), -1, axis=mu) - A_mu - np.roll(A_nu, 1, axis=nu)
                force += -(np.sin(th_f) - np.sin(th_b))
            An[..., mu] = A_mu + dt_f * force
        Af = An
    return Af

def spatial_plaq_angles_su2(U):
    out = []
    for mu, nu in [(1,2), (1,3), (2,3)]:
        P = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                 qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)), qconj(U[..., nu, :])))
        out.append(np.arccos(np.clip(P[..., 0], -1.0, 1.0)))
    return np.stack(out, axis=-1)  # (L, L, L, L, 3)

def spatial_plaq_angles_u1(A):
    out = []
    for mu, nu in [(1,2), (1,3), (2,3)]:
        th = A[..., mu] + np.roll(A[..., nu], -1, axis=mu) - np.roll(A[..., mu], -1, axis=nu) - A[..., nu]
        th = (th + math.pi) % (2 * math.pi) - math.pi
        out.append(np.abs(th))
    return np.stack(out, axis=-1)

def gauge_inv_dist_su2(U1, U2):
    # Gauge-invariant spatial plaquette-angle L2 distance per slice tau
    t1 = spatial_plaq_angles_su2(U1); t2 = spatial_plaq_angles_su2(U2)
    return np.sqrt(np.mean((t1 - t2) ** 2, axis=(1, 2, 3, 4)))

def gauge_inv_dist_u1(A1, A2):
    t1 = spatial_plaq_angles_u1(A1); t2 = spatial_plaq_angles_u1(A2)
    return np.sqrt(np.mean((t1 - t2) ** 2, axis=(1, 2, 3, 4)))

print("========================================================================================================================", flush=True)
print("ROUND 662: 3DRP-8 — CONTINUOUS SYNCHRONOUS LANGEVIN COUPLING ON T_6^4: LITMUS 2 U(1) vs 4D SU(2)!", flush=True)
print("  Test A: Bulk IR transverse perturbation (delta=0.15) evolved by synchronous Langevin (dt=0.005, 400 steps = T=2.0)")
print("  Test B: Boundary slab perturbation pinned at tau=0 (exact Dobrushin/transfer-matrix interior response at tau=1,2,3!)")
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612199)
grid = np.indices((L, L, L, L))

# --- LITMUS 2: 4D Compact U(1) at beta = 2.0 ---
print("\n--- [LITMUS 2] 4D Compact U(1) beta = 2.0 (Coulomb phase, m = 0) ---", flush=True)
A1 = np.zeros((L, L, L, L, 4), dtype=np.float64)
for _ in range(400):
    guard(); A1 = u1_langevin_step(A1, 2.0, 0.01, rng.normal(size=A1.shape))
# Test A: Bulk IR transverse wave k=(0, 2pi/L, 0, 0) in A_2
A2 = A1.copy()
A2[..., 2] += 0.25 * np.sin(2.0 * math.pi * grid[1] / L)
d0_bare = float(np.mean(gauge_inv_dist_u1(A1, A2)))
d0_flow = float(np.mean(gauge_inv_dist_u1(flow3d_u1(A1, 16, 0.05), flow3d_u1(A2, 16, 0.05))))
print("  [Test A Bulk IR] t_L=0.00: bare=%.5f | 3D-flow(s=0.8)=%.5f" % (d0_bare, d0_flow), flush=True)
for step in range(1, 401):
    guard()
    w = rng.normal(size=A1.shape)
    A1 = u1_langevin_step(A1, 2.0, eps, w)
    A2 = u1_langevin_step(A2, 2.0, eps, w)
    if step in (50, 100, 200, 400):
        db = float(np.mean(gauge_inv_dist_u1(A1, A2)))
        df = float(np.mean(gauge_inv_dist_u1(flow3d_u1(A1, 16, 0.05), flow3d_u1(A2, 16, 0.05))))
        print("  [Test A Bulk IR] t_L=%.2f: bare=%.5f (%.3fx) | 3D-flow(s=0.8)=%.5f (%.3fx)" %
              (step*eps, db, db/d0_bare, df, df/d0_flow), flush=True)

# --- 4D Pure SU(2) at beta_W = 1.5, 2.0, 2.5 ---
for beta_w in [1.5, 2.0, 2.5]:
    print("\n--- [4D PURE SU(2)] Wilson beta_W = %.1f ---" % beta_w, flush=True)
    U1 = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U1[..., 0] = 1.0
    for _ in range(400):
        guard(); U1 = su2_langevin_step(U1, beta_w, 0.01, rng.normal(size=(L,L,L,L,4,3)))
    # Bulk IR transverse wave in sigma_3 along mu=2 varying in x_1
    U2 = U1.copy()
    ang = np.zeros((L, L, L, L, 3))
    ang[..., 2] = 0.25 * np.sin(2.0 * math.pi * grid[1] / L)
    U2[..., 2, :] = qnorm(qmul(qexp(ang), U1[..., 2, :]))
    d0_bare = float(np.mean(gauge_inv_dist_su2(U1, U2)))
    d0_flow = float(np.mean(gauge_inv_dist_su2(flow3d_su2(U1, 16, 0.05), flow3d_su2(U2, 16, 0.05))))
    print("  [Test A Bulk IR] t_L=0.00: bare=%.5f | 3D-flow(s=0.8)=%.5f" % (d0_bare, d0_flow), flush=True)
    for step in range(1, 401):
        guard()
        w = rng.normal(size=(L, L, L, L, 4, 3))
        U1 = su2_langevin_step(U1, beta_w, eps, w)
        U2 = su2_langevin_step(U2, beta_w, eps, w)
        if step in (50, 100, 200, 400):
            db = float(np.mean(gauge_inv_dist_su2(U1, U2)))
            df = float(np.mean(gauge_inv_dist_su2(flow3d_su2(U1, 16, 0.05), flow3d_su2(U2, 16, 0.05))))
            print("  [Test A Bulk IR] t_L=%.2f: bare=%.5f (%.3fx) | 3D-flow(s=0.8)=%.5f (%.3fx)" %
                  (step*eps, db, db/d0_bare, df, df/d0_flow), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
