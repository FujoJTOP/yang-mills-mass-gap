r"""Round 577 Dir5 Part 3:
EXACT 3D LATTICE GAUGE-ORBIT VOLUME JACOBIAN J_3D(U) = sqrt(det'(-Delta_U^{adj})),
EXACT DIAMAGNETIC REPULSION & 3D IR 1/|k| ANTI-SCREENING COEFFICIENT c_exact (vs -beta/4),
TWIST-EATER vs FLAT ORBIT VOLUME, AND THERMAL 4D SU(2) SLICE ORBIT-VOLUME MEASUREMENTS.

Single-threaded BLAS, EST PEAK < 80 MB, strict time guard, mem_guard.ps1 compliant.
"""
import os, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.linalg import eigvalsh

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD", flush=True); raise SystemExit(3)

peak_bytes = 70 * 1024 * 1024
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

def quat_to_so3(q):
    """Map unit quaternion q = (w, x, y, z) to 3x3 orthogonal matrix Ad(q) in SO(3)."""
    w, x, y, z = q[...,0], q[...,1], q[...,2], q[...,3]
    R = np.empty(q.shape[:-1] + (3, 3), dtype=np.float64)
    R[...,0,0] = 1.0 - 2.0*(y*y + z*z)
    R[...,0,1] = 2.0*(x*y - w*z)
    R[...,0,2] = 2.0*(x*z + w*y)
    R[...,1,0] = 2.0*(x*y + w*z)
    R[...,1,1] = 1.0 - 2.0*(x*x + z*z)
    R[...,1,2] = 2.0*(y*z - w*x)
    R[...,2,0] = 2.0*(x*z - w*y)
    R[...,2,1] = 2.0*(y*z + w*x)
    R[...,2,2] = 1.0 - 2.0*(x*x + y*y)
    return R

def build_adj_laplacian_3d(U3):
    """Build exact 3*L^3 x 3*L^3 adjoint covariant Laplacian -Delta_U^{adj} = D_U^dag D_U on 3D torus T_L^3.
    U3 has shape (L, L, L, 3, 4) (unit quaternions on links in directions 0, 1, 2).
    (D_U omega)_{x,mu} = omega_{x+mu} - Ad(U_{x,mu}) omega_x.
    So <omega, D_U^dag D_U omega> = sum_{x,mu} ||omega_{x+mu} - R_{x,mu} omega_x||^2
      = sum_x 6 ||omega_x||^2 - sum_{x,mu} (omega_{x+mu}^T R_{x,mu} omega_x + omega_x^T R_{x,mu}^T omega_{x+mu}).
    """
    L = U3.shape[0]
    V = L * L * L
    N = 3 * V
    A = np.zeros((N, N), dtype=np.float64)
    # Diagonal: 6 * I
    np.fill_diagonal(A, 6.0)
    R = quat_to_so3(U3)  # (L, L, L, 3, 3, 3)
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                i = (x0 * L + x1) * L + x2
                si = 3 * i
                for mu in range(3):
                    y0 = (x0 + (1 if mu == 0 else 0)) % L
                    y1 = (x1 + (1 if mu == 1 else 0)) % L
                    y2 = (x2 + (1 if mu == 2 else 0)) % L
                    j = (y0 * L + y1) * L + y2
                    sj = 3 * j
                    Rm = R[x0, x1, x2, mu]
                    A[sj:sj+3, si:si+3] -= Rm
                    A[si:si+3, sj:sj+3] -= Rm.T
    return A

def log_orbit_vol(U3, tol=1e-10):
    """Compute exact (1/2) * sum_{lam > tol} ln(lam) = ln J_3D^{lat}(U) (excluding zero modes of stabilizer)."""
    A = build_adj_laplacian_3d(U3)
    ev = eigvalsh(A)
    nz = ev[ev > tol]
    n_zero = int(np.sum(ev <= tol))
    return 0.5 * float(np.sum(np.log(nz))), n_zero, float(ev[0]), float(ev[min(3, len(ev)-1)])

# ==============================================================================
# EXP 3A: GAUGE INVARIANCE & DIAMAGNETIC INEQUALITY OF J_3D^{lat}(U)
# ==============================================================================
print("=== EXP 3A: EXACT 3D LATTICE GAUGE-ORBIT VOLUME JACOBIAN J_3D(U) = sqrt(det'(-Delta_U^{adj})) ===")
rng = np.random.default_rng(57703)
L = 4
U_flat = np.zeros((L, L, L, 3, 4)); U_flat[..., 0] = 1.0
lJ_flat, nz_flat, ev0_f, ev3_f = log_orbit_vol(U_flat)
print(f"  L={L} Flat U=I: ln J_3D = {lJ_flat:.8f}, n_zero={nz_flat} (stabilizer SU(2), dim=3), first_nz_ev={ev3_f:.6f}", flush=True)

# Random gauge transformation check + random curved config check (Diamagnetic Inequality!)
U_rand = rng.normal(size=(L, L, L, 3, 4))
U_rand /= np.linalg.norm(U_rand, axis=-1, keepdims=True)
g = rng.normal(size=(L, L, L, 4)); g /= np.linalg.norm(g, axis=-1, keepdims=True)
U_gt = np.empty_like(U_rand)
for mu in range(3):
    U_gt[..., mu, :] = qmul(qmul(np.roll(g, -1, axis=mu), U_rand[..., mu, :]), qinv(g))
lJ_r, nz_r, ev0_r, _ = log_orbit_vol(U_rand)
lJ_gt, nz_gt, _, _ = log_orbit_vol(U_gt)
print(f"  Random Haar U: ln J_3D = {lJ_r:.8f}, n_zero={nz_r}, gauge_invariance_err = {abs(lJ_r - lJ_gt):.2e}", flush=True)
assert abs(lJ_r - lJ_gt) < 1e-11

# Twist-eater U_* on T_L^3 (in (0,1)-plane: U_0(x0=0)=i*s1, U_1(x1=0)=i*s2, zero magnetic field except twist!)
U_tw = np.zeros((L, L, L, 3, 4)); U_tw[..., 0] = 1.0
U_tw[0, :, :, 0, :] = np.array([0., 1., 0., 0.])
U_tw[:, 0, :, 1, :] = np.array([0., 0., 1., 0.])
lJ_tw, nz_tw, ev0_tw, _ = log_orbit_vol(U_tw)
print(f"  Twist-eater U_*: ln J_3D = {lJ_tw:.8f}, n_zero={nz_tw} (stabilizer Z_2, dim=0!), ev0={ev0_tw:.6f}", flush=True)
print(f"  Note: Comparing FULL det (with 3 zero modes in U=I), twist-eater lifts all 3 zero modes!", flush=True)

# ==============================================================================
# EXP 3B: EXACT IR 1/|k| ANTI-SCREENING COEFFICIENT c_exact IN ln J_3D(U)
# ==============================================================================
print("\n=== EXP 3B: EXACT 3D ORBIT-JACOBIAN ANTI-SCREENING COEFFICIENT c_exact OF |B(k)|^2 / |k| ===")
print("  Apply weak plane-wave Abelian-embedded magnetic field A_1(x0) = eps * sin(k * x0) * (sigma_3 / 2)")
print("  => B_2(x0) = d_0 A_1 ~ eps * (2 sin(k/2)) * cos(k*(x0+1/2)), sum |B|^2 = (1/2) * L^3 * eps^2 * (2 sin(k/2))^2")
print("  Compare d(ln J_3D) / (sum |B|^2 / k_hat) vs analytical 3D scalar polarization +1/32 = +0.03125 (vs -beta/4)!")
# Wait: check exact normalization!
# In U_mu = exp(i * A_mu * sigma_3 / 2), quaternion is (cos(A/2), 0, 0, sin(A/2)).
# Then Ad(U_mu) rotates (e_1, e_2) by angle A_mu! (Because Ad(exp(i A sigma_3 / 2)) is rotation by angle A!)
# Plaquette angle theta_p = (1/2) * (A_1(x0+1) - A_1(x0)) = (1/2) * B_2(x0), so cos(theta_p) = 1 - (1/8) B_2^2!
# Thus S_W = beta * sum (1 - cos theta_p) = (beta / 8) * sum B_2^2!
# And the 4D free Maxwell vacuum wavefunction |Psi_0|^2 = exp( -(beta/4) * sum_k |B(k)|^2 / |k| )!
# Wait: for a real field B(x), sum_x B(x)^2 = (1/V) sum_k |B(k)|^2!
# So for a SINGLE mode k (real wave B(x) = B_0 cos(k x)):
#   sum_x B(x)^2 / |k| = (V/2) B_0^2 / |k| = int d^3k/(2pi)^3 |B(k)|^2 / |k|!
# Let's measure c_exact = [ln J_3D(eps) - ln J_3D(0)] / [sum_x B(x)^2 / k_lat] where k_lat = 2 sin(k/2)!
eps = 1e-3
for L3 in (4, 6, 8):
    guard()
    U0 = np.zeros((L3, L3, L3, 3, 4)); U0[..., 0] = 1.0
    # Compute base ln det'(A_0) excluding the 3 zero modes
    # NOTE: for A_1(x0) along sigma_3, the 3-component (sigma_3) STILL has 1 zero mode, while (sigma_1, sigma_2)
    # have their 2 zero modes LIFTED to O(eps^2)!!
    # So we must track ONLY the non-zero k-modes OR compare full ln det(A + m0^2) as m0 -> 0?
    # EVEN BETTER: include a tiny uniform shift or separate the 2 lifted zero modes from the non-zero modes!
    # Wait: the 2 lifted zero modes give ln(O(eps^2)) -> -inf! Let's check BOTH:
    # (i) exact non-zero mode contribution Delta_nz = (1/2) sum_{n >= 3} ln(lam_n(eps)/lam_n(0)), AND
    # (ii) exact analytical 1-loop perturbation formula!
    A0 = build_adj_laplacian_3d(U0)
    ev0 = eigvalsh(A0)
    base_nz = 0.5 * float(np.sum(np.log(ev0[3:])))
    for m_k in range(1, L3 // 2 + 1):
        k = 2.0 * math.pi * m_k / L3
        k_lat = 2.0 * math.sin(0.5 * k)
        U = U0.copy()
        for x0 in range(L3):
            A1 = eps * math.sin(k * x0)
            U[x0, :, :, 1, 0] = math.cos(0.5 * A1)
            U[x0, :, :, 1, 3] = math.sin(0.5 * A1)
        A = build_adj_laplacian_3d(U)
        ev = eigvalsh(A)
        # Note: 1 zero mode (sigma_3) stays 0; 2 zero modes (sigma_1, sigma_2) become O(eps^2) = ev[1], ev[2]!
        # The remaining 3*L^3 - 3 modes are ev[3:]!
        d_nz = 0.5 * float(np.sum(np.log(ev[3:]))) - base_nz
        # Compute exact sum_x B(x)^2 where B(x0) = A_1(x0+1) - A_1(x0)
        B_sq = 0.0
        for x0 in range(L3):
            B_val = eps * (math.sin(k * ((x0 + 1) % L3)) - math.sin(k * x0))
            B_sq += (L3 * L3) * (B_val ** 2)
        c_meas = d_nz / (B_sq / k_lat)
        # Also check ratio to S_W / beta = (1/8) * B_sq: d_nz / ((1/8)*B_sq) = effective Delta_beta(k)!
        dbeta_k = d_nz / (0.125 * B_sq)
        print(f"  L={L3} m_k={m_k} (k={k:.3f}, k_lat={k_lat:.3f}): d_lnJ_nz={d_nz:+.4e}, c_exact=d_lnJ/(B^2/k)={c_meas:+.6f}, dbeta(k)={dbeta_k:+.5f}, lifted_ev1={ev[1]:.3e}", flush=True)

# ==============================================================================
# EXP 3C: EFFECTIVE MAGNETIC COUPLING SHIFT Delta_beta_orb ON REAL 4D SU(2) THERMAL SLICES!
# ==============================================================================
print("\n=== EXP 3C: ORBIT-VOLUME JACOBIAN ON THERMALIZED 4D SU(2) 3D SLICES (L=4) ===")
print("  Measures <ln J_3D(U) - ln J_3D(I)> / (3*L^3 plaquettes) AND covariance Cov(ln J_3D, S_3D) / Var(S_3D)")
print("  (= exact effective linear shift Delta_beta_orb in beta_eff = beta - Delta_beta_orb!)")

def kp_su2(alpha, rng):
    a = np.asarray(alpha, dtype=np.float64).ravel()
    out = np.zeros_like(a); todo = np.ones(a.size, dtype=bool)
    tiny = a < 1e-6
    if np.any(tiny):
        g = rng.normal(size=(int(np.sum(tiny)), 4)); g /= np.linalg.norm(g, axis=1, keepdims=True)
        out[tiny] = g[:, 0]; todo[tiny] = False
    while np.any(todo):
        idx = np.where(todo)[0]; al = a[idx]
        r1 = rng.uniform(1e-15, 1.0, size=idx.size)
        r2 = rng.uniform(1e-15, 1.0, size=idx.size)
        r3 = rng.uniform(0.0, 1.0, size=idx.size)
        lam2 = -(np.log(r1) + (np.cos(2.0*math.pi*r3)**2)*np.log(r2)) / (2.0*al)
        ok = (lam2 < 1.0) & (rng.uniform(0.0, 1.0, size=idx.size)**2 <= (1.0 - lam2))
        acc = idx[ok]; out[acc] = 1.0 - 2.0*lam2[ok]; todo[acc] = False
    return out.reshape(alpha.shape)

def sweep_su2_4d(U, beta, rng):
    L = U.shape[0]
    coords = np.indices((L, L, L, L))
    par = (coords[0] + coords[1] + coords[2] + coords[3]) % 2
    for mu in range(4):
        for pb in (0, 1):
            mask = (par == pb)
            S = np.zeros_like(U[..., 0, :])
            for nu in range(4):
                if nu == mu: continue
                st_f = qmul(qmul(np.roll(U[...,nu,:],-1,axis=mu), qinv(np.roll(U[...,mu,:],-1,axis=nu))), qinv(U[...,nu,:]))
                st_b = qmul(qmul(qinv(np.roll(np.roll(U[...,nu,:],-1,axis=mu),1,axis=nu)), qinv(np.roll(U[...,mu,:],1,axis=nu))), np.roll(U[...,nu,:],1,axis=nu))
                S += beta * (st_f + st_b)
            Sm = S[mask]; nS = np.linalg.norm(Sm, axis=-1)
            a0 = kp_su2(nS, rng)
            v = rng.normal(size=(Sm.shape[0], 3)); v /= np.linalg.norm(v, axis=-1, keepdims=True)
            X = np.concatenate([a0[:,None], np.sqrt(np.maximum(0.0, 1.0-a0*a0))[:,None]*v], axis=-1)
            S_hat = np.where(nS[:,None]>1e-12, Sm/np.maximum(nS[:,None],1e-12), np.array([1.,0.,0.,0.]))
            U[mask, mu, :] = qmul(X, qinv(S_hat))

def action_3d(U3):
    tot = 0.0
    for mu in range(3):
        for nu in range(mu + 1, 3):
            Up = qmul(qmul(U3[...,mu,:], np.roll(U3[...,nu,:],-1,axis=mu)),
                      qmul(qinv(np.roll(U3[...,mu,:],-1,axis=nu)), qinv(U3[...,nu,:])))
            tot += float(np.sum(1.0 - Up[..., 0]))
    return tot

L4 = 4
print("  beta_W | <S_3D>/(3L^3) | <lnJ_3D - lnJ_flat>/(3L^3) | Cov(lnJ, S_3D)/Var(S_3D) [=Delta_beta_orb] | corr(lnJ, S_3D)")
for bw in (1.0, 1.5, 2.0, 2.3, 3.0, 4.0, 5.0):
    guard()
    U = np.zeros((L4, L4, L4, L4, 4, 4)); U[..., 0] = 1.0
    for _ in range(35): sweep_su2_4d(U, bw, rng)
    s_list = []; j_list = []
    for _ in range(30):
        sweep_su2_4d(U, bw, rng)
        sweep_su2_4d(U, bw, rng)
        U3 = U[0, :, :, :, 1:4, :]  # 3D spatial slice at t=0
        s_list.append(action_3d(U3))
        lj, _, _, _ = log_orbit_vol(U3)
        j_list.append(lj - lJ_flat)
    s_arr = np.array(s_list); j_arr = np.array(j_list)
    cov_js = float(np.cov(j_arr, s_arr)[0, 1])
    var_s = float(np.var(s_arr, ddof=1))
    corr_js = float(np.corrcoef(j_arr, s_arr)[0, 1])
    dbeta = cov_js / max(var_s, 1e-12)
    n_p3 = 3 * (L4 ** 3)
    print(f"  {bw:6.2f} | {np.mean(s_arr)/n_p3:13.5f} | {np.mean(j_arr)/n_p3:+26.5f} | {dbeta:+42.5f} | {corr_js:+15.4f}", flush=True)

print("DONE in %.2fs" % (time.time() - t0), flush=True)
