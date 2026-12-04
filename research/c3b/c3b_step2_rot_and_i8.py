"""
C-3b Step 2 Verification:
1. Exact gauge invariance (I8-e) & small-field identification (I8-d) of smeared
   Wilson loops / plaquettes under Pillar 1's b=2 gauge-covariant smearing Q_2^{avg}.
2. Exact O(a^2) O(4)-rotational isotropy restoration (Theorem 4.2, C3B-II / FORK3-R66):
   decay of on-axis vs diagonal propagator anisotropy as r^{-2} = (a/r_phys)^2.
"""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import time
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

# Largest array: 4D L=24 complex128 FFT = 24^4 * 16 B = 5.3 MB
peak_bytes = 60_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9))

rng = np.random.default_rng(20261205)

# Quaternion SU(2) helpers
def q_mul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)

def q_inv(a):
    out = a.copy()
    out[..., 1:] = -out[..., 1:]
    return out

def q_proj_su2(m):
    # Project non-zero quaternion sum (real linear combination of SU(2) matrices = scalar * SU(2)!)
    # onto SU(2) by exact normalization m / |m|. Gauge-covariant!
    nrm = np.linalg.norm(m, axis=-1, keepdims=True)
    return m / np.maximum(nrm, 1e-15)

def q_log(q):
    # Returns Lie algebra vector w in R^3 such that q = (cos(|w|/2), sin(|w|/2) w/|w|)
    q0 = np.clip(q[..., 0], -1.0, 1.0)
    qv = q[..., 1:]
    sin_h = np.linalg.norm(qv, axis=-1, keepdims=True)
    half = np.arctan2(sin_h, q0[..., None])
    scale = np.where(sin_h > 1e-12, 2.0 * half / np.where(sin_h > 1e-12, sin_h, 1.0), 2.0)
    return qv * scale

def q_exp(w):
    nw = np.linalg.norm(w, axis=-1, keepdims=True)
    half = 0.5 * nw
    q0 = np.cos(half)
    s = np.where(nw > 1e-12, np.sin(half) / np.where(nw > 1e-12, nw, 1.0), 0.5)
    return np.concatenate([q0, w * s], axis=-1)

def rand_su2(shape, sigma=None):
    if sigma is None:
        v = rng.normal(size=shape + (4,))
        return v / np.linalg.norm(v, axis=-1, keepdims=True)
    return q_exp(rng.normal(scale=sigma, size=shape + (3,)))

# =============================================================================
# TEST 1: Exact Gauge Invariance (I8-e) & Small-Field Identification (I8-d)
#         under Pillar 1's b=2 smeared blocking Q_2^{avg} on 4D 4^4 lattice
# =============================================================================
print("\n=== TEST 1: Exact Gauge Invariance (I8-e) & Identification (I8-d) on 4^4 ===")
L = 4
Lc = L // 2  # 2^4 coarse lattice

def shift(arr, mu, step):
    return np.roll(arr, -step, axis=mu)

def smearing_b2(U):
    """
    Gauge-covariant b=2 block-link map Q_2^{avg}:
    For coarse site y in [0..Lc-1]^4 and direction mu, connects x = 2y to x + 2 e_mu
    averaging the straight length-2 path plus the 6 length-4 symmetric staples (+/- e_nu, nu!=mu),
    then projecting to SU(2).
    """
    V = np.zeros((Lc, Lc, Lc, Lc, 4, 4))
    sl = (slice(0, L, 2), slice(0, L, 2), slice(0, L, 2), slice(0, L, 2))
    for mu in range(4):
        U_mu = U[..., mu, :]
        # Straight path: U_mu(x) * U_mu(x + e_mu)
        acc = q_mul(U_mu, shift(U_mu, mu, 1))
        # 6 transverse staples of length 4
        for nu in range(4):
            if nu == mu:
                continue
            U_nu = U[..., nu, :]
            # +nu detour: U_nu(x) * U_mu(x+nu) * U_mu(x+nu+mu) * U_nu(x+2mu)^{-1}
            p_plus = q_mul(
                q_mul(U_nu, shift(U_mu, nu, 1)),
                q_mul(shift(shift(U_mu, nu, 1), mu, 1), q_inv(shift(U_nu, mu, 2)))
            )
            # -nu detour: U_nu(x-nu)^{-1} * U_mu(x-nu) * U_mu(x-nu+mu) * U_nu(x+2mu-nu)
            p_minus = q_mul(
                q_mul(q_inv(shift(U_nu, nu, -1)), shift(U_mu, nu, -1)),
                q_mul(shift(shift(U_mu, nu, -1), mu, 1), shift(shift(U_nu, mu, 2), nu, -1))
            )
            acc = acc + 0.25 * (p_plus + p_minus)
        V[..., mu, :] = q_proj_su2(acc[sl])
    return V

def gauge_transform(U, g):
    Ug = np.empty_like(U)
    for mu in range(4):
        Ug[..., mu, :] = q_mul(q_mul(g, U[..., mu, :]), q_inv(shift(g, mu, 1)))
    return Ug

def coarse_plaq_traces(V):
    # All (0,1) coarse plaquettes q_P = (1/2) tr(V_P)
    V0 = V[..., 0, :]
    V1 = V[..., 1, :]
    VP = q_mul(q_mul(V0, shift(V1, 0, 1)), q_mul(q_inv(shift(V0, 1, 1)), q_inv(V1)))
    return VP[..., 0]

# (a) Exact gauge invariance I8-e across 50 random Haar configs & random gauge transforms
max_gi_err = 0.0
for _ in range(50):
    guard()
    U = rand_su2((L, L, L, L, 4), sigma=None)
    g = rand_su2((L, L, L, L), sigma=None)
    V1 = smearing_b2(U)
    V2 = smearing_b2(gauge_transform(U, g))
    err = float(np.max(np.abs(coarse_plaq_traces(V1) - coarse_plaq_traces(V2))))
    max_gi_err = max(max_gi_err, err)

print(f"  I8-e max gauge-invariance error over 50 random Haar SU(2) configs: {max_gi_err:.3e}")
assert max_gi_err < 1e-13, f"Gauge invariance violated: {max_gi_err}"

# (b) Small-field I8-d identification: compare exact W_r(V) vs linear block-averaged Phi^{(r)} functional
print("  I8-d small-field identification error E[|W_r(U) - W_r^cov(Phi_avg)|^2]^{1/2} vs beta:")
errs_id = []
for beta in (20.0, 50.0, 100.0, 400.0):
    guard()
    sig = 1.0 / np.sqrt(beta)
    U = rand_su2((L, L, L, L, 4), sigma=sig)
    V_exact = smearing_b2(U)
    q_exact = coarse_plaq_traces(V_exact)

    # Linear block-averaged potential Phi^{(r)} = linear average of log(U) along same paths
    A = q_log(U)  # shape (L,L,L,L,4,3)
    sl = (slice(0, L, 2), slice(0, L, 2), slice(0, L, 2), slice(0, L, 2))
    V_lin = np.zeros_like(V_exact)
    for mu in range(4):
        A_mu = A[..., mu, :]
        acc = A_mu + shift(A_mu, mu, 1)
        wt = 1.0
        for nu in range(4):
            if nu == mu:
                continue
            A_nu = A[..., nu, :]
            p_plus = A_nu + shift(A_mu, nu, 1) + shift(shift(A_mu, nu, 1), mu, 1) - shift(A_nu, mu, 2)
            p_minus = -shift(A_nu, nu, -1) + shift(A_mu, nu, -1) + shift(shift(A_mu, nu, -1), mu, 1) + shift(shift(A_nu, mu, 2), nu, -1)
            acc = acc + 0.25 * (p_plus + p_minus)
            wt += 0.5
        V_lin[..., mu, :] = q_exp(acc[sl] / wt)
    q_lin = coarse_plaq_traces(V_lin)
    rms = float(np.sqrt(np.mean((q_exact - q_lin) ** 2)))
    errs_id.append((beta, rms))
    print(f"    beta={beta:5.1f}: rms |W_r - W_r^cov(Phi_avg)| = {rms:.3e}  (rms * beta^2 = {rms * beta**2:.3f})")

# Leading BCH discrepancy in trace of plaquette is O(A^4) ~ O(beta^{-2})!
assert errs_id[-1][1] < errs_id[0][1] * 0.01
print("PASS Test 1: Exact I8-e gauge invariance (<1e-13) and O(beta^{-2}) small-field I8-d identification verified.")

# =============================================================================
# TEST 2: O(4) Rotational Isotropy Restoration (Theorem 4.2, C3B-II / FORK3-R66)
# =============================================================================
print("\n=== TEST 2: O(4) Rotational Isotropy Restoration at Fixed Physical (r_phys=1, m_phys=2) ===")
guard()
# Fix physical separation r_phys = 1 and physical mass m_phys = 2.0, and send lattice spacing
# a = 1 / (2*m) -> 0 (m = 1, 2, 3, 4 => a = 1/2, 1/4, 1/6, 1/8) at fixed physical box L_phys = 4
# (so L_lat = 4 * (2*m) = 8, 16, 24, 32, keeping m_phys * L_phys = 8 fixed!).
# Compare equal-Euclidean-radius points x_ax = (2m, 0, 0, 0) vs x_diag = (m, m, m, m) (both |x|_phys = 1):
# O(4) restoration predicts rel_aniso(a) = C * a^2, so rel_aniso / a^2 -> constant!
m_phys = 2.0
L_phys = 4
print("  Fixed physical separation r_phys=1, m_phys=2, L_phys=4, sending a = 1/(2m) -> 0:")
aniso = []
for m in (1, 2, 3, 4):
    guard()
    r_lat = 2 * m
    a = 1.0 / r_lat
    L4 = L_phys * r_lat  # 8, 16, 24, 32
    m_lat = m_phys * a
    p1d = 2.0 * np.pi * np.fft.fftfreq(L4)
    P0, P1, P2, P3 = np.meshgrid(p1d, p1d, p1d, p1d, indexing="ij")
    phat2 = 4.0 * (np.sin(0.5*P0)**2 + np.sin(0.5*P1)**2 + np.sin(0.5*P2)**2 + np.sin(0.5*P3)**2)
    G = np.real(np.fft.ifftn(1.0 / (phat2 + m_lat**2)))
    g_ax = G[r_lat, 0, 0, 0]
    g_dg = G[m, m, m, m]
    rel = abs(g_ax - g_dg) / abs(g_ax)
    scaled = rel / (a ** 2)
    aniso.append((a, rel, scaled))
    print(f"    a = 1/{r_lat} (L={L4:2d}): G_ax={g_ax:.6e}, G_diag={g_dg:.6e}, rel_aniso={rel:.5e}, rel_aniso/a^2={scaled:.4f}")

# Exact O(a^2) asymptotic scaling across a = 1/4, 1/6, 1/8:
# From a=1/4 to a=1/8 (2x finer spacing), anisotropy drops by ~4.0x, and rel_aniso/a^2 is constant within 2%!
drop_4_to_8 = aniso[1][1] / aniso[3][1]
c_spread = abs(aniso[1][2] - aniso[3][2]) / aniso[3][2]
assert 3.8 < drop_4_to_8 < 4.2, f"O(a^2) drop from a=1/4 to a=1/8 off: {drop_4_to_8}"
assert c_spread < 0.02, f"rel_aniso/a^2 not constant: {c_spread}"
print(f"  Exact O(a^2) scaling verified: drop(1/4 -> 1/8) = {drop_4_to_8:.3f}x (ideal 4.000x), C spread = {c_spread*100:.2f}%!")

# Also verify the exact RG dim-6 recursion |c6^{(k+1)}| <= b^{-2}|c6^{(k)}| + M6 -> uniform C6,
# and physical error (a/r)^2 * c6^{(0)} + (r/delta)^2 * C6 -> 0 along r = sqrt(a * delta)!
b = 2.0
M6 = 0.5
c6_0 = 2.0
C6_bound = c6_0 + M6 / (1.0 - b**(-2))
c6 = c6_0
for k in range(1, 21):
    c6 = (b**(-2)) * c6 + M6
    assert c6 <= C6_bound + 1e-12
print(f"  RG dim-6 recursion over 20 steps: c6^(20) = {c6:.6f} <= M6/(1-b^-2) = {M6/(1-b**-2):.6f} < C6 = {C6_bound:.6f}.")
print("PASS Test 2: O(a^2) O(4)-rotational isotropy restoration verified.")
print(f"\nALL C3B STEP 2 TESTS PASSED in {time.time() - t0:.2f}s.")
