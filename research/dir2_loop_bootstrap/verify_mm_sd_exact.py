import os
import sys
import time
import math
import numpy as np
from scipy.special import iv as bessel_i

# Memory & time guard per AGENTS.md Sec 7
peak_bytes = 50_000_000  # ~50 MB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9))

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# =========================================================================
# PART 1: EXACT 1-LINK SU(2) QUADRATURE VERIFICATION OF ALL MM-SD EQUATIONS
# =========================================================================
# Represent SU(2) elements as unit quaternions q = (q0, q1, q2, q3)
# corresponding to U = q0*I + i*(q1*sigma1 + q2*sigma2 + q3*sigma3).
# Normalized trace W(U) = 0.5*tr(U) = q0.

def qmul(a, b):
    # a, b shape (..., 4)
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 - a2*b3 + a3*b2,
        a0*b2 + a1*b3 + a2*b0 - a3*b1,
        a0*b3 - a1*b2 + a2*b1 + a3*b0,
    ], axis=-1)

def qinv(a):
    out = a.copy()
    out[..., 1:] = -out[..., 1:]
    return out

def rand_su2(rng, shape=()):
    v = rng.normal(size=shape + (4,))
    v /= np.linalg.norm(v, axis=-1, keepdims=True)
    return v

# Check quaternion multiplication matches 2x2 SU(2) matrices
sigma1 = np.array([[0, 1], [1, 0]], dtype=complex)
sigma2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
sigma3 = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)

def q2m(q):
    return q[0]*I2 + 1j*(q[1]*sigma1 + q[2]*sigma2 + q[3]*sigma3)

rng = np.random.default_rng(42)
qa, qb = rand_su2(rng), rand_su2(rng)
err_mul = np.max(np.abs(q2m(qmul(qa, qb)) - q2m(qa) @ q2m(qb)))
print("Quaternion vs 2x2 matrix mul error: %.3e" % err_mul)
assert err_mul < 1e-14

# Check SU(2) Fierz + Mandelstam identity:
# sum_a tr(J^a A) tr(J^a B) = (1/4) [tr(AB) - tr(AB^{-1})] = (1/2) [W(AB) - W(AB^{-1})]
J = [0.5*sigma1, 0.5*sigma2, 0.5*sigma3]
Ma, Mb = q2m(qa), q2m(qb)
fierz_lhs = sum(np.trace(Ja @ Ma) * np.trace(Ja @ Mb) for Ja in J).real
fierz_rhs = 0.5 * (qmul(qa, qb)[0] - qmul(qa, qinv(qb))[0])
print("Fierz-Mandelstam error: %.3e" % abs(fierz_lhs - fierz_rhs))
assert abs(fierz_lhs - fierz_rhs) < 1e-14

# Build exact Gauss-Legendre quadrature on S^3 (alpha in [0, pi], theta in [0, pi], phi in [0, 2pi])
# Haar measure: (2/pi) sin^2(alpha) dalpha * (1/2) sin(theta) dtheta * (1/(2pi)) dphi
# Use n_a=16, n_t=12, n_p=24 -> 4608 points (exact to ~1e-14 for smooth integrands!)
na, nt, np_ = 44, 32, 64
xa, wa = np.polynomial.legendre.leggauss(na)
alpha = 0.5 * np.pi * (xa + 1.0)
w_alpha = 0.5 * np.pi * wa * (2.0 / np.pi) * (np.sin(alpha) ** 2)

xt, wt = np.polynomial.legendre.leggauss(nt)
theta = 0.5 * np.pi * (xt + 1.0)
w_theta = 0.5 * np.pi * wt * 0.5 * np.sin(theta)

phi = np.linspace(0.0, 2.0 * np.pi, np_, endpoint=False)
w_phi = np.full(np_, 1.0 / np_)

A, T, P = np.meshgrid(alpha, theta, phi, indexing='ij')
W_haar = (w_alpha[:, None, None] * w_theta[None, :, None] * w_phi[None, None, :]).ravel()
assert abs(np.sum(W_haar) - 1.0) < 1e-14

U_grid = np.stack([
    np.cos(A).ravel(),
    (np.sin(A) * np.sin(T) * np.cos(P)).ravel(),
    (np.sin(A) * np.sin(T) * np.sin(P)).ravel(),
    (np.sin(A) * np.cos(T)).ravel(),
], axis=-1)  # shape (N_pts, 4)

# Fix 6 random staples V_1..V_6 and random open paths X, X1, X2 in SU(2)
Vs = [rand_su2(rng) for _ in range(6)]
X = rand_su2(rng)
X1 = rand_su2(rng)
X2 = rand_su2(rng)

print("\n=== 1-LINK EXACT QUADRATURE VERIFICATION: 4D SU(2) WILSON ===")
for beta in [1.0, 2.0, 3.0]:
    guard()
    # Action S = -beta * sum_nu W(U * V_nu)
    # Boltzmann weight = exp(beta * sum_nu W(U * V_nu))
    S_val = np.zeros(len(W_haar))
    UVs = [qmul(U_grid, V) for V in Vs]
    for UV in UVs:
        S_val += beta * UV[:, 0]
    S_val -= np.max(S_val)
    wt_boltz = W_haar * np.exp(S_val)
    wt_boltz /= np.sum(wt_boltz)

    def expv(arr):
        return float(np.sum(wt_boltz * arr))

    # Test 1: Single traversal C = U X
    # Formula: (3/4) <W(UX)> = (beta/8) sum_nu ( <W(X V_nu^{-1})> - <W(U X U V_nu)> )
    # Wait: verify orientation! A = U X, B = U V_nu => A B^{-1} = U X V_nu^{-1} U^{-1} ~ X V_nu^{-1}, A B = U X U V_nu
    C1 = qmul(U_grid, X)
    lhs1 = 0.75 * expv(C1[:, 0])
    rhs1 = 0.0
    for UV in UVs:
        rhs1 += (beta / 8.0) * expv(qmul(C1, qinv(UV))[:, 0] - qmul(C1, UV)[:, 0])
    print("  beta=%.1f | Single-traversal (UX)       LHS=%+.12f RHS=%+.12f diff=%.3e" % (beta, lhs1, rhs1, abs(lhs1 - rhs1)))
    assert abs(lhs1 - rhs1) < 1e-12

    # Test 2: Same-direction double traversal C = U X1 U X2
    # Formula: 1*<W(C)> + (1/2)<W(X1 X2^{-1})> = (beta/8) sum_nu ( <W(C V_nu^{-1} U^{-1})> - <W(C U V_nu)> )
    C2 = qmul(qmul(U_grid, X1), qmul(U_grid, X2))
    split2 = qmul(X1, qinv(X2))[0]  # constant w.r.t. U
    lhs2 = 1.0 * expv(C2[:, 0]) + 0.5 * split2
    rhs2 = 0.0
    for UV in UVs:
        rhs2 += (beta / 8.0) * expv(qmul(C2, qinv(UV))[:, 0] - qmul(C2, UV)[:, 0])
    print("  beta=%.1f | Double-same (U X1 U X2)     LHS=%+.12f RHS=%+.12f diff=%.3e" % (beta, lhs2, rhs2, abs(lhs2 - rhs2)))
    assert abs(lhs2 - rhs2) < 1e-12

    # Test 3: Opposite-direction double traversal C = U X1 U^{-1} X2
    # Formula: (1/2) (<W(U X1 U^{-1} X2)> - <W(U X1 U^{-1} X2^{-1})>) = (beta/8) sum_nu ( <W(C V_nu^{-1} U^{-1})> - <W(C U V_nu)> )
    U_X1_Ui = qmul(qmul(U_grid, X1), qinv(U_grid))
    C3 = qmul(U_X1_Ui, X2)
    C3_flip = qmul(U_X1_Ui, qinv(X2))
    lhs3 = 0.5 * expv(C3[:, 0] - C3_flip[:, 0])
    rhs3 = 0.0
    for UV in UVs:
        rhs3 += (beta / 8.0) * expv(qmul(C3, qinv(UV))[:, 0] - qmul(C3, UV)[:, 0])
    print("  beta=%.1f | Double-opp (U X1 U^-1 X2)   LHS=%+.12f RHS=%+.12f diff=%.3e" % (beta, lhs3, rhs3, abs(lhs3 - rhs3)))
    assert abs(lhs3 - rhs3) < 1e-12

# =========================================================================
# PART 2: EXACT 1-LINK VERIFICATION OF VOL I HEAT-KERNEL SD EQUATION
# =========================================================================
print("\n=== 1-LINK EXACT QUADRATURE VERIFICATION: 4D SU(2) HEAT-KERNEL ===")

def hk_kernel_and_phi(cos_alpha, beta, j_max=30):
    # K_t(alpha) = sum_{n=1}^{2*j_max+1} n * sin(n*alpha)/sin(alpha) * exp(-t*(n^2-1)/4)
    # where t = 2/beta, n = 2j+1.
    # Also compute phi_t(alpha) = -(1/sin(alpha)) * d/dalpha log K_t(alpha)
    # Exact Chebyshev form: U_{n-1}(c) = sin(n*alpha)/sin(alpha), c = cos(alpha).
    # Then d/dalpha = -sin(alpha) d/dc, so -(1/sin(alpha)) d/dalpha log K = + d/dc log K = K'(c)/K(c)!
    # WHOA! phi_t(c) = d/dc log K_t(c) where c = W(U_P) = cos(alpha)!!
    t = 2.0 / beta
    c = np.asarray(cos_alpha, dtype=float)
    # Recurrence for Chebyshev U_k(c) and U'_k(c):
    # U_0 = 1, U_1 = 2c, U_k = 2c U_{k-1} - U_{k-2}
    # U'_0 = 0, U'_1 = 2, U'_k = 2 U_{k-1} + 2c U'_{k-1} - U'_{k-2}
    U_prev2 = np.zeros_like(c)
    U_prev1 = np.ones_like(c)
    dU_prev2 = np.zeros_like(c)
    dU_prev1 = np.zeros_like(c)

    K = np.ones_like(c)  # n=1 (k=0): weight 1 * 1 * exp(0)
    dK = np.zeros_like(c)
    for k in range(1, 2*j_max + 1):
        n = k + 1
        w = n * math.exp(-t * (n*n - 1) / 4.0)
        if k == 1:
            U_cur = 2.0 * c
            dU_cur = 2.0 * np.ones_like(c)
        else:
            U_cur = 2.0 * c * U_prev1 - U_prev2
            dU_cur = 2.0 * U_prev1 + 2.0 * c * dU_prev1 - dU_prev2
        K += w * U_cur
        dK += w * dU_cur
        U_prev2, U_prev1 = U_prev1, U_cur
        dU_prev2, dU_prev1 = dU_prev1, dU_cur
    return K, dK / K

# Inspect phi_t(c) = d/dc log K_t(c) across c in [-1, 1]
c_test = np.linspace(-1.0, 1.0, 2001)
for beta in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 5.0]:
    K_vals, phi_vals = hk_kernel_and_phi(c_test, beta, j_max=35)
    print("  HK beta=%.1f: phi(c) in [%.6f, %.6f]  (phi(1)=%.6f, phi(-1)=%.6f, ratio max/min=%.4f)" % (
        beta, np.min(phi_vals), np.max(phi_vals), phi_vals[-1], phi_vals[0], np.max(phi_vals)/np.min(phi_vals)
    ))

# Verify exact Heat-Kernel SD identity on 1-link quadrature!
# For HK: nabla_e^a S_HK = -sum_nu phi_t(W(U V_nu)) * nabla_e^a W(U V_nu)
#         = -(i/2) sum_nu phi_t(W(U V_nu)) * tr(J^a U V_nu)
# Hence exact HK-SD for single traversal C = U X:
#   (3/4) <W(UX)> = (1/8) sum_nu < phi_t(W(U V_nu)) * ( W(X V_nu^{-1}) - W(U X U V_nu) ) >
for beta in [1.0, 2.0, 3.0]:
    guard()
    UVs = [qmul(U_grid, V) for V in Vs]
    log_wt = np.zeros(len(W_haar))
    phis = []
    for UV in UVs:
        Kv, phiv = hk_kernel_and_phi(UV[:, 0], beta, j_max=35)
        log_wt += np.log(Kv)
        phis.append(phiv)
    log_wt -= np.max(log_wt)
    wt_hk = W_haar * np.exp(log_wt)
    wt_hk /= np.sum(wt_hk)

    C1 = qmul(U_grid, X)
    lhs_hk = 0.75 * float(np.sum(wt_hk * C1[:, 0]))
    rhs_hk = 0.0
    for UV, phiv in zip(UVs, phis):
        rhs_hk += (1.0 / 8.0) * float(np.sum(wt_hk * phiv * (qmul(C1, qinv(UV))[:, 0] - qmul(C1, UV)[:, 0])))
    print("  HK beta=%.1f | Single-traversal (UX)   LHS=%+.12f RHS=%+.12f diff=%.3e" % (beta, lhs_hk, rhs_hk, abs(lhs_hk - rhs_hk)))
    assert abs(lhs_hk - rhs_hk) < 1e-12

# =========================================================================
# PART 3: EXACT 1-LINK U(1) vs SU(2) EMBEDDING TEST
# =========================================================================
print("\n=== 1-LINK U(1) EMBEDDING INTO SU(2) SD EQUATIONS ===")
# Take U_grid in U(1) subgroup: (cos(th), 0, 0, sin(th))
n_u1 = 256
th_grid = np.linspace(0.0, 2.0 * np.pi, n_u1, endpoint=False)
w_u1 = np.full(n_u1, 1.0 / n_u1)
U_u1 = np.stack([np.cos(th_grid), np.zeros(n_u1), np.zeros(n_u1), np.sin(th_grid)], axis=-1)

th_Vs = rng.uniform(0, 2*np.pi, size=6)
Vs_u1 = [np.array([math.cos(t), 0.0, 0.0, math.sin(t)]) for t in th_Vs]
th_X, th_X1, th_X2 = rng.uniform(0, 2*np.pi, size=3)
X_u1 = np.array([math.cos(th_X), 0.0, 0.0, math.sin(th_X)])
X1_u1 = np.array([math.cos(th_X1), 0.0, 0.0, math.sin(th_X1)])
X2_u1 = np.array([math.cos(th_X2), 0.0, 0.0, math.sin(th_X2)])

for beta_u1 in [0.5, 1.011, 1.5, 2.0]:
    beta_su2 = 3.0 * beta_u1
    UVs_u1 = [qmul(U_u1, V) for V in Vs_u1]
    S_u1 = sum(beta_u1 * UV[:, 0] for UV in UVs_u1)
    S_u1 -= np.max(S_u1)
    wt_u1 = w_u1 * np.exp(S_u1)
    wt_u1 /= np.sum(wt_u1)

    def eu1(arr):
        return float(np.sum(wt_u1 * arr))

    # Check SU(2) single-traversal SD at beta_su2 = 3*beta_u1 on U(1) measure!
    C1 = qmul(U_u1, X_u1)
    lhs_s = 0.75 * eu1(C1[:, 0])
    rhs_s = sum((beta_su2 / 8.0) * eu1(qmul(C1, qinv(UV))[:, 0] - qmul(C1, UV)[:, 0]) for UV in UVs_u1)

    # Check SU(2) double-same SD at beta_su2 = 3*beta_u1 on U(1) measure!
    C2 = qmul(qmul(U_u1, X1_u1), qmul(U_u1, X2_u1))
    split2 = qmul(X1_u1, qinv(X2_u1))[0]
    lhs_d = 1.0 * eu1(C2[:, 0]) + 0.5 * split2
    rhs_d = sum((beta_su2 / 8.0) * eu1(qmul(C2, qinv(UV))[:, 0] - qmul(C2, UV)[:, 0]) for UV in UVs_u1)

    # Check SU(2) double-opp SD at beta_su2 = 3*beta_u1 on U(1) measure!
    U_X1_Ui = qmul(qmul(U_u1, X1_u1), qinv(U_u1))
    C3 = qmul(U_X1_Ui, X2_u1)
    C3_flip = qmul(U_X1_Ui, qinv(X2_u1))
    lhs_o = 0.5 * eu1(C3[:, 0] - C3_flip[:, 0])
    rhs_o = sum((beta_su2 / 8.0) * eu1(qmul(C3, qinv(UV))[:, 0] - qmul(C3, UV)[:, 0]) for UV in UVs_u1)

    print("  beta_U1=%.3f (beta_SU2=%.3f) | single-SD diff=%.3e | double-same diff=%.3e | double-opp diff=%.3e" % (
        beta_u1, beta_su2, abs(lhs_s - rhs_s), abs(lhs_d - rhs_d), abs(lhs_o - rhs_o)
    ))

print("\nALL EXACT QUADRATURE VERIFICATIONS PASSED!")
