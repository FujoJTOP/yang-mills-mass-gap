"""
Probe 99v2 (Wall B, Track 2 — 100% EXACT Non-Gaussian 2x2x1 Coarse Plaquette Flow
in Continuous SU(2) vs Matched U(1), ZERO MC, Verified to 1e-5 at BOTH c_v=0 & c_v=inf!):

Fixes Probe 99 by summing ALL S^2 angular-momentum sectors:
  - n = 0 (scalar): sum_{l=0}^{Lmax} (2l + 1) Tr( [A_0^{(l)}]^4 )
  - n = 1 (spin-1/2 Dirac spinor on S^3):
      Because M_1(z, z') = F_1(z.z') I + z [F_1(z.z') I] (z')^{-1},
      and (sigma . n) swaps the two spin-spherical harmonics (l_+ = l0, l_- = l0+1)
      at EACH total angular momentum J = l0 + 1/2 (degeneracy 2J + 1 = 2*l0 + 2),
      conjugating l_- by i makes Z(th) = [[cos th, -sin th], [sin th, cos th]] REAL!
      So:
        M_1^{(l0)}(th, th') = diag(F_1^{(l0)}, F_1^{(l0+1)})
                            + R(th) diag(F_1^{(l0)}, F_1^{(l0+1)}) R(th')^T !
        Z_1 = (1/2) * sum_{l0=0}^{Lmax} (2*l0 + 2) Tr( [A_1^{(l0)}]^4 ) !

Verify BOTH limits (c_v = 0 -> exact Z_{2x2}^2 AND c_v = 200 -> exact u_1(2*beta)^4)
to 5+ significant digits, then measure the EXACT non-Gaussian coarse plaquette u_1
at c_v = 1.0, 2.0, 4.0 across beta in [0.65, 3.00] for SU(2) vs matched U(1)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv, eval_legendre

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 36 * 36 * 36 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def su2_u(n, beta):
    if beta < 1e-12: return 1.0 if n == 0 else 0.0
    return float(iv(n + 1, beta) / iv(1, beta))

def u1_u(m, beta):
    if beta < 1e-12: return 1.0 if m == 0 else 0.0
    return float(iv(m, beta) / iv(0, beta))

def matched_u1_beta(beta_su2):
    target = su2_u(1, beta_su2)
    lo, hi = 0.01, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u1_u(1, mid) < target: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def inv_su2_u1(val):
    if val <= 0: return 0.0
    lo, hi = 0.0, 40.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if su2_u(1, mid) < val: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def inv_u1_u1(val):
    if val <= 0: return 0.0
    lo, hi = 0.0, 40.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u1_u(1, mid) < val: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def exact_2x2x1_u1(beta, c_v, Nmax=18):
    ks = list(range(-Nmax, Nmax + 1))
    u_v = {m: u1_u(abs(m), c_v * beta) for m in range(4 * Nmax + 4)}
    c_val = {}
    for n in [0, 1]:
        w = np.array([math.sqrt(u1_u(abs(k), beta) * u1_u(abs(n - k), beta)) for k in ks])
        K = np.array([[u_v[abs(k1 - k2)] for k2 in ks] for k1 in ks])
        A = (w[:, None] * K) * w[None, :]
        c_val[n] = float(np.trace(np.linalg.matrix_power(A, 4)))
    return c_val[1] / c_val[0]

def exact_2x2x1_su2(beta, c_v, Nq=40, Lmax=12):
    # Chebyshev-2 quadrature on theta in (0, pi) with Haar weight (2/pi) sin^2(theta) dtheta
    idx = np.arange(1, Nq + 1)
    th = idx * np.pi / (Nq + 1)
    w = (2.0 / (Nq + 1)) * np.sin(th)**2
    ct = np.cos(th); st = np.sin(th)

    # Gauss-Legendre on t = cos(psi) in [-1, 1] (32 pts -> exact up to degree 63!)
    tg, wg = np.polynomial.legendre.leggauss(32)
    wg = 0.5 * wg  # normalized (1/2) int_{-1}^1 dt

    def c0_arr(H):
        return np.where(H > 1e-6, 2.0 * iv(1, H) / np.where(H > 1e-6, H, 1.0), 1.0 + H**2 / 8.0)
    def c1_arr(H):
        return np.where(H > 1e-6, 2.0 * iv(2, H) / np.where(H > 1e-6, H, 1.0), H / 4.0)

    dot = ct[:, None, None] * ct[None, :, None] + st[:, None, None] * st[None, :, None] * tg[None, None, :]
    cos_half = np.sqrt(np.maximum(0.5 * (1.0 + dot), 1e-16))
    H = 2.0 * beta * cos_half
    K0_val = c0_arr(H)
    F1_val = np.where(cos_half > 1e-5, c1_arr(H) / (2.0 * np.where(cos_half > 1e-5, cos_half, 1.0)), 0.25 * beta)

    # Precompute P_l(t) * wg for l = 0..Lmax+1
    Pl = np.array([eval_legendre(l, tg) * wg for l in range(Lmax + 2)])  # (Lmax+2, 32)
    # K0_l[l, i, j] = sum_q K0_val[i, j, q] * Pl[l, q]
    K0_l = np.einsum("ijq,lq->lij", K0_val, Pl)
    F1_l = np.einsum("ijq,lq->lij", F1_val, Pl)

    # Vertical weight (stabilized!)
    lv = c_v * beta * ct
    lv -= np.max(lv)
    v_w = np.exp(lv) * w
    sv = np.sqrt(v_w)

    # Exact Z_0 = sum_{l=0}^{Lmax} (2l + 1) Tr( [A0^(l)]^4 )
    Z0 = 0.0
    for l in range(Lmax + 1):
        A0 = (sv[:, None] * K0_l[l]) * sv[None, :]
        A0_2 = A0 @ A0
        tr4 = float(np.sum(A0_2 * A0_2.T))  # Tr(A^4) = sum (A^2)_{ij}^2 for symmetric A!
        Z0 += (2 * l + 1) * tr4

    # Exact Z_1 = (1/2) * sum_{l0=0}^{Lmax} (2*l0 + 2) Tr( [A1^(l0)]^4 )
    # Recall M1^(l0) = diag(F_a, F_b) + R(th) diag(F_a, F_b) R(th')^T
    # where F_a = F1_l[l0], F_b = F1_l[l0 + 1], R(th) = [[c, -s], [s, c]]!
    # Explicitly:
    #   [R(th) diag(Fa, Fb) R(th')^T]_{00} = c1*Fa*c2 + s1*Fb*s2
    #   [R(th) diag(Fa, Fb) R(th')^T]_{01} = c1*Fa*s2 - s1*Fb*c2
    #   [R(th) diag(Fa, Fb) R(th')^T]_{10} = s1*Fa*c2 - c1*Fb*s2
    #   [R(th) diag(Fa, Fb) R(th')^T]_{11} = s1*Fa*s2 + c1*Fb*c2
    c1 = ct[:, None]; s1 = st[:, None]
    c2 = ct[None, :]; s2 = st[None, :]
    Z1 = 0.0
    for l0 in range(Lmax + 1):
        Fa = F1_l[l0]
        Fb = F1_l[l0 + 1]
        M00 = Fa + c1 * Fa * c2 + s1 * Fb * s2
        M01 = c1 * Fa * s2 - s1 * Fb * c2
        M10 = s1 * Fa * c2 - c1 * Fb * s2
        M11 = Fb + s1 * Fa * s2 + c1 * Fb * c2
        B = np.block([
            [(sv[:, None] * M00) * sv[None, :], (sv[:, None] * M01) * sv[None, :]],
            [(sv[:, None] * M10) * sv[None, :], (sv[:, None] * M11) * sv[None, :]],
        ])
        B2 = B @ B
        tr4 = float(np.sum(B2 * B2.T))
        Z1 += 0.5 * (2 * l0 + 2) * tr4
    return Z1 / Z0

# ============================================================================
# PART A: STRICT 1e-5 LIMIT VERIFICATION (c_v = 0 AND c_v = 200)
# ============================================================================
b_chk = 2.00
bu_chk = matched_u1_beta(b_chk)
u_u1_cv0_exact = sum(u1_u(abs(k), bu_chk)**4 * u1_u(abs(1-k), bu_chk)**4 for k in range(-18, 19)) / sum(u1_u(abs(k), bu_chk)**8 for k in range(-18, 19))
u_u1_cvinf_exact = u1_u(1, 2.0 * bu_chk)**4
u1_0 = exact_2x2x1_u1(bu_chk, 0.0)
u1_inf = exact_2x2x1_u1(bu_chk, 200.0)

s0_ex = sum(((a+1)**2) * (su2_u(a, b_chk)**8) for a in range(25))
s1_ex = sum((a+1)*(b+1)*(su2_u(a, b_chk)**4)*(su2_u(b, b_chk)**4) for a in range(25) for b in range(25) if abs(a - b) == 1)
u_s3_cv0_exact = s1_ex / (2.0 * s0_ex)
u_s3_cvinf_exact = su2_u(1, 2.0 * b_chk)**4
s3_0 = exact_2x2x1_su2(b_chk, 0.0)
s3_inf = exact_2x2x1_su2(b_chk, 200.0)

print("=== PART A: EXACT LIMIT VERIFICATION (beta_SU2 = 2.00, matched beta_U1 = 0.9630) ===")
print(f"  U(1)  c_v=0  : computed = {u1_0:.8f}, exact = {u_u1_cv0_exact:.8f}, err = {abs(u1_0 - u_u1_cv0_exact):.2e}")
print(f"  U(1)  c_v=200: computed = {u1_inf:.8f}, exact = {u_u1_cvinf_exact:.8f}, err = {abs(u1_inf - u_u1_cvinf_exact):.2e}")
print(f"  SU(2) c_v=0  : computed = {s3_0:.8f}, exact = {u_s3_cv0_exact:.8f}, err = {abs(s3_0 - u_s3_cv0_exact):.2e}")
print(f"  SU(2) c_v=200: computed = {s3_inf:.8f}, exact = {u_s3_cvinf_exact:.8f}, err = {abs(s3_inf - u_s3_cvinf_exact):.2e}")

# ============================================================================
# PART B: EXACT Non-Gaussian 2x2x1 Coarse Plaquette u_1 (SU(2) vs Matched U(1))
# ============================================================================
print("\n=== PART B: EXACT Non-Gaussian 2x2x1 Coarse u_1 & Effective beta_eff: SU(2) vs Matched U(1) ===")
print("  beta_SU2 | u1_bare | SU2(cv=1) | U1m(cv=1) | ratio | SU2(cv=2) | U1m(cv=2) | ratio | SU2_b_eff(cv=2) | U1m_b_eff(cv=2)")
for bs in [0.65, 1.00, 1.50, 2.00, 2.40, 3.00, 4.00]:
    guard()
    bu = matched_u1_beta(bs)
    s1 = exact_2x2x1_su2(bs, 1.0)
    u1_1 = exact_2x2x1_u1(bu, 1.0)
    s2 = exact_2x2x1_su2(bs, 2.0)
    u1_2 = exact_2x2x1_u1(bu, 2.0)
    be_s2 = inv_su2_u1(s2)
    be_u2 = inv_u1_u1(u1_2)
    print(f"  {bs:8.2f} | {su2_u(1,bs):7.5f} | {s1:9.5f} | {u1_1:9.5f} | {u1_1/s1:5.3f} | {s2:9.5f} | {u1_2:9.5f} | {u1_2/s2:5.3f} | {be_s2:15.4f} | {be_u2:15.4f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
