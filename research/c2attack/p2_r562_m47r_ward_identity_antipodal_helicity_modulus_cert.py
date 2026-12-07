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
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 200000 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

violations = 0

# ==============================================================================
# PART 1: EXACT NON-GAUSSIAN COMPACT O(2) / XY PERIODIC RING OF LENGTH L=4, 6, 8
# S(alpha; theta) = -beta * sum_{x=0}^{L-1} cos(theta_{x+1} - theta_x - alpha/L)
# Exact Fourier / transfer-matrix evaluation of:
#   - E[K_0] = beta * E[cos(d_0)]
#   - Var(J_0) = beta^2 * E[sin^2(d_0)]   (since E[sin(d_0)] = 0 by parity!)
#   - Cov(J_0, J_r) = beta^2 * E[sin(d_0) sin(d_r)] for ALL r = 1..L-1
#   - Helicity modulus Upsilon(0) = F''(0) = -d^2/dalpha^2 ln Z(alpha)|_{alpha=0}
# Exact character expansion: exp(beta cos d) = sum_{n in Z} I_n(beta) e^{i n d}!
#   Z(alpha) = sum_{n in Z} (I_n(beta))^L * e^{-i n alpha} = sum_n I_n^L cos(n alpha)
#   => Upsilon(0) = F''(0) = (sum_n n^2 I_n^L) / (sum_n I_n^L)  (EXACT!)
#   Wait: check E[sin(d_0) sin(d_r)] for ANY r in 1..L-1!
#   sin(d) = (e^{id} - e^{-id}) / (2i):
#   In the character expansion, inserting sin(d_0) shifts n -> n +/- 1 on bond 0,
#   and inserting sin(d_r) shifts n -> n +/- 1 on bond r!
#   Let's compute EXACTLY using I_n(beta) = (1/pi) int_0^pi exp(beta cos x) cos(n x) dx!
# ==============================================================================
n_gl = 256
x_gl, w_gl = np.polynomial.legendre.leggauss(n_gl)
th = math.pi * (x_gl + 1.0)  # [0, 2*pi]
wt = 0.5 * w_gl              # normalized dtheta / (2*pi)

def exact_xy_ring_audit(L, beta):
    # Compute Fourier modes I_n = int exp(beta cos t) cos(n t) dt/(2pi)
    # and S_n = int exp(beta cos t) * (-i sin t) * e^{-i n t} = (I_{n-1} - I_{n+1})/2 ...
    # Actually direct: B_0(n) = I_n, B_cos(n) = int exp(b cos t) cos t cos(n t),
    # B_sin(n) = int exp(b cos t) sin t sin(n t) (note: sin(t) e^{-i n t} has odd imaginary part -i B_sin(n)!)
    # Wait: int exp(b cos t) * (sin t) * e^{-i n t} = -i * (I_{n-1} - I_{n+1})/2 = -i * (n/beta) * I_n !!
    # WHOA!! CHECK THAT BESSEL IDENTITY: I_{n-1}(b) - I_{n+1}(b) = (2n / b) * I_n(b)!!
    # So: E[sin(d_0) * sin(d_r)] = sum_n (-i (n/beta) I_n)^2 * I_n^{L-2} / Z
    #                            = -(1 / beta^2) * (sum_n n^2 I_n^L) / (sum_n I_n^L) !!
    # Multiply by beta^2 => Cov(J_0, J_r) = -(sum_n n^2 I_n^L) / (sum_n I_n^L) = -Upsilon(0) FOR ALL r=1..L-1!!
    # Let's verify BOTH numerically via direct GL integration of B_sin, B_cos, B_sin2 (zero analytic shortcuts)!
    nmax = 30
    ns = np.arange(-nmax, nmax + 1, dtype=np.int32)
    eb = np.exp(beta * np.cos(th))
    # Complex Fourier coefficients:
    # c0[n]    = int eb * e^{-i n t}
    # c_cos[n] = int eb * cos(t) * e^{-i n t}
    # c_sin[n] = int eb * sin(t) * e^{-i n t}  (purely imaginary!)
    # c_s2[n]  = int eb * sin^2(t) * e^{-i n t}
    E_mat = np.exp(-1j * ns[:, None] * th[None, :])
    c0    = (E_mat @ (eb * wt)).real
    c_cos = (E_mat @ (eb * np.cos(th) * wt)).real
    c_sin = (E_mat @ (eb * np.sin(th) * wt))  # complex
    c_s2  = (E_mat @ (eb * (np.sin(th) ** 2) * wt)).real

    Z0 = float(np.sum(c0 ** L))
    # Exact helicity modulus Upsilon(0) = (sum_n n^2 * c0[n]^L) / Z0
    Ups = float(np.sum((ns.astype(np.float64) ** 2) * (c0 ** L))) / Z0
    # E[K_0] = beta * sum_n c_cos[n] * c0[n]^{L-1} / Z0
    EK0 = beta * float(np.sum(c_cos * (c0 ** (L - 1)))) / Z0
    # Var(J_0) = beta^2 * sum_n c_s2[n] * c0[n]^{L-1} / Z0
    VarJ0 = (beta ** 2) * float(np.sum(c_s2 * (c0 ** (L - 1)))) / Z0
    # Cov(J_0, J_r) = beta^2 * sum_n (c_sin[n]^2 * c0[n]^{L-2}) / Z0 (independent of r in 1..L-1!)
    Cov_r = (beta ** 2) * float(np.sum((c_sin ** 2) * (c0 ** (L - 2))).real) / Z0
    return Ups, EK0, VarJ0, Cov_r

max_ward_err = 0.0
max_anti_err = 0.0
print("PART 1 (Non-Gaussian compact O(2) periodic rings L=4,6,8,12 across beta=0.5..4.0):")
for L in [4, 6, 8, 12]:
    for beta in [0.5, 1.0, 2.0, 4.0]:
        guard()
        Ups, EK0, VarJ0, Cov_r = exact_xy_ring_audit(L, beta)
        # Ward identity: Cov_r == VarJ0 - EK0
        w_err = abs(Cov_r - (VarJ0 - EK0))
        # Antipodal Helicity Modulus theorem: Ups == -Cov_r
        a_err = abs(Ups - (-Cov_r))
        max_ward_err = max(max_ward_err, w_err)
        max_anti_err = max(max_anti_err, a_err)
        if w_err > 1e-11 or a_err > 1e-11:
            violations += 1
        if beta in [1.0, 4.0]:
            print("  L=%2d beta=%.1f | EK0=%.5f VarJ0=%.5f Cov(J0,Jr)=%+.5e | Ups=%.5e | ward_err=%.2e anti_err=%.2e" %
                  (L, beta, EK0, VarJ0, Cov_r, Ups, w_err, a_err))

# ==============================================================================
# PART 2: EXACT GENERAL ALGEBRAIC CHECK ON RANDOM TRANSLATION-INVARIANT SLICE COVARIANCES
# ==============================================================================
rng = np.random.default_rng(5622026)
max_alg_err = 0.0
for _ in range(300):
    guard()
    L = int(rng.integers(2, 20))
    Var0 = float(rng.uniform(0.5, 5.0))
    Cstar = float(rng.uniform(-Var0 / (L - 1), 0.0))  # negative antipodal cov -> positive Upsilon
    EK0 = Var0 - Cstar  # Ward identity: Cov(J_0, J_r) = Var(J_0) - E[K_0] = Cstar for all r=1..L-1
    # Spread helicity modulus: Upsilon = (1/L)*(EK0 - (1/L)*sum_{x,y} Cov(J_x, J_y))
    # where sum_{x,y} Cov(J_x, J_y) = L * (Var0 + (L-1)*Cstar)
    Ups_spread = (EK0 - (Var0 + (L - 1) * Cstar)) / L
    err = abs(Ups_spread - (-Cstar))
    max_alg_err = max(max_alg_err, err)
    if err > 1e-13:
        violations += 1

print("PART 2 (300 random L in [2,20] exact Ward + antipodal reduction): max_alg_err=%.2e viol=%d" %
      (max_alg_err, violations))
print("M4-7R VERDICT: %s (VIOLATIONS=%d)" % ("PASS" if violations == 0 else "FAIL", violations))
assert violations == 0, "VIOLATIONS DETECTED"
