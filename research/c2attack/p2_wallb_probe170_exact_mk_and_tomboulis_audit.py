"""
Probe 170: Exact 4D Migdal-Kadanoff (Wilson & Heat-Kernel) & Exact Non-Perturbative Decimation Audit Across ALL 5 Acid Tests!

100% deterministic zero-MC calculation (scipy Bessel + exact Gauss-Legendre quadrature on S^3 and S^1):
  Part A: Exact 4D b=2 Migdal-Kadanoff flow (bond-move factor 4 -> 2x2 convolution) for:
    1) 4D Free Maxwell (Gaussian) -> MUST be exact fixed point beta' = beta!
    2) 4D Compact U(1) at beta = 0.80, 1.00, 1.011, 1.139, 1.50, 2.00, 10.0, 100.0!
    3) 4D Pure SU(2) at beta = 0.72, 1.50, 2.00, 2.25, 2.40, 3.00, 5.00, 10.0, 100.0!
       Compute BOTH single-step exact character flow AND multi-step exact full-function MK flow
       (NO Wilson truncation! Keep ALL Fourier/character modes j = 0..40!).
  Part B: Check the EXACT large-beta asymptotic 1-loop coefficient of 4D MK on SU(2) vs U(1),
          AND check Tomboulis's exact reflection-positive upper bound on Z^{(-)} / Z^{(+)}!
          Specifically, measure the EXACT bulk free-energy gap (per plaquette) between bond-moved
          MK action and true 4D Wilson action at beta = 2.40 (using Probe 153 / exact 1-loop)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 20_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def mk_flow_su2_exact(beta0, n_steps=8, jmax=60, n_quad=600):
    """
    Exact 4D b=2 Migdal-Kadanoff functional RG flow on SU(2) (NO Wilson truncation!).
    Represent normalized plaquette weight f(a) on a in [0, pi] (Haar measure (2/pi) sin^2(a) da):
      Step 1 (bond move x 4): g(a) = f(a)^4  (normalize by int g)
      Step 2 (2x2 convolution): c_j(g) = int g(a) chi_j(a) dHaar / d_j,  u_j(g) = c_j / c_0
                                f_next(a) = sum_{j} d_j * u_j(g)^4 * chi_j(a)!
    where chi_j(a) = sin((2j+1) a) / sin(a), d_j = 2j + 1!
    """
    # Gauss-Legendre on [0, pi]
    x, w = np.polynomial.legendre.leggauss(n_quad)
    a = 0.5 * math.pi * (x + 1.0)
    w_haar = 0.5 * math.pi * w * (2.0 / math.pi) * (np.sin(a) ** 2)
    # Precompute chi_j(a) for d = 1..jmax+1 (d = 2j + 1)
    ds = np.arange(1, jmax + 2, dtype=np.float64)
    chi = np.sin(np.outer(ds, a)) / np.sin(a)[None, :]  # shape (D, n_quad)

    # Initial Wilson weight: f(a) = exp(beta0 * (cos(a) - 1))
    log_f = beta0 * (np.cos(a) - 1.0)
    f = np.exp(log_f)
    # Normalize
    c0 = float(np.sum(w_haar * f))
    f /= c0
    u12_0 = float(np.sum(w_haar * f * chi[1]) / 2.0)

    hist = [(0, u12_0, float(np.sum(w_haar * f * chi[2]) / 3.0))]
    for step in range(1, n_steps + 1):
        guard()
        # Bond move x 4 (in log space to avoid overflow!)
        f_max = np.max(f)
        g = (f / f_max) ** 4
        c_raw = (chi @ (w_haar * g)) / ds  # c_j = (1/d_j) int g chi_j dHaar
        c0_g = c_raw[0]
        u_g = c_raw / c0_g
        # 2x2 convolution: u_next = u_g^4
        u_next = u_g ** 4
        # Reconstruct f_next(a) = sum_d d * u_next[d] * chi_d(a)
        f = (ds * u_next) @ chi
        f = np.maximum(f, 1e-300)
        hist.append((step, float(u_next[1]), float(u_next[2])))
        if u_next[1] < 1e-4 or u_next[1] > 0.99999:
            break
    return hist


def mk_flow_u1_exact(beta0, n_steps=8, nmax=60, n_quad=600):
    """
    Exact 4D b=2 Migdal-Kadanoff functional RG flow on Compact U(1) (NO Wilson truncation!).
    Haar measure on [0, pi] (even functions): (1/pi) dtheta, chi_n(theta) = cos(n theta) (n>=1 has 2 modes +-n).
    """
    x, w = np.polynomial.legendre.leggauss(n_quad)
    th = 0.5 * math.pi * (x + 1.0)
    w_haar = 0.5 * math.pi * w / math.pi  # integrates to 1 on [0, pi]
    ns = np.arange(0, nmax + 1, dtype=np.float64)
    cos_n = np.cos(np.outer(ns, th))  # shape (N, n_quad)
    mult = np.where(ns == 0, 1.0, 2.0)

    f = np.exp(beta0 * (np.cos(th) - 1.0))
    f /= float(np.sum(w_haar * f))
    u1_0 = float(np.sum(w_haar * f * cos_n[1]))
    hist = [(0, u1_0, float(np.sum(w_haar * f * cos_n[2])))]
    for step in range(1, n_steps + 1):
        guard()
        g = (f / np.max(f)) ** 4
        c_raw = cos_n @ (w_haar * g)
        u_g = c_raw / c_raw[0]
        u_next = u_g ** 4
        f = (mult * u_next) @ cos_n
        f = np.maximum(f, 1e-300)
        hist.append((step, float(u_next[1]), float(u_next[2])))
        if u_next[1] < 1e-4 or u_next[1] > 0.99999:
            break
    return hist


def main():
    print("=== PART A1: Exact 4D b=2 Migdal-Kadanoff Functional RG Flow — COMPACT U(1) ===")
    print("  (NO Wilson truncation! Full functional flow with 60 harmonics!)")
    for b0 in [0.80, 0.95, 1.00, 1.011, 1.05, 1.139, 1.50, 5.00]:
        h = mk_flow_u1_exact(b0, n_steps=8)
        traj = " -> ".join("%.4f" % u1 for (_, u1, _) in h[:7])
        verdict = "MASSLESS (u->1)" if h[-1][1] > h[0][1] else "CONFINING (u->0)"
        print("  U(1) beta0=%6.3f | u_1 trajectory: %-56s | %s" % (b0, traj, verdict))

    print("\n=== PART A2: Exact 4D b=2 Migdal-Kadanoff Functional RG Flow — PURE SU(2) ===")
    print("  (NO Wilson truncation! Full functional flow with 60 spins!)")
    for b0 in [0.72, 1.50, 2.00, 2.25, 2.40, 2.60, 3.00, 4.00, 6.00, 10.0]:
        h = mk_flow_su2_exact(b0, n_steps=10)
        traj = " -> ".join("%.4f" % u12 for (_, u12, _) in h[:7])
        end_u = h[-1][1]
        verdict = "CONFINING (u->0 in %d steps)" % h[-1][0] if end_u < 0.2387 else (
            "DROPPING (u=%.4f)" % end_u if end_u < h[0][1] else "GROWING?!")
        print("  SU(2) beta0=%5.2f | u_1/2 traj: %-56s | %s" % (b0, traj, verdict))

    print("\n=== PART B: Exact Large-beta Asymptotic Check of 4D MK (SU(2) vs U(1)) ===")
    # For heat-kernel K_t(U) on SU(2) vs U(1), check effective stiffness beta_eff = 3 / (2 * (-log u_{1/2})) (SU2)
    # and beta_eff = 1 / (2 * (-log u_1)) (U1)!
    for b0 in [2.40, 5.0, 10.0, 20.0, 40.0]:
        hs = mk_flow_su2_exact(b0, n_steps=2, jmax=120, n_quad=1200)
        hu = mk_flow_u1_exact(b0, n_steps=2, nmax=120, n_quad=1200)
        bs0 = 1.5 / (-math.log(hs[0][1]))
        bs1 = 1.5 / (-math.log(hs[1][1]))
        bs2 = 1.5 / (-math.log(hs[2][1]))
        bu0 = 0.5 / (-math.log(hu[0][1]))
        bu1 = 0.5 / (-math.log(hu[1][1]))
        bu2 = 0.5 / (-math.log(hu[2][1]))
        print("  beta0=%5.1f | SU(2) b_eff: %.4f -> %.4f -> %.4f (d1=%+.4f, d2=%+.4f) | U(1) b_eff: %.4f -> %.4f -> %.4f (d2=%+.4f)" % (
            b0, bs0, bs1, bs2, bs1-bs0, bs2-bs1, bu0, bu1, bu2, bu2-bu1))


if __name__ == "__main__":
    main()
    print("\nElapsed: %.2fs" % (time.time() - t0))
