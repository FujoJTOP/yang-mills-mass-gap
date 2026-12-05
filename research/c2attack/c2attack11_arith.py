# -*- coding: utf-8 -*-
"""C2ATTACK-11: flat-sector reduction -- scalar arithmetic checks.

Pure scalar arithmetic (no arrays).  Outputs:
  (1) window-top values: a(beta), L0(beta), omega_toron = 4/(beta L0^3),
      omega_perp = 2 sin(pi/L0)  (free transverse Hessian energy, C2ATTACK-6 A.4);
  (2) ratio omega_perp/a at L0, and the threshold L*/L0 where 2 sin(pi/L*) = a
      (so for L > L* the transverse perturbative gap falls below the target);
  (3) omega_toron/a at L0 (the full-gap bound is vacuous);
  (4) toy-model flat-direction energy (2 pi/L)^2/(2M) vs non-flat gap omega=1.
"""
import time
import math

t0 = time.time()


def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)


print("EST PEAK: 0.0000 GB (pure scalar arithmetic)")
print("DIMCHECK: N/A (pure arithmetic, no lattice operator)")

GAMMA = 3.0 * math.pi ** 2 / 11.0          # 2.691710291206...
Q = 51.0 / 121.0                           # 0.4214876033...
BK = 6.391e-9                              # certified endpoint (C2E1-3)


def a_of(beta):
    return math.exp(-GAMMA * beta) * beta ** Q


def L0_of(beta):
    return math.exp(GAMMA * (beta - BK))


def threshold_L(beta):
    """L* > 0 with 2 sin(pi/L*) = a(beta); bisection in log L."""
    target = a_of(beta)
    lo, hi = 1.0, 1e20
    for _ in range(300):
        mid = math.sqrt(lo * hi)
        if 2.0 * math.sin(math.pi / mid) > target:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


print("beta        L0            a(beta)       omega_toron    omega_perp    wp/a       wtor/a")
for beta in (1.0, 2.3, 3.0, 5.0, 10.0):
    guard()
    L = L0_of(beta)
    av = a_of(beta)
    wt = 4.0 / (beta * L ** 3)
    wp = 2.0 * math.sin(math.pi / L)
    print("%-10.3f %-13.6g %-13.6g %-14.6g %-13.6g %-10.4g %-10.4g"
          % (beta, L, av, wt, wp, wp / av, wt / av))

print()
print("beta        L*/L0          L*             (2 sin(pi/L*) = a)")
for beta in (2.3, 3.0, 5.0, 10.0):
    guard()
    Ls = threshold_L(beta)
    print("%-10.3f %-13.6g %-14.6g" % (beta, Ls / L0_of(beta), Ls))

print()
print("toy: L        E_flat=(2pi/L)^2/(2M)   nonflat gap omega=1   E_flat < omega?")
for L in (10, 100, 1000, 10000):
    guard()
    eflat = (2.0 * math.pi / L) ** 2 / 2.0
    print("%-12d %-24.6g %-21.1f %s" % (L, eflat, 1.0, eflat < 1.0))

print()
print("MEM-GUARD-free scalar job: elapsed %.3f s" % (time.time() - t0))
