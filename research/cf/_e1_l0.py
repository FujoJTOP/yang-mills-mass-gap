"""C2VW/E1: explicit L0(beta) arithmetic. Pure scalars; no lattice arrays.
AGENTS.md 7.1/7.5: EST PEAK printed, time guard present.
"""
import math
import time

t0 = time.time()


def guard():
    if time.time() - t0 > 100:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)


print("EST PEAK: 0.000001 GB (pure scalar arithmetic, no arrays)")

b0 = 11.0 / (24.0 * math.pi ** 2)
gamma = 1.0 / (8.0 * b0)          # 3 pi^2 / 11
Delta = 8.0 * b0 * math.log(2.0)  # one-loop beta decrement per blocking (b=2)
q = 51.0 / 121.0
bstar = 1.0 / 36.0
amax = math.exp(-gamma * (q / gamma)) * (q / gamma) ** q

print("b0      = %.12f" % b0)
print("gamma   = %.12f" % gamma)
print("Delta   = %.12f" % Delta)
print("gamma*Delta = %.12f   ln2 = %.12f" % (gamma * Delta, math.log(2.0)))
print("q       = %.12f" % q)
print("beta*   = %.12f" % bstar)
print("a_max   = %.12f" % amax)
print("1/(2 a_max) = %.12f" % (1.0 / (2.0 * amax)))
print("beta* + Delta = %.12f  (L0 = 2 up to here)" % (bstar + Delta))


def a_of(beta):
    return math.exp(-gamma * beta) * beta ** q


print("")
print(" beta            K        ceilK   L0=2^ceilK   floor(log2 L0)  lnL0            gamma(b-b*)    L0/exp(g(b-b*))")
betas = [bstar, 1.0 / 9.0, 0.2, bstar + Delta, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0]
for beta in betas:
    guard()
    K = (beta - bstar) / Delta
    cK = math.ceil(K)
    L0 = 2 ** cK
    fl = math.floor(math.log2(L0) + 1e-12)
    e = gamma * (beta - bstar)
    print("%8.6f  %10.5f  %6d  %12d  %10d  %14.9f  %12.6f  %12.6f"
          % (beta, K, cK, L0, fl, math.log(L0), e, L0 / math.exp(e)))
    assert fl >= K - 1e-12, "reachability violated"
    assert L0 >= math.exp(e) - 1e-9 and L0 < 2.0 * math.exp(e) + 1e-9, "two-sided bound violated"

print("")
print(" explicit a(beta), 1/a, and L0/(C_-/a) with C_- = exp(-gamma beta*) beta^q")
for beta in [1.0 / 9.0, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0]:
    guard()
    ab = a_of(beta)
    K = (beta - bstar) / Delta
    L0 = 2 ** math.ceil(K)
    Cm = math.exp(-gamma * bstar) * beta ** q
    print("beta=%8.6f  a=%.9e  1/a=%.8e  C_-=%.9f  L0/(C_-/a)=%.9f"
          % (beta, ab, 1.0 / ab, Cm, L0 / (Cm / ab)))

print("")
print(" boundary checks")
print("L0(1/9) = %d" % (2 ** math.ceil((1.0 / 9.0 - bstar) / Delta)))
print("L0(0.285) = %d ; L0(0.286) = %d" % (2 ** math.ceil((0.285 - bstar) / Delta),
                                           2 ** math.ceil((0.286 - bstar) / Delta)))
print("done in %.3f s" % (time.time() - t0))
