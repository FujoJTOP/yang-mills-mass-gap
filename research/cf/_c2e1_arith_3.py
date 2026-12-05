"""C2E1 round 3: C-2 delivery-form arithmetic under the two-gap accounting.
Pure scalars; no lattice arrays. AGENTS 7.1/7.5: EST PEAK + time guard.
"""
import math
import time

t0 = time.time()


def guard():
    if time.time() - t0 > 100:
        print("TIME GUARD")
        raise SystemExit(3)


print("EST PEAK: 0.000001 GB (pure scalar arithmetic, no arrays)")

gamma = 3.0 * math.pi ** 2 / 11.0
b0 = 11.0 / (24.0 * math.pi ** 2)
Delta = 8.0 * b0 * math.log(2.0)
q = 51.0 / 121.0
amax = math.exp(-gamma * (q / gamma)) * (q / gamma) ** q
beta_c = 6.391e-9
beta_1 = beta_c + math.log(2.0) / gamma

print("gamma   = %.12f" % gamma)
print("Delta   = %.12f" % Delta)
print("q       = %.12f" % q)
print("a_max   = %.12f" % amax)
print("1/(2amax)= %.12f" % (1.0 / (2.0 * amax)))
print("beta_c  = %.6e" % beta_c)
print("beta_1  = %.12f" % beta_1)


def a_of(b):
    return math.exp(-gamma * b) * b ** q


print("")
print("beta          K=(b-bc)/D   L0=e^{g(b-bc)}  ceil(L0)  2^{ceilK}  ratio(old 0.007)")
for beta in [1.0 / 9.0, beta_1, 0.5, 1.0, 2.0, 2.3, 2.5, 3.0, 10.0]:
    guard()
    K = (beta - beta_c) / Delta
    L0 = math.exp(gamma * (beta - beta_c))
    L0i = 2 ** math.ceil(K)
    old = math.exp(gamma * (beta - 0.007))
    print("%12.9f  %12.6f  %14.6f  %8d  %8d  %12.6f"
          % (beta, K, L0, math.ceil(L0), L0i, L0 / old))
    assert abs(math.exp(gamma * (beta - beta_c)) - L0) < 1e-9

print("")
print("checks")
print("a(1/9)=%.9e  1/a=%.9e" % (a_of(1.0 / 9.0), 1.0 / a_of(1.0 / 9.0)))
print("a(1)=%.9e  1/a=%.9e" % (a_of(1.0), 1.0 / a_of(1.0)))
print("a_max at beta=q/gamma=%.9f" % (q / gamma))
print("L0(1/9)=%.9f (<2 => head empty at 1/9)" % math.exp(gamma * (1.0 / 9.0 - beta_c)))
print("L0(beta_1)=%.12f" % math.exp(gamma * (beta_1 - beta_c)))
print("e^{gamma*(1/36-0.007)} = %.12f" % math.exp(gamma * (1.0 / 36.0 - 0.007)))
print("e^{gamma*(0.007-6.391e-9)} = %.12f" % math.exp(gamma * (0.007 - beta_c)))
print("done %.3f s" % (time.time() - t0))
