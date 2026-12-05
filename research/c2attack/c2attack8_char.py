# -*- coding: utf-8 -*-
# C2ATTACK-8 fix: full half-integer character sum + stable Bessel ratio.
import time
import numpy as np
from scipy.special import iv, ive

t0 = time.time()
print("EST PEAK: < 0.05 GB")
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0)); raise SystemExit(3)

print("\n=== (1) e^{x/2 tr U} = sum_{n>=1} n*(2 I_n(x)/x) chi_{(n-1)/2}(U); at U=1: (2/x) sum n^2 I_n = e^x ===")
for x in [0.5, 1.0, 2.3, 10.0]:
    s = 0.0
    for n in range(1, 200):
        s += n * n * iv(n, x)
    lhs = (2.0 / x) * s
    print("  x=%5.2f  (2/x)*sum_{n>=1} n^2 I_n = %.15e   e^x = %.15e   rel.err = %.2e"
          % (x, lhs, np.exp(x), abs(lhs - np.exp(x)) / np.exp(x)))
    guard()

print("\n=== (2) 1 - c_{1/2}(x) = 1 - I_2/I_1  vs  3/(2x) (stable via ive) ===")
for x in [1.0, 10.0, 1e2, 1e3, 1e4, 1e6, 1e8]:
    c = ive(2, x) / ive(1, x)
    print("  x=%9.2e   1-c = %.6e   3/(2x) = %.6e   ratio = %.6f"
          % (x, 1.0 - c, 1.5 / x, (1.0 - c) / (1.5 / x)))
    guard()

print("\n=== (3) window: L0, omega=4/(beta L0^3), a, ratio, 1-c(beta L0^3) ===")
g = 3 * np.pi ** 2 / 11
q = 51.0 / 121.0
bK = 6.391e-9
print("  gamma*=%.12f q=%.12f beta_K=%.3e" % (g, q, bK))
print("  %5s %14s %14s %14s %14s %14s %14s" % ("beta", "L0", "omega", "a", "omega/a", "1-c(x)", "(1-c)/a"))
for beta in [2.3, 3.0, 5.0, 10.0]:
    L0 = np.exp(g * (beta - bK))
    om = 4.0 / (beta * L0 ** 3)
    a = np.exp(-g * beta) * beta ** q
    x = beta * L0 ** 3
    dc = (1.0 - ive(2, x) / ive(1, x)) if x < 1e8 else 1.5 / x
    print("  %5.1f %14.6e %14.6e %14.6e %14.6e %14.6e %14.6e" % (beta, L0, om, a, om / a, dc, dc / a))
    guard()
print("  asymptotic: (1-c)/omega -> 3/8 = 0.375;  (1-c)/a ~ e^{-2 gamma* beta}")

print("\n=== (4) exact constant-mode potential ===")
rng = np.random.default_rng(20261130)
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]],complex); sz=np.array([[1,0],[0,-1]],complex)
sig=[sx,sy,sz]; maxerr=0.0
for _ in range(2000):
    al=rng.uniform(0,np.pi); be=rng.uniform(0,np.pi)
    n1=rng.normal(size=3); n2=rng.normal(size=3); n1/=np.linalg.norm(n1); n2/=np.linalg.norm(n2)
    U=np.cos(al/2)*np.eye(2)+1j*np.sin(al/2)*sum(n1[i]*sig[i] for i in range(3))
    V=np.cos(be/2)*np.eye(2)+1j*np.sin(be/2)*sum(n2[i]*sig[i] for i in range(3))
    lhs=1.0-0.5*np.trace(U@V@U.conj().T@V.conj().T).real
    rhs=2*np.sin(al/2)**2*np.sin(be/2)**2*np.sin(np.arccos(np.clip(n1@n2,-1,1)))**2
    maxerr=max(maxerr,abs(lhs-rhs))
print("  max |lhs-rhs| over 2000 random pairs = %.3e" % maxerr)
print("\nelapsed %.2f s" % (time.time()-t0))

