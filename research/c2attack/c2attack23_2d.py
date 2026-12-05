# c2attack23_2d.py -- (P) acid test on the 2D Wilson-closed (Migdal-form) model.
# Model: S_b = beta' S_W^{(c)}, c_{1/2}(beta') = c_{1/2}(beta)^{b^2}, c_{1/2}(x)=I_2(x)/I_1(x).
# Then psi(theta) = f'(beta) (1-cos theta), Delta(s) = 2 f' cos s, so
#   (P) <=> f' <= 1, and  min_s K/(2cos s) = 1 - f'.
# AGENTS.md 7.1: EST PEAK printed. Memory: scalars only.
import numpy as np
from scipy.special import ive
from scipy.optimize import brentq

print("EST PEAK: 0.0000 GB")


def c1h(x):
    return ive(2.0, x) / ive(1.0, x)


def beta_prime(beta, b):
    target = c1h(beta) ** (b * b)
    lt = np.log(target)
    hi = 1.0
    while np.log(c1h(hi)) < lt:
        hi *= 2.0
        if hi > 1e8:
            break
    lo = 1e-300
    return brentq(lambda x: np.log(c1h(x)) - lt, lo, hi,
                  xtol=1e-310, rtol=8.9e-16, maxiter=600)


def fprime(beta, b):
    h = 2e-4 * max(beta, 1e-3)
    return (beta_prime(beta + h, b) - beta_prime(beta - h, b)) / (2 * h)


BETAS = [0.1, 1.0, 2.3, 10.0, 20.0]
print("=== 2D Wilson-closed model: f'(beta), and min_s K/(2cos s) = 1 - f' ===")
print("%-4s %-8s %-16s %-16s %-10s" % ("b", "beta", "f=beta'", "f'", "1-f'"))
rows = []
for b in (2, 3, 4):
    for beta in BETAS:
        fp = fprime(beta, b)
        f = beta_prime(beta, b)
        rows.append((b, beta, f, fp, 1.0 - fp))
        print("%-4d %-8.3f %-16.8f %-16.8f %-10.6f" % (b, beta, f, fp, 1.0 - fp))

print("\n=== sup f' on a dense grid (must stay < 1) ===")
for b in (2, 3, 4):
    betas = np.exp(np.linspace(np.log(0.05), np.log(40.0), 45))
    vals = [fprime(x, b) for x in betas]
    i = int(np.argmax(vals))
    print("b=%d : sup f' = %.6f at beta=%.4f  (1-sup = %.6f)" %
          (b, vals[i], betas[i], 1.0 - vals[i]))

print("\n=== table for doc (min ratio) ===")
for b in (2, 3, 4):
    line = []
    for beta in BETAS:
        line.append("%.6f" % (1.0 - fprime(beta, b)))
    print("b=%d  ratios: %s" % (b, "  ".join(line)))
print("done")
