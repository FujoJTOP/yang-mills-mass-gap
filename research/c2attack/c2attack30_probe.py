# c2attack30_probe.py -- C2ATTACK-30: boundary-layer probe near theta=pi and identity test
import numpy as np
import sys
sys.path.insert(0, 'research/c2attack')
from c2attack30_final import run

t0 = __import__('time').time()
print("EST PEAK: 0.6 GB")

print("\n=== boundary layer near pi, m=4 ===")
print(" beta   S         argmax     pi-th*     (pi-th*)*beta   deficit    deficit*beta")
for b in [10.0, 20.0, 40.0, 80.0, 160.0, 320.0]:
    th, F, dF = run(b, 4, N=2000)
    k = int(np.argmax(dF))
    S = dF[k]
    deficit = np.sin(np.pi / 4) - S
    print("  %-6g %.9f %.5f  %.3e  %.4f   %.3e  %.4f" % (
        b, S, th[k], np.pi - th[k], (np.pi - th[k]) * b, deficit, deficit * b))

print("\n=== F'(pi-delta) at delta = c/beta (m=4) ===")
cs = [0.25, 0.5, 1, 2, 4, 8, 16, 32]
print("beta   " + "  ".join("c=%-6g" % c for c in cs))
for b in [20.0, 80.0, 320.0]:
    th, F, dF = run(b, 4, N=2000)
    row = []
    for c in cs:
        d = c / b
        i = int(round((np.pi - d) / (np.pi / (2 * 2000)) - 0.5))
        i = min(max(i, 0), 1999)
        row.append(dF[i])
    print("%-6g " % b + "  ".join("%.6f" % r for r in row))
print("sin(pi/4)=%.6f" % np.sin(np.pi / 4))

print("\n=== identity check  d_beta F' = -d_theta chi   (m=4) ===")
for b in [2.3, 10.0, 40.0]:
    N = 1200
    th, F0, dF0 = run(b, 4, N)
    # chi = -dF/dbeta via central difference with tiny step (analytic F, so use small h)
    h = 1e-3 * b
    th, Fp, _ = run(b + h, 4, N)
    _, Fm, _ = run(b - h, 4, N)
    chi = -(Fp - Fm) / (2 * h)
    dchi = np.gradient(chi, th)
    # d_beta F' via central difference of profiles
    _, Fp2, dFp = run(b + h, 4, N)
    _, Fm2, dFm = run(b - h, 4, N)
    dFpdb = (dFp - dFm) / (2 * h)
    sl = slice(40, N - 40)
    print("beta=%-5g  max|dF'/db + dchi/dth|=%.3e  scale=%.3e   (%.1fs)" % (
        b, np.max(np.abs(dFpdb[sl] + dchi[sl])), np.max(np.abs(dchi[sl])), __import__('time').time() - t0))
