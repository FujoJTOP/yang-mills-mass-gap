# c2attack30_chiprime.py -- C2ATTACK-30: where is d/dtheta Var(A) positive?  compare with argmax of F'
import numpy as np
import sys
sys.path.insert(0, 'research/c2attack')
from c2attack30_final import run

t0 = __import__('time').time()
print("EST PEAK: 0.8 GB")

print("\n  m   beta    argmax(F')   sign regions of chi'  (theta/pi ranges)")
for m in [2, 4, 9, 16]:
    for b in [1.0, 2.3, 10.0, 40.0, 160.0]:
        N = 1200
        th, F0, dF0 = run(b, m, N)
        h = 1e-3 * b
        _, Fp, _ = run(b + h, m, N)
        _, Fm, _ = run(b - h, m, N)
        chi = -(Fp - Fm) / (2 * h)
        dchi = np.gradient(chi, th)
        k = int(np.argmax(dF0))
        # find intervals where dchi>0
        pos = dchi > 0
        # ignore endpoints noise
        pos[:5] = False; pos[-5:] = False
        runs = []
        i = 0
        while i < N:
            if pos[i]:
                j = i
                while j < N and pos[j]:
                    j += 1
                runs.append((th[i] / np.pi, th[j - 1] / np.pi))
                i = j
            else:
                i += 1
        print("  %-3d %-6g %8.4f     %s" % (m, b, th[k] / np.pi,
              ("; ".join("[%.3f,%.3f]" % r for r in runs) if runs else "chi'<0 everywhere")))
        if __import__('time').time() - t0 > 200:
            print("TIME GUARD"); raise SystemExit(3)
print("\ndone %.1fs" % (__import__('time').time() - t0))
