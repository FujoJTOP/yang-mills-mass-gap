# c2attack30_scan.py -- C2ATTACK-30: fine beta-scan of S(beta) for m=4,9,16
import numpy as np
import sys
sys.path.insert(0, 'research/c2attack')
from c2attack30_final import run

t0 = __import__('time').time()
print("EST PEAK: 0.8 GB")

bs = [0.12, 0.2, 0.35, 0.6, 1.0, 1.5, 2.3, 3.5, 5, 7, 10, 14, 20, 28, 40, 56, 80, 113, 160, 226, 320, 450]
for m in [4, 9, 16]:
    print("\n--- m=%d ---" % m)
    prev = None
    for b in bs:
        N = 1600
        th, F, dF = run(float(b), m, N)
        k = int(np.argmax(dF))
        S = float(dF[k])
        flag = ""
        if prev is not None and S < prev:
            flag = "  *** DECREASE ***"
        print("  beta=%-6g S=%.10f argmax=%.5f%s" % (b, S, th[k], flag))
        prev = S
        if __import__('time').time() - t0 > 200:
            print("TIME GUARD"); raise SystemExit(3)
print("\ndone %.1fs" % (__import__('time').time() - t0))
