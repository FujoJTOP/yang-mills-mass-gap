# c2attack30_table.py -- C2ATTACK-30: required table S(beta)=sup_theta F'_beta(theta)
#   m=4,9,16 ; beta=0.1,1,2.3,10,20,40,80,160,320 ; margin, argmax, S/sin(pi/m)
import numpy as np
import time
import mpmath as mp
import sys
sys.path.insert(0, 'research/c2attack')
from c2attack30_final import run

mp.mp.dps = 30
t0 = time.time()
print("EST PEAK: 0.6 GB")

BETAS = ["0.1", "1", "2.3", "10", "20", "40", "80", "160", "320"]

print("\n=== S(beta) = sup_theta F'_beta(theta) ; margin = 1 - S/sin(pi/m) ===")
rows = []
for m in [4, 9, 16]:
    tgt = float(mp.sin(mp.pi / m))
    print("\n--- m=%d   target sin(pi/%d) = %.12f ---" % (m, m, tgt))
    print(" beta      S(beta)              argmax     margin      margin*beta   S/target")
    prev = None
    for bs in BETAS:
        beta = float(bs)
        th, F, dF = run(beta, m, N=1600)
        k = int(np.argmax(dF))
        d = float(dF[k])
        x = float(th[k])
        marg = 1 - d / tgt
        dS = "---" if prev is None else "%.3e" % (d - prev)
        print("  %-7s %-20.12f %-10.5f %-11.3e %-13.4f %.9f   dS=%s" % (
            bs, d, x, marg, marg * beta, d / tgt, dS))
        rows.append((m, bs, d, x, marg))
        prev = d
        if time.time() - t0 > 210:
            print("TIME GUARD"); raise SystemExit(3)

print("\n=== adjacent monotonicity check ===")
for m in [4, 9, 16]:
    sub = [r for r in rows if r[0] == m]
    ok = all(sub[i + 1][2] >= sub[i][2] for i in range(len(sub) - 1))
    print("  m=%d : %s" % (m, "MONOTONE on grid" if ok else "*** DECREASE ***"))

print("\ndone %.1fs" % (time.time() - t0))
