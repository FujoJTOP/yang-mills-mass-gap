# c2attack30_large.py -- C2ATTACK-30: large-beta behaviour of argmax and chi' crossing (m=4)
import numpy as np
import sys
sys.path.insert(0, 'research/c2attack')
from c2attack30_final import run

t0 = __import__('time').time()
print("EST PEAK: 1.6 GB")

for b, N in [(320.0, 2400), (500.0, 3000), (700.0, 3400), (1000.0, 4000)]:
    th, F, dF = run(b, 4, N)
    k = int(np.argmax(dF))
    S = float(dF[k])
    # chi profile
    h = 2e-3 * b
    _, Fp, _ = run(b + h, 4, N)
    _, Fm, _ = run(b - h, 4, N)
    chi = -(Fp - Fm) / (2 * h)
    dchi = np.gradient(chi, th)
    pos = dchi > 0
    pos[:4] = False; pos[-4:] = False
    # last index where positive
    idx = np.where(pos)[0]
    thc = th[idx[-1]] if len(idx) else 0.0
    print("beta=%-6g N=%d  S=%.9f  th*=%.5f  (pi-th*)*beta=%.3f  deficit*beta=%.4f  thc/pi=%.5f  (pi-thc)*beta=%.3f  (%.1fs)" % (
        b, N, S, th[k], (np.pi - th[k]) * b, (np.sin(np.pi / 4) - S) * b, thc / np.pi, (np.pi - thc) * b,
        __import__('time').time() - t0))
    if __import__('time').time() - t0 > 220:
        print("TIME GUARD"); raise SystemExit(3)
