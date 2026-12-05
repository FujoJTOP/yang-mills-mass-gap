# c2attack30_identity.py -- C2ATTACK-30: numerical check of the exact identity
#    d/dbeta F'_beta(theta) = - d/dtheta Var_mu(A)        (A = sum_p (1-cos eps_p))
# and the shape of chi(theta)=Var(A) at several beta.
import numpy as np
import sys
sys.path.insert(0, 'research/c2attack')
from c2attack30_final import run

t0 = __import__('time').time()
print("EST PEAK: 0.6 GB")

N = 1200
for m in [4]:
    for b in [2.3, 10.0, 40.0]:
        h = 0.001 * b
        th, Fp, _ = run(b * (1 + h / b), m, N)     # F at beta+h
        _, Fm, _ = run(b * (1 - h / b), m, N)      # F at beta-h
        _, F0, dF0 = run(b, m, N)
        th2, Fp2, dFp = run(b * 1.05, m, N)
        _, Fm2, dFm = run(b / 1.05, m, N)
        # chi = -dF/dbeta ; d/dtheta chi from chi profile
        chi = -(Fp - Fm) / (2 * h)
        dchi = np.gradient(chi, th)
        # d/dbeta F' at fixed theta
        dFpdb = (dFp - dFm) / (2 * h)
        # compare on interior range
        sl = slice(50, N - 50)
        err = np.max(np.abs(dFpdb[sl] + dchi[sl]))
        scale = np.max(np.abs(dchi[sl]))
        print("m=%d beta=%-6g   max|d_beta F' + d_theta chi| = %.3e   (scale %.3e)   chi in [%.3f,%.3f]" % (
            m, b, err, scale, chi.min(), chi.max()))
        k = int(np.argmax(dF0))
        print("     argmax F' th*=%.4f ; chi(th*)=%.4f ; chi'(th*)=%.4f ; chi max at th=%.4f (chi=%.4f)" % (
            th[k], chi[k], dchi[k], th[int(np.argmax(chi))], chi.max()))
        print("     S'=-chi'(th*) = %.5f  (should be >0)" % (-dchi[k]))
        # chi profile summary
        idx = [int(N * f) for f in [0.02, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.98]]
        print("     chi at th/pi = " + ", ".join("%.2f:%.4f" % (th[i] / np.pi, chi[i]) for i in idx))
        print("     (%.1fs)" % (__import__('time').time() - t0))
