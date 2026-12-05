# c2attack29_B2.py -- C2ATTACK-29: reliable extraction of B(t) = 1/beta-coefficient of log(-g_m').
#   resid(beta,t) = beta*[log(-g') - (beta m cos(t/m) + log beta - (m-1)/2 log(beta cos(t/m))
#                                  + log sin(t/m))]
#                = beta*A + B(t) + C(t)/beta + ...
#   Fit in 1/beta to get B(t) up to the unknown constant A (only differences in t are meaningful).
#   m=2 exact check: B(t) = -3/(16 cos(t/2)).
import sys
import time
import mpmath as mp

DPS = int(sys.argv[1]) if len(sys.argv) > 1 else 140
mp.mp.dps = DPS
t0 = time.time()
PI = mp.pi
print("EST PEAK: 0.0000 GB (mpmath scalars, dps=%d)" % DPS)

_ih = {}


def guard(tag=""):
    if time.time() - t0 > 850:
        print("TIME GUARD(%s) at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def get_ih(beta):
    key = str(beta)
    if key not in _ih:
        NM = int(1.5 * float(beta)) + 80
        e = mp.e ** (-mp.mpf(beta))
        _ih[key] = (NM, [mp.besseli(n, mp.mpf(beta)) * e for n in range(NM + 2)])
    return _ih[key]


def resid(beta, m, t):
    beta = mp.mpf(beta)
    NM, ih = get_ih(beta)
    i1 = ih[1]
    r = [mp.mpf(0)] + [ih[n] / i1 for n in range(1, NM + 1)]
    Sig = mp.mpf(0)
    for n in range(1, NM + 1):
        Sig += mp.mpf(n) * r[n] ** m * mp.sin(n * t)
    L = mp.log(2) + m * beta + m * mp.log(i1) + mp.log(Sig)
    c = mp.cos(t / m)
    main = beta * m * c + mp.log(beta) - mp.mpf(m - 1) / 2 * mp.log(beta * c) + mp.log(mp.sin(t / m))
    return beta * (L - main)


def B_from_betas(m, t, betas):
    """solve r = A + B/b + C/b^2 (3 betas) -> B ; or least squares with more."""
    n = len(betas)
    rs = [resid(b, m, t) for b in betas]
    # least squares on basis [1, 1/b, 1/b^2, 1/b^3] if n>=4 else exact solve
    bs = [mp.mpf(b) for b in betas]
    cols = 3 if n == 3 else 4
    basis = []
    for b in bs:
        row = [mp.mpf(1)]
        for k in range(1, cols):
            row.append(1 / b ** k)
        basis.append(row)
    # normal equations
    A = mp.matrix(cols, cols)
    rhs = mp.matrix(cols, 1)
    for i in range(cols):
        for j in range(cols):
            A[i, j] = sum(basis[s][i] * basis[s][j] for s in range(n))
        rhs[i] = sum(basis[s][i] * rs[s] for s in range(n))
    sol = mp.lu_solve(A, rhs)
    return sol[1], sol


print("\n== (C0) m=2 exact check: resid(t)-resid(0.4) vs -3/(16c(t)) + 3/(16c(0.4)) ==")
for bs in ("20", "40", "80"):
    print("   beta=%s" % bs)
    r0 = resid(bs, 2, mp.mpf("0.4"))
    for ts in ("0.8", "1.2", "1.7", "2.2"):
        t = mp.mpf(ts)
        r = resid(bs, 2, t)
        pred = -mp.mpf(3) / (16 * mp.cos(t / 2)) + mp.mpf(3) / (16 * mp.cos(mp.mpf("0.4") / 2))
        print("      t=%-4s  resid-diff=%-18s  pred=%-18s  err=%s" % (
            ts, mp.nstr(r - r0, 14), mp.nstr(pred, 14), mp.nstr((r - r0) - pred, 6)))
    guard("C0")

print("\n== (C1) B(t)-B(t0) from 1/beta fits, m=4 / m=9 ==")
for m in (4, 9):
    print("   -- m=%d --" % m)
    tt0 = mp.mpf("0.4")
    B0 = None
    for ts in ("0.8", "1.2", "1.7", "2.2", "2.7"):
        t = mp.mpf(ts)
        Bval, sol = B_from_betas(m, t, [20, 40, 80, 160])
        if B0 is None:
            B0 = Bval
        print("      t=%-4s  B(t)-B(0.4)=%-18s   (fit coeffs A,B,C,D: %s)" % (
            ts, mp.nstr(Bval - B0, 12), ", ".join(mp.nstr(x, 8) for x in sol)))
        guard("C1")
guard("end")

print("\ndone %.1fs" % (time.time() - t0))
