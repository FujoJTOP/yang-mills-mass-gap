# c2attack29_B3.py -- C2ATTACK-29: extrapolate the 1/beta coefficient B(t) of log(-g_m').
#   resid(beta,t) = beta*[log(-g') - (beta m cos(t/m)+log beta-(m-1)/2 log(beta cos(t/m))+log sin(t/m))]
#                = beta*A + B(t) + C(t)/beta + D(t)/beta^2
#   so  d(beta,t) := resid(beta,t)-resid(beta,t0) = dB + dC/beta + dD/beta^2.
import sys
import time
import mpmath as mp

DPS = int(sys.argv[1]) if len(sys.argv) > 1 else 150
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
        NM = int(1.5 * float(beta)) + 90
        e = mp.e ** (-mp.mpf(beta))
        _ih[key] = (NM, [mp.besseli(n, mp.mpf(beta)) * e for n in range(NM + 2)])
    return _ih[key]


def resid(beta, m, t):
    beta = mp.mpf(beta)
    NM, ih = get_ih(beta)
    i1 = ih[1]
    Sig = mp.mpf(0)
    for n in range(1, NM + 1):
        Sig += mp.mpf(n) * (ih[n] / i1) ** m * mp.sin(n * t)
    L = mp.log(2) + m * beta + m * mp.log(i1) + mp.log(Sig)
    c = mp.cos(t / m)
    main = beta * m * c + mp.log(beta) - mp.mpf(m - 1) / 2 * mp.log(beta * c) + mp.log(mp.sin(t / m))
    return beta * (L - main)


def extrap(m, t, t0v, betas):
    """fit d = dB + dC/b + dD/b^2  (3 unknowns) using 3 largest betas; return dB."""
    ds = [resid(b, m, t) - resid(b, m, t0v) for b in betas]
    bs = [mp.mpf(b) for b in betas]
    A = mp.matrix(3, 3)
    rhs = mp.matrix(3, 1)
    for i in range(3):
        for j in range(3):
            A[i, j] = sum((1 / b) ** (i + j) for b in bs)
        rhs[i] = sum((1 / b) ** i * d for b, d in zip(bs, ds))
    sol = mp.lu_solve(A, rhs)
    return sol[0], ds


# m=2 exact check first
print("\n== (D0) m=2: extrapolated dB vs exact -3/(16c)+3/(16c0) ==")
t0v = mp.mpf("0.4")
for ts in ("0.8", "1.2", "1.7", "2.2", "2.7"):
    t = mp.mpf(ts)
    dB, ds = extrap(2, t, t0v, [20, 40, 80])
    exact = -mp.mpf(3) / (16 * mp.cos(t / 2)) + mp.mpf(3) / (16 * mp.cos(t0v / 2))
    print("   t=%-4s dB=%-18s exact=%-18s err=%s" % (ts, mp.nstr(dB, 14), mp.nstr(exact, 14), mp.nstr(dB - exact, 6)))
guard("D0")

print("\n== (D1) m=4, m=9: extrapolated dB(t) = B(t)-B(0.4) ==")
for m in (4, 9):
    print("   -- m=%d --" % m)
    for ts in ("0.8", "1.2", "1.7", "2.2", "2.7", "3.0"):
        t = mp.mpf(ts)
        dB, ds = extrap(m, t, t0v, [40, 80, 160])
        dB2, _ = extrap(m, t, t0v, [20, 40, 80])
        print("      t=%-4s  dB(40,80,160)=%-18s  dB(20,40,80)=%-18s" % (ts, mp.nstr(dB, 12), mp.nstr(dB2, 12)))
        guard("D1")
print("\ndone %.1fs" % (time.time() - t0))
