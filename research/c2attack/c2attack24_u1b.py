# c2attack24_u1b.py -- U(1) comparison model, real arithmetic.
import time
import mpmath as mp

mp.mp.dps = 40
t0 = time.time()
print("EST PEAK: 0.0004 GB")
PI = mp.pi


def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD(%s) %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def coeffs(beta, m, kmax):
    I0 = mp.besseli(0, beta)
    p = [mp.besseli(k, beta) / I0 for k in range(kmax + 2)]
    B = [p[k] ** m for k in range(kmax + 1)]
    A = [mp.mpf('0.5') * (p[abs(k - 1)] + p[k + 1]) * (p[k] ** (m - 1)) for k in range(kmax + 1)]
    return A, B


def FdF(theta, A, B, m, kmax):
    # Z = B[0] + 2 sum_{k>=1} B[k] cos(k th); N similarly with A
    c = mp.cos(theta)
    z = B[0]; n = A[0]; dz = mp.mpf(0); dn = mp.mpf(0)
    ck_prev = mp.mpf(1); ck = c
    sk_prev = mp.mpf(0); sk = mp.sin(theta)
    for k in range(1, kmax + 1):
        z += 2 * B[k] * ck
        n += 2 * A[k] * ck
        dz += -2 * B[k] * k * sk
        dn += -2 * A[k] * k * sk
        # advance (k, k+1)
        ck_next = 2 * c * ck - ck_prev
        sk_next = 2 * c * sk - sk_prev
        ck_prev, ck = ck, ck_next
        sk_prev, sk = sk, sk_next
    F = m * (1 - n / z)
    dF = -m * (dn * z - n * dz) / (z * z)
    return F, dF


print("U(1) model: sup F_ab' vs sin(pi/m); Dmax = max(F'-sin(th/m))")
for m in (2, 4, 9, 16):
    tgt = mp.sin(PI / m)
    print("\n-- m=%d  target=%s --" % (m, mp.nstr(tgt, 12)))
    for bs in ["0.1", "1", "2.3", "5", "10", "20", "40"]:
        beta = mp.mpf(bs)
        kmax = int(70 + 16 * float(mp.sqrt(beta)))
        A, B = coeffs(beta, m, kmax)
        sup = mp.mpf(0); arg = mp.mpf(0); dmax = mp.mpf(-1e9)
        for j in range(1, 80):
            th = PI * mp.mpf(j) / 80
            _, d = FdF(th, A, B, m, kmax)
            if d > sup:
                sup, arg = d, th
            dv = d - mp.sin(th / m)
            if dv > dmax:
                dmax = dv
        print("  beta=%-4s sup=%-18s arg=%-7s margin=%-9s Dmax=%s" % (
            bs, mp.nstr(sup, 14), mp.nstr(arg, 6), mp.nstr(1 - sup / tgt, 6), mp.nstr(dmax, 7)))
        guard()

print("\ndone %.1fs" % (time.time() - t0))
