# C2ATTACK-22 (J): psi_m 的递推核对（m=2,3）—— 本文 §8 的候选工具
import time
import mpmath as mp

mp.mp.dps = 45
t0 = time.time()
pi = mp.pi
print("EST PEAK: 0.0000 GB, dps=45")


def guard(tag=""):
    if time.time() - t0 > 205:
        print("TIME GUARD", tag, "%.0fs" % (time.time() - t0))
        raise SystemExit(3)


def makeF(beta, m, nmax):
    I1 = mp.besseli(1, beta)
    r = [mp.mpf(0)] * (nmax + 2)
    for n in range(1, nmax + 2):
        r[n] = n * mp.besseli(n, beta) / I1
    A = [mp.mpf(0)] * (nmax + 1)
    B = [mp.mpf(0)] * (nmax + 1)
    for n in range(1, nmax + 1):
        p = r[n] ** (m - 1) if m > 1 else mp.mpf(1)
        A[n] = mp.mpf('0.5') * (r[n - 1] + r[n + 1]) * p * mp.mpf(n) ** (1 - m)
        B[n] = r[n] ** m * mp.mpf(n) ** (1 - m)

    def F(theta):
        st = mp.sin(theta)
        ct = mp.cos(theta)
        num = den = mp.mpf(0)
        if abs(st) < mp.mpf('1e-45'):
            for n in range(1, nmax + 1):
                chi = mp.mpf(n) if ct >= 0 else mp.mpf(((-1) ** (n + 1)) * n)
                num += A[n] * chi
                den += B[n] * chi
        else:
            for n in range(1, nmax + 1):
                chi = mp.sin(n * theta) / st
                num += A[n] * chi
                den += B[n] * chi
        return m * (1 - num / den)

    return F


def rho(beta, mm, th, nmax=300):
    """w_b^{(mm)} 的字符级数（未归一化）"""
    s = mp.sin(th)
    tot = mp.mpf(0)
    for n in range(1, nmax + 1):
        tot += n * mp.besseli(n, beta) ** mm * mp.sin(n * th) / s
    return tot


def psi_rec(beta, m, th, nmax=260):
    """psi_m via recursion (m>=2)"""
    s = mp.sin(th)
    c = mp.cos(th)
    num = den = mp.mpf(0)
    K = 160
    for k in range(1, K + 1):
        tw = pi * mp.mpf(k) / (K + 1)
        B = s * mp.sin(tw)
        f = mp.sin(tw) * rho(beta, m - 1, tw, nmax) * mp.e ** (-beta * (1 - c * mp.cos(tw))) * mp.sinh(beta * B)
        psi_prev = mp.mpf(0)
        # psi_{m-1}(tw)
        F = makeF(beta, m - 1, nmax)
        psi_prev = F(tw)
        val = psi_prev + 1 - c * mp.cos(tw) - B * (mp.cosh(beta * B) / mp.sinh(beta * B) if B > 0 else 0)
        if B == 0:
            val = psi_prev + 1 - c * mp.cos(tw)
        num += f * val
        den += f
    return 1 / beta + num / den


def psi_rec2(beta, th):
    """m=2 专用：rho_1 = e^{-beta(1-cos t)}，psi_1=1-cos t"""
    s = mp.sin(th)
    c = mp.cos(th)
    num = den = mp.mpf(0)
    K = 200
    for k in range(1, K + 1):
        tw = pi * mp.mpf(k) / (K + 1)
        B = s * mp.sin(tw)
        f = mp.sin(tw) * mp.e ** (-beta * (1 - mp.cos(tw))) * mp.e ** (-beta * (1 - c * mp.cos(tw))) * mp.sinh(beta * B)
        val = (1 - mp.cos(tw)) + 1 - c * mp.cos(tw) - B * mp.cosh(beta * B) / mp.sinh(beta * B)
        num += f * val
        den += f
    return 1 / beta + num / den


for beta_s in ["1", "2.3", "10"]:
    beta = mp.mpf(beta_s)
    for th_s in ["1.0471975511965976", "1.5707963267948966", "2.0943951023931953"]:
        th = mp.mpf(th_s)
        F2 = makeF(beta, 2, 240)
        rec = psi_rec2(beta, th)
        print("  beta=%-4s th=%-6s  psi_2=%-18s  rec=%-18s  diff=%s" % (
            beta_s, mp.nstr(th, 6), mp.nstr(F2(th), 14), mp.nstr(rec, 14), mp.nstr(F2(th) - rec, 4)))
        guard(beta_s)

print("done %.1fs" % (time.time() - t0))
