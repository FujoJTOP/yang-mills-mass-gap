# C2ATTACK-27: Delta_m(s) = psi_m(pi-s) - psi_m(s) 的 m-单调性
# 目标: Delta_m <= Delta_{m-1}  (m>=2, s in [0,pi/2], beta>0)
# 公式: psi_m(theta) = m + m/beta - m * (sum_n n u_n^m r_n chi_n) / (sum_n n u_n^m chi_n)
#   u_n = I_n(beta)/I_1(beta),  r_n = I_n'/I_n = (I_{n-1}+I_{n+1})/(2 I_n)
#   chi_n(theta) = sin(n theta)/sin(theta),  chi_n(0)=n, chi_n(pi)=(-1)^{n+1} n
# 只用 float64 做扫描; 抽查用 mpmath.
import time
import numpy as np
from scipy.special import ive

t0 = time.time()
print("EST PEAK: <0.05 GB (vector length <= 2000)")
print("DIMCHECK N/A: 纯 theta-一维级数，无转移矩阵")


def guard(tag=""):
    if time.time() - t0 > 210:
        print("TIME GUARD", tag, "%.0fs" % (time.time() - t0))
        raise SystemExit(3)


BETAS = [0.1, 1.0, 2.3, 10.0, 40.0]
NMAX = 320


def coefs(beta):
    """返回 u_n (n=0..NMAX+1) 与 r_n (n=1..NMAX):  u_n = I_n/I_1, r_n = I_n'/I_n."""
    iv = ive(np.arange(0, NMAX + 2, dtype=float), beta)  # e^{-beta} I_n
    base = iv[1]
    u = iv / base
    r = np.zeros(NMAX + 1)
    for n in range(1, NMAX + 1):
        r[n] = 0.5 * (iv[n - 1] + iv[n + 1]) / iv[n]
    return u, r


def psi(m, theta, u, r):
    """psi_m(theta)."""
    ns = np.arange(1, NMAX + 1, dtype=float)
    uu = u[1:NMAX + 1]
    rr = r[1:NMAX + 1]
    st = np.sin(theta)
    if st < 1e-12:
        # theta = 0 或 pi
        if abs(np.cos(theta) - 1) < 1e-9:
            chi = ns
        else:
            chi = ((-1.0) ** (ns + 1.0)) * ns
    else:
        chi = np.sin(ns * theta) / st
    wgt = ns * (uu ** m) * chi
    num = np.dot(wgt, rr)
    den = np.sum(wgt)
    return m + m / beta - m * (num / den)


def psi_vec(m, thetas, u, r):
    """一次算整条 theta 网格 (返回数组)。"""
    ns = np.arange(1, NMAX + 1, dtype=float)
    uu = u[1:NMAX + 1]
    rr = r[1:NMAX + 1]
    out = np.empty_like(thetas)
    wgt0 = ns * (uu ** m)
    for i, th in enumerate(thetas):
        st = np.sin(th)
        if st < 1e-12:
            chi = ns if th < 1.0 else ((-1.0) ** (ns + 1.0)) * ns
        else:
            chi = np.sin(ns * th) / st
        wgt = wgt0 * chi
        out[i] = m + m / beta - m * np.dot(wgt, rr) / np.sum(wgt)
    return out


def main():
    # 网格: s in [0, pi/2]，加密两端
    s = np.concatenate([
        np.array([0.0]),
        np.linspace(1e-4, np.pi / 2 - 1e-4, 800),
        np.array([np.pi / 2]),
    ])
    print("\n########## (A) 差值表:  min_s [Delta_m - Delta_{m-1}] ##########")
    print("m=2,3,4,9,16; beta = 0.1,1,2.3,10,40")
    print("%-6s %-8s %-14s %-10s %-14s" % ("beta", "m", "min_s D_m", "argmin s", "Delta_m(pi/4)"))
    store = {}
    for beta in BETAS:
        u, r = coefs(beta)
        Dm = {}
        for m in range(1, 17):
            Dm[m] = psi_vec(m, s, u, r)
        store[beta] = (u, r, Dm)
        for m in [2, 3, 4, 9, 16]:
            D = Dm[m] - Dm[m - 1]
            i = int(np.argmin(D))
            idx = np.argmin(np.abs(s - np.pi / 4))
            print("%-6s %-8d %-14.8e %-10.5f %-14.8f" % (
                beta, m, D[i], s[i], Dm[m][idx]))
        guard("beta=%s" % beta)

    print("\n########## (B) Delta_m(s=pi/4), m=1..16 ##########")
    for beta in BETAS:
        u, r, Dm = store[beta]
        idx = np.argmin(np.abs(s - np.pi / 4))
        vals = [Dm[m][idx] for m in range(1, 17)]
        print("beta=%-6s " % beta + " ".join("%.8f" % v for v in vals))
    print("2cos(pi/4) = %.12f" % (2 * np.cos(np.pi / 4)))

    print("\n########## (C) 稳健性: max_s D_m (应 <= 0) 与 全网格是否严格负 ##########")
    for beta in BETAS:
        u, r, Dm = store[beta]
        for m in [2, 3, 4, 9, 16]:
            D = Dm[m] - Dm[m - 1]
            nviol = int(np.sum(D > 0))
            print("beta=%-6s m=%-3d maxD=%.3e  #{%s>0}=%d  minD=%.3e" % (
                beta, m, D.max(), "s", nviol, D.min()))
    guard("C")

    print("\n########## (D) beta-单调性探针: D_m(s=pi/4) vs beta ##########")
    betas2 = [0.3, 0.5, 1.0, 2.3, 5.0, 10.0, 20.0, 40.0, 80.0]
    for m in [2, 3, 4, 9, 16]:
        row = []
        for beta in betas2:
            u, r = coefs(beta)
            th = np.array([np.pi / 4])
            dm = psi_vec(m, th, u, r)[0]
            dm1 = psi_vec(m - 1, th, u, r)[0]
            row.append(dm - dm1)
        print("m=%-3d " % m + " ".join("%+.6f" % v for v in row))
    print("betas:  " + " ".join("%.1f" % b for b in betas2))
    guard("D")

    print("\n########## (E) 大 beta 极限核对 Delta_phi ##########")
    for m in [2, 3, 4, 9, 16]:
        val = 2 * m * np.sin(np.pi / (2 * m)) * np.sin((np.pi / 2 - np.pi / 4) / m)
        u, r = coefs(80.0)
        th = np.array([np.pi / 4])
        num = psi_vec(m, th, u, r)[0] - psi_vec(m - 1, th, u, r)[0]
        print("m=%-3d Delta_phi=%.8f  beta=80: %.8f  diff=%.2e" % (
            m, val, num, num - val))

    print("\ndone %.1fs" % (time.time() - t0))


main()
