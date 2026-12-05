# C2ATTACK-27 v2: Delta_m(s) 的 m-单调性，mpmath 高精度（含 theta=pi 的交替求和）
# psi_m(theta) = m + m/beta - m * (sum_n n u_n^m r_n chi_n)/(sum_n n u_n^m chi_n)
# u_n = I_n/I_1, r_n = I_n'/I_n = (I_{n-1}+I_{n+1})/(2 I_n), chi_n = sin(n theta)/sin theta
import time
import mpmath as mp

mp.mp.dps = 70
t0 = time.time()
print("EST PEAK: <0.1 GB (mpmath, NMAX=220, 45 个 s 点)")
print("DIMCHECK N/A: 纯 theta-一维级数，无转移矩阵")


def guard(tag=""):
    if time.time() - t0 > 210:
        print("TIME GUARD", tag, "%.0fs" % (time.time() - t0))
        raise SystemExit(3)


NMAX = 220
BETAS = ["0.1", "1", "2.3", "10", "40"]
# s 网格: 0 端点 + 近 0 加密 + 均匀 + pi/2 端点
SVALS = [mp.mpf(0), mp.mpf("0.001"), mp.mpf("0.005"), mp.mpf("0.01"),
         mp.mpf("0.02"), mp.mpf("0.05")]
for i in range(1, 40):
    SVALS.append(mp.pi / 2 * mp.mpf(i) / 40)
SVALS = sorted(set(SVALS))


def coefs(beta):
    iv = [mp.mpf(0)] * (NMAX + 2)
    for n in range(0, NMAX + 2):
        iv[n] = mp.besseli(n, beta)
    base = iv[1]
    u = [iv[n] / base for n in range(NMAX + 2)]
    r = [mp.mpf(0)] * (NMAX + 2)
    for n in range(1, NMAX + 1):
        if iv[n] == 0:
            r[n] = mp.mpf(0)
        else:
            r[n] = (iv[n - 1] + iv[n + 1]) / (2 * iv[n])
    return u, r


def main():
    ns = list(range(1, NMAX + 1))
    print("\n########## (A) 差值表 min_s [Delta_m - Delta_{m-1}] ##########")
    print("%-5s %-4s %-16s %-12s" % ("beta", "m", "min_s D_m", "argmin s"))
    table = {}
    for beta_s in BETAS:
        beta = mp.mpf(beta_s)
        u, r = coefs(beta)
        # 预计算 sin(n s)、chi_n(s), chi_n(pi-s)
        sins = []
        for s in SVALS:
            sins.append([mp.sin(n * s) for n in ns])
        # 预计算每个 m 的 B_n, C_n
        Dm = {}
        for m in range(1, 17):
            B = [mp.mpf(n) * u[n] ** m for n in ns]      # n u_n^m  (n=1..NMAX)
            C = [B[k] * r[k + 1] for k in range(NMAX)]   # 乘 r_n
            vals = []
            for s, sn in zip(SVALS, sins):
                st = mp.sin(s)
                if st == 0:
                    chi_s = [mp.mpf(n) for n in ns]
                    chimir = [mp.mpf(n) * ((-1) ** (n + 1)) for n in ns]
                else:
                    chi_s = [sn[k] / st for k in range(NMAX)]
                    chimir = [((-1) ** (n + 1)) * sn[k] / st for k, n in enumerate(ns)]
                num_s = mp.fsum([C[k] * chi_s[k] for k in range(NMAX)])
                den_s = mp.fsum([B[k] * chi_s[k] for k in range(NMAX)])
                num_m = mp.fsum([C[k] * chimir[k] for k in range(NMAX)])
                den_m = mp.fsum([B[k] * chimir[k] for k in range(NMAX)])
                psi_s = m + m / beta - m * num_s / den_s
                psi_m = m + m / beta - m * num_m / den_m
                vals.append(psi_m - psi_s)   # Delta_m(s) = psi(pi-s)-psi(s)
            Dm[m] = vals
        table[beta_s] = (Dm, SVALS)
        for m in [2, 3, 4, 9, 16]:
            D = [Dm[m][i] - Dm[m - 1][i] for i in range(len(SVALS))]
            k = min(range(len(D)), key=lambda i: D[i])
            print("%-5s %-4d %-16s %-12.6f" % (beta_s, m, mp.nstr(D[k], 10), SVALS[k]))
        guard("beta=" + beta_s)

    print("\n########## (B) Delta_m(s=pi/4), m=1..16 ##########")
    for beta_s in BETAS:
        Dm, ss = table[beta_s]
        k = min(range(len(ss)), key=lambda i: abs(ss[i] - mp.pi / 4))
        print("beta=%-5s " % beta_s + " ".join(mp.nstr(Dm[m][k], 10) for m in range(1, 17)))
    print("2cos(pi/4) = " + mp.nstr(2 * mp.cos(mp.pi / 4), 12))

    print("\n########## (C) 全网格是否严格负 / max_s D_m ##########")
    for beta_s in BETAS:
        Dm, ss = table[beta_s]
        for m in [2, 3, 4, 9, 16]:
            D = [Dm[m][i] - Dm[m - 1][i] for i in range(len(ss))]
            mx = max(D)
            nv = sum(1 for d in D if d > 0)
            print("beta=%-5s m=%-3d maxD=%-14s  #{%s>0}=%d  minD=%-14s" % (
                beta_s, m, mp.nstr(mx, 8), "D", nv, mp.nstr(min(D), 8)))
    guard("C")

    print("\n########## (D) beta-单调性: D_m(pi/4) vs beta ##########")
    betas2 = ["0.3", "0.5", "1", "2.3", "5", "10", "20", "40", "80"]
    cache = {}
    for beta_s in betas2:
        beta = mp.mpf(beta_s)
        u, r = coefs(beta)
        s = mp.pi / 4
        sn = [mp.sin(n * s) for n in range(1, NMAX + 1)]
        st = mp.sin(s)
        chi = [sn[k] / st for k in range(NMAX)]
        chi2 = [((-1) ** (n + 1)) * sn[k] / st for k, n in enumerate(range(1, NMAX + 1))]
        vals = {}
        for m in range(1, 17):
            B = [mp.mpf(n) * u[n] ** m for n in range(1, NMAX + 1)]
            C = [B[k] * r[k + 1] for k in range(NMAX)]
            num = mp.fsum([C[k] * chi[k] for k in range(NMAX)])
            den = mp.fsum([B[k] * chi[k] for k in range(NMAX)])
            num2 = mp.fsum([C[k] * chi2[k] for k in range(NMAX)])
            den2 = mp.fsum([B[k] * chi2[k] for k in range(NMAX)])
            vals[m] = (m + m / beta - m * num / den) - (m + m / beta - m * num2 / den2)
        cache[beta_s] = vals
    for m in [2, 3, 4, 9, 16]:
        row = [cache[b][m] - cache[b][m - 1] for b in betas2]
        print("m=%-3d " % m + " ".join("%+.6f" % float(v) for v in row))
    print("betas:  " + " ".join("%5s" % b for b in betas2))
    guard("D")

    print("\n########## (E) Delta_phi 对照 (beta=80) ##########")
    for m in [2, 3, 4, 9, 16]:
        val = 2 * m * mp.sin(mp.pi / (2 * m)) * mp.sin((mp.pi / 2 - mp.pi / 4) / m)
        got = cache["80"][m] - cache["80"][m - 1]
        print("m=%-3d Delta_phi=%-14s beta80=%-14s diff=%.2e" % (
            m, mp.nstr(val, 10), mp.nstr(got, 10), float(got - val)))

    print("\ndone %.1fs" % (time.time() - t0))


main()
