# C2ATTACK-27 判据探针 v2（mpmath, dps=60）
# (1) 目标 D_m(s)=Delta_m-Delta_{m-1} < 0 的宽窗复核（beta 到 150, m 到 25）
# (2) 更强判据: J_m = psi_m - psi_{m-1} 关于 theta 单调降 (m>=3)
import time
import mpmath as mp

mp.mp.dps = 60
t0 = time.time()
print("EST PEAK: <0.2 GB")
print("DIMCHECK N/A")

NMAX = 420


def guard(tag=""):
    if time.time() - t0 > 210:
        print("TIME GUARD", tag, "%.0fs" % (time.time() - t0))
        raise SystemExit(3)


def coefs(beta):
    iv = [mp.mpf(0)] * (NMAX + 2)
    for n in range(0, NMAX + 2):
        iv[n] = mp.besseli(n, beta)
    base = iv[1]
    u = [iv[n] / base for n in range(NMAX + 2)]
    r = [mp.mpf(0)] * (NMAX + 2)
    for n in range(1, NMAX + 1):
        r[n] = (iv[n - 1] + iv[n + 1]) / (2 * iv[n])
    return u, r


def make_psi(beta, m, u, r, sins, ns, thetas):
    """返回 psi_m(theta) 列表; sins[i][k]=sin(n_k * theta_i)"""
    B = [mp.mpf(n) * u[n] ** m for n in ns]
    C = [B[k] * r[ns[k]] for k in range(len(ns))]
    out = []
    for i, th in enumerate(thetas):
        st = mp.sin(th)
        chi = [sins[i][k] / st for k in range(len(ns))]
        num = mp.fsum([C[k] * chi[k] for k in range(len(ns))])
        den = mp.fsum([B[k] * chi[k] for k in range(len(ns))])
        out.append(m + m / beta - m * num / den)
    return out


def main():
    betas = ["0.5", "1", "2.3", "5", "10", "20", "40", "80", "150"]
    ms = [3, 4, 5, 6, 9, 16, 25]
    thetas = [mp.pi * mp.mpf(i) / 100 for i in range(2, 99)]  # 0.02pi..0.98pi
    ns = list(range(1, NMAX + 1))
    print("\n(A) J_m = psi_m - psi_{m-1} 关于 theta 的最大前向差 (应 < 0)")
    print("%-6s " % "beta" + " ".join("%-13s" % ("m=%d" % m) for m in ms))
    for bs in betas:
        beta = mp.mpf(bs)
        u, r = coefs(beta)
        sins = [[mp.sin(n * th) for n in ns] for th in thetas]
        P = {}
        P[2] = make_psi(beta, 2, u, r, sins, ns, thetas)
        row = []
        for m in ms:
            if m not in P:
                P[m] = make_psi(beta, m, u, r, sins, ns, thetas)
            J = [P[m][i] - P[m - 1][i] for i in range(len(thetas))]
            dJ = [J[i + 1] - J[i] for i in range(len(J) - 1)]
            row.append(max(dJ))
        print("%-6s " % bs + " ".join("%-13s" % mp.nstr(v, 6) for v in row))
        guard("J beta=" + bs)

    print("\n(B) 目标 D_m(s)=Delta_m-Delta_{m-1} 的宽窗复核 (max over s 应 < 0)")
    svals = [mp.mpf(0)] + [mp.pi / 2 * mp.mpf(i) / 24 for i in range(1, 24)] + [mp.pi / 2]
    betas2 = ["0.5", "1", "2.3", "5", "10", "20", "40", "80", "150"]
    print("%-6s %-6s %-15s %-12s" % ("beta", "m", "max_s D_m", "argmax s"))
    for bs in betas2:
        beta = mp.mpf(bs)
        u, r = coefs(beta)
        sins = []
        for s in svals:
            if s == 0:
                sins.append(None)
            else:
                st = mp.sin(s)
                sins.append([mp.sin(n * s) / st for n in ns])
        # 用 theta = s 与 theta = pi - s 分别取值
        def psi_at(theta, m, B, C):
            st = mp.sin(theta)
            if st == 0:
                if mp.cos(theta) > 0:
                    chi = [mp.mpf(n) for n in ns]
                else:
                    chi = [mp.mpf(n) * ((-1) ** (n + 1)) for n in ns]
            else:
                chi = [mp.sin(n * theta) / st for n in ns]
            num = mp.fsum([C[k] * chi[k] for k in range(len(ns))])
            den = mp.fsum([B[k] * chi[k] for k in range(len(ns))])
            return m + m / beta - m * num / den
        for m in [2, 3, 4, 9, 16, 25]:
            Bm = [mp.mpf(n) * u[n] ** m for n in ns]
            Cm = [Bm[k] * r[ns[k]] for k in range(len(ns))]
            Bp = [mp.mpf(n) * u[n] ** (m - 1) for n in ns]
            Cp = [Bp[k] * r[ns[k]] for k in range(len(ns))]
            Ds = []
            for s in svals:
                dm = psi_at(mp.pi - s, m, Bm, Cm) - psi_at(s, m, Bm, Cm)
                dp = psi_at(mp.pi - s, m - 1, Bp, Cp) - psi_at(s, m - 1, Bp, Cp)
                Ds.append(dm - dp)
            kmax = max(range(len(Ds)), key=lambda i: Ds[i])
            print("%-6s %-6d %-15s %-12s" % (bs, m, mp.nstr(Ds[kmax], 8),
                                             mp.nstr(svals[kmax], 6)))
            guard("D beta=%s m=%d" % (bs, m))
    print("\ndone %.1fs" % (time.time() - t0))


main()
