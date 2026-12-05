# C2ATTACK-27 最终表格生成（dps=70；输出直接进 docs/C2ATTACK-27.md）
import time
import mpmath as mp

mp.mp.dps = 70
t0 = time.time()
print("EST PEAK: <0.2 GB")
print("DIMCHECK N/A")
NMAX = 260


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


def psi(beta, m, u, r, theta, sin_cache):
    ns = list(range(1, NMAX + 1))
    B = [mp.mpf(n) * u[n] ** m for n in ns]
    C = [B[k] * r[ns[k]] for k in range(NMAX)]
    st = mp.sin(theta)
    if st == 0:
        if mp.cos(theta) > 0:
            chi = [mp.mpf(n) for n in ns]
        else:
            chi = [mp.mpf(n) * ((-1) ** (n + 1)) for n in ns]
    else:
        chi = [sin_cache[n] / st for n in ns] if sin_cache else [mp.sin(n * theta) / st for n in ns]
    num = mp.fsum([C[k] * chi[k] for k in range(NMAX)])
    den = mp.fsum([B[k] * chi[k] for k in range(NMAX)])
    return m + m / beta - m * num / den


def main():
    # ---------- Part 1: 差值表 ----------
    svals = [mp.mpf(0), mp.mpf("0.001"), mp.mpf("0.005"), mp.mpf("0.01"),
             mp.mpf("0.02"), mp.mpf("0.05")]
    for i in range(1, 40):
        svals.append(mp.pi / 2 * mp.mpf(i) / 40)
    print("\n=== T1: min_s D_m 与 max_s D_m (m=2,3,4,9,16) ===")
    for bs in ["0.1", "1", "2.3", "10", "40"]:
        beta = mp.mpf(bs)
        u, r = coefs(beta)
        need = [1, 2, 3, 4, 8, 9, 15, 16]
        P = {}
        for m in need:
            P[m] = []
            for s in svals:
                if s == 0:
                    Pm = psi(beta, m, u, r, mp.pi, None)
                    Ps = psi(beta, m, u, r, mp.mpf(0), None)
                else:
                    Pm = psi(beta, m, u, r, mp.pi - s, None)
                    Ps = psi(beta, m, u, r, s, None)
                P[m].append(Pm - Ps)
        for m in [2, 3, 4, 9, 16]:
            D = [P[m][i] - P[m - 1][i] for i in range(len(svals))]
            kmin = min(range(len(D)), key=lambda i: D[i])
            kmax = max(range(len(D)), key=lambda i: D[i])
            print("beta=%-4s m=%-3d minD=%-16s (s=%-8s)  maxD=%-16s (s=%-8s)" % (
                bs, m, mp.nstr(D[kmin], 8), mp.nstr(svals[kmin], 5),
                mp.nstr(D[kmax], 6), mp.nstr(svals[kmax], 5)))
        guard("T1 " + bs)

    # ---------- Part 2: Delta_m(pi/4) ----------
    print("\n=== T2: Delta_m(pi/4), m=1..16 ===")
    for bs in ["0.1", "1", "2.3", "10", "40"]:
        beta = mp.mpf(bs)
        u, r = coefs(beta)
        row = []
        for m in range(1, 17):
            row.append(psi(beta, m, u, r, mp.pi * 3 / 4, None) - psi(beta, m, u, r, mp.pi / 4, None))
        print("beta=%-4s " % bs + " ".join(mp.nstr(v, 9) for v in row))
        guard("T2 " + bs)

    # ---------- Part 3: D_m(pi/4) vs beta ----------
    print("\n=== T3: D_m(pi/4) = Delta_m - Delta_{m-1} vs beta ===")
    betas = ["0.3", "0.5", "1", "2.3", "5", "10", "20", "40", "80"]
    print("betas: " + " ".join("%6s" % b for b in betas))
    for m in [2, 3, 4, 9, 16]:
        row = []
        for bs in betas:
            beta = mp.mpf(bs)
            u, r = coefs(beta)
            d = psi(beta, m, u, r, mp.pi * 3 / 4, None) - psi(beta, m, u, r, mp.pi / 4, None)
            d1 = psi(beta, m - 1, u, r, mp.pi * 3 / 4, None) - psi(beta, m - 1, u, r, mp.pi / 4, None)
            row.append(d - d1)
        print("m=%-3d " % m + " ".join("%+9.6f" % float(v) for v in row))
        guard("T3 m=%d" % m)

    # ---------- Part 4: J_m 单调 (max forward difference) ----------
    print("\n=== T4: J_m 单调性: max forward difference over theta in (0.03pi,0.95pi) ===")
    thetas = [mp.pi * mp.mpf(i) / 100 for i in range(3, 96)]
    print("%-6s " % "beta" + " ".join("%-12s" % ("m=%d" % m) for m in [3, 4, 5, 6, 9, 16]))
    for bs in ["0.5", "1", "2.3", "5", "10", "20", "40"]:
        beta = mp.mpf(bs)
        u, r = coefs(beta)
        need = [2, 3, 4, 5, 6, 8, 9, 15, 16]
        P = {}
        for m in need:
            P[m] = [psi(beta, m, u, r, th, None) for th in thetas]
        row = []
        for m in [3, 4, 5, 6, 9, 16]:
            J = [P[m][i] - P[m - 1][i] for i in range(len(thetas))]
            dJ = max(J[i + 1] - J[i] for i in range(len(J) - 1))
            row.append(dJ)
        print("%-6s " % bs + " ".join("%-12s" % mp.nstr(v, 6) for v in row))
        guard("T4 " + bs)

    # ---------- Part 5: 小 beta 阶数 ----------
    print("\n=== T5: 小 beta 阶数 (s=0.3).  m=2 应 O(beta), m>=3 应 O(beta^2) ===")
    for bs in ["0.1", "0.01", "0.001", "0.0001"]:
        beta = mp.mpf(bs)
        u, r = coefs(beta)
        s = mp.mpf("0.3")
        vals = {}
        for m in [2, 3, 4]:
            vals[m] = psi(beta, m, u, r, mp.pi - s, None) - psi(beta, m, u, r, s, None)
        print("beta=%-8s " % bs + "  ".join(
            "m=%d: %.6e (D/beta=%.4f, D/beta^2=%.4f)" % (
                m, float(vals[m]), float(vals[m] / beta), float(vals[m] / beta ** 2))
            for m in [2, 3, 4]))
    print("\ndone %.1fs" % (time.time() - t0))


main()
