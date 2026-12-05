# C2ATTACK-27 判据探针 v3
# (A) J_m = psi_m - psi_{m-1} 关于 theta 单调降 (m>=3)  —— 比目标更强的充分判据
# (B) 目标 D_m = Delta_m - Delta_{m-1} 的宽窗复核
import time
import mpmath as mp

mp.mp.dps = 70
t0 = time.time()
print("EST PEAK: <0.2 GB")
print("DIMCHECK N/A")

NMAX = 260


def guard(tag=""):
    if time.time() - t0 > 215:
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


def build(beta, m, u, r, ns, chis):
    B = [mp.mpf(n) * u[n] ** m for n in ns]
    C = [B[k] * r[ns[k]] for k in range(len(ns))]
    out = []
    for chi in chis:
        num = mp.fsum([C[k] * chi[k] for k in range(len(ns))])
        den = mp.fsum([B[k] * chi[k] for k in range(len(ns))])
        out.append(m + m / beta - m * num / den)
    return out


def main():
    ns = list(range(1, NMAX + 1))
    print("\n(A) max_theta [J_m(theta_{i+1}) - J_m(theta_i)]  (应 < 0)")
    thetas = [mp.pi * mp.mpf(i) / 100 for i in range(3, 96)]   # 0.03pi..0.95pi
    chis = []
    for th in thetas:
        st = mp.sin(th)
        chis.append([mp.sin(n * th) / st for n in ns])
    ms = [3, 4, 5, 6, 9, 16]
    print("%-6s " % "beta" + " ".join("%-14s" % ("m=%d" % m) for m in ms))
    for bs in ["0.5", "1", "2.3", "5", "10", "20", "40"]:
        beta = mp.mpf(bs)
        u, r = coefs(beta)
        need = sorted(set([x for m in ms for x in (m - 1, m)]))
        P = {m: build(beta, m, u, r, ns, chis) for m in need}
        row = []
        for m in ms:
            J = [P[m][i] - P[m - 1][i] for i in range(len(thetas))]
            dJ = [J[i + 1] - J[i] for i in range(len(J) - 1)]
            row.append(max(dJ))
        print("%-6s " % bs + " ".join("%-14s" % mp.nstr(v, 6) for v in row))
        guard("A beta=" + bs)

    print("\n(B) max_s [Delta_m - Delta_{m-1}]  (应 < 0; s 网格含 0 与 pi/2)")
    svals = [mp.mpf(0)] + [mp.pi / 2 * mp.mpf(i) / 20 for i in range(1, 20)] + [mp.pi / 2]
    print("%-6s %-5s %-16s %-12s" % ("beta", "m", "max_s D_m", "argmax s"))
    for bs in ["0.1", "1", "2.3", "10", "40"]:
        beta = mp.mpf(bs)
        u, r = coefs(beta)
        # 预计算每个 s 的 chi(s) 与 chi(pi-s)
        need = [1, 2, 3, 4, 8, 9, 15, 16]
        chi_s = {}
        chi_m = {}
        for s in svals:
            st = mp.sin(s)
            if st == 0:
                chi_s[s] = [mp.mpf(n) for n in ns]
                chi_m[s] = [mp.mpf(n) * ((-1) ** (n + 1)) for n in ns]
            else:
                cs = [mp.sin(n * s) / st for n in ns]
                chi_s[s] = cs
                chi_m[s] = [((-1) ** (n + 1)) * cs[k] for k, n in enumerate(ns)]
        P = {}
        for m in need:
            B = [mp.mpf(n) * u[n] ** m for n in ns]
            C = [B[k] * r[ns[k]] for k in range(len(ns))]
            vals = {}
            for s in svals:
                num_s = mp.fsum([C[k] * chi_s[s][k] for k in range(len(ns))])
                den_s = mp.fsum([B[k] * chi_s[s][k] for k in range(len(ns))])
                num_m = mp.fsum([C[k] * chi_m[s][k] for k in range(len(ns))])
                den_m = mp.fsum([B[k] * chi_m[s][k] for k in range(len(ns))])
                ps = m + m / beta - m * num_s / den_s
                pm = m + m / beta - m * num_m / den_m
                vals[s] = pm - ps
            P[m] = vals
        for m in [2, 3, 4, 9, 16]:
            D = [P[m][s] - P[m - 1][s] for s in svals]
            kmax = max(range(len(D)), key=lambda i: D[i])
            print("%-6s %-5d %-16s %-12s" % (bs, m, mp.nstr(D[kmax], 8), mp.nstr(svals[kmax], 6)))
        guard("B beta=" + bs)
    print("\ndone %.1fs" % (time.time() - t0))


main()
