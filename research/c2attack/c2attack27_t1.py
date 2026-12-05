# C2ATTACK-27 T1 修正版：Delta_m(pi-s) 用 chi(pi-s)=(-1)^{n+1}chi(s) 精确表示，避免 theta=pi 的抵消伪影
import time
import mpmath as mp

mp.mp.dps = 70
t0 = time.time()
print("EST PEAK: <0.15 GB")
print("DIMCHECK N/A")
NMAX = 260


def guard(tag=""):
    if time.time() - t0 > 200:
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


def delta_pair(beta, m, u, r, s, sn):
    """返回 (Delta_m(s), psi_m(s), psi_m(pi-s))；s=0 用精确 chi。"""
    ns = list(range(1, NMAX + 1))
    B = [mp.mpf(n) * u[n] ** m for n in ns]
    C = [B[k] * r[ns[k]] for k in range(NMAX)]
    if s == 0:
        chi = [mp.mpf(n) for n in ns]
        chm = [mp.mpf(n) * ((-1) ** (n + 1)) for n in ns]
    else:
        st = mp.sin(s)
        chi = [sinv / st for sinv in sn]
        chm = [((-1) ** (n + 1)) * sinv / st for n, sinv in zip(ns, sn)]
    n1 = mp.fsum([C[k] * chi[k] for k in range(NMAX)])
    d1 = mp.fsum([B[k] * chi[k] for k in range(NMAX)])
    n2 = mp.fsum([C[k] * chm[k] for k in range(NMAX)])
    d2 = mp.fsum([B[k] * chm[k] for k in range(NMAX)])
    ps = m + m / beta - m * n1 / d1
    pm = m + m / beta - m * n2 / d2
    return pm - ps, ps, pm


def main():
    svals = [mp.mpf(0), mp.mpf("0.001"), mp.mpf("0.005"), mp.mpf("0.01"),
             mp.mpf("0.02"), mp.mpf("0.05")]
    for i in range(1, 40):
        svals.append(mp.pi / 2 * mp.mpf(i) / 40)
    print("\n=== T1(修正): min_s D_m / max_s D_m ===")
    for bs in ["0.1", "1", "2.3", "10", "40"]:
        beta = mp.mpf(bs)
        u, r = coefs(beta)
        need = [1, 2, 3, 4, 8, 9, 15, 16]
        P = {}
        for m in need:
            P[m] = []
            for s in svals:
                sn = [mp.sin(n * s) for n in range(1, NMAX + 1)] if s != 0 else None
                P[m].append(delta_pair(beta, m, u, r, s, sn)[0])
        for m in [2, 3, 4, 9, 16]:
            D = [P[m][i] - P[m - 1][i] for i in range(len(svals))]
            kmin = min(range(len(D)), key=lambda i: D[i])
            kmax = max(range(len(D)), key=lambda i: D[i])
            print("beta=%-4s m=%-3d minD=%-17s (s=%-8s)  maxD=%-15s (s=%-8s)" % (
                bs, m, mp.nstr(D[kmin], 9), mp.nstr(svals[kmin], 6),
                mp.nstr(D[kmax], 7), mp.nstr(svals[kmax], 6)))
        # 交叉核对 Delta_m(0): beta=20 应给 1.92548 / 1.11955 / 0.489324 / 0.251728
        if bs == "40":
            print("   [核对] Delta_m(0) @ beta=40: " + " ".join(
                "m=%d: %s" % (m, mp.nstr(delta_pair(beta, m, u, r, mp.mpf(0), None)[0], 7))
                for m in [2, 4, 9, 16]))
        guard("T1 " + bs)

    # 与 C2ATTACK-25 §3.2 的 beta=20 表核对
    print("\n=== 核对: beta=20, s=0 的 Delta_m (库内: 2.0, 1.92548, 1.11955, 0.489324, 0.251728) ===")
    beta = mp.mpf(20)
    u, r = coefs(beta)
    print("  " + " ".join("m=%d: %s" % (m, mp.nstr(delta_pair(beta, m, u, r, mp.mpf(0), None)[0], 8))
                          for m in [1, 2, 4, 9, 16]))
    print("\ndone %.1fs" % (time.time() - t0))


main()
