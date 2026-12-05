# c2attack25_delta.py -- is Delta_m(s) = -d/dbeta log R_m(s) decreasing in m?  (equivalent form of (P) for all m)
#  Delta_m = m[P_s/D_s - P_{pi-s}/D_{pi-s}]  (with chi_n theta-limits at s=0)
#  Same normalization as c2attack25_scan2.py.
# AGENTS.md 7.1 / 7.5.
import time
import mpmath as mp

t0 = time.time()
print("EST PEAK: 0.002 GB")
NMAX = 220


def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD %s at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def setup(beta, dps=50):
    mp.mp.dps = dps
    I = [mp.besseli(n, beta) for n in range(0, NMAX + 2)]
    r = [mp.mpf(1)] * (NMAX + 2)
    for n in range(0, NMAX + 2):
        r[n] = I[n] / I[1]
    r[1] = mp.mpf(1)
    return r


def Delta(r, m, s, beta):
    if s == 0:
        D0 = mp.mpf(0); Dp = mp.mpf(0); P0 = mp.mpf(0); Pp = mp.mpf(0)
        for n in range(1, NMAX + 1):
            base = mp.power(r[n], m)
            pr = mp.power(r[n], m - 1) * (r[n - 1] + r[n + 1]) / 2
            D0 += n * base * n; P0 += n * pr * n
            sg = 1 if (n % 2 == 1) else -1
            Dp += n * base * n * sg; Pp += n * pr * n * sg
        return -m * (Pp / Dp - P0 / D0)
    Ds = mp.mpf(0); Dq = mp.mpf(0); Ps = mp.mpf(0); Pq = mp.mpf(0)
    for n in range(1, NMAX + 1):
        sn = mp.sin(n * s)
        if sn == 0:
            continue
        base = mp.power(r[n], m)
        pr = mp.power(r[n], m - 1) * (r[n - 1] + r[n + 1]) / 2
        Ds += n * base * sn; Ps += n * pr * sn
        sg = 1 if (n % 2 == 1) else -1
        Dq += n * base * sn * sg; Pq += n * pr * sn * sg
    return -m * (Pq / Dq - Ps / Ds)


print("=== Delta_m decreasing in m?  (Delta_m <= Delta_1 = 2cos s) ===")
MList = list(range(1, 15)) + [18, 24, 30]
bad = 0; tot = 0
for beta_s, dps in [("0.1", 50), ("1", 50), ("2.3", 50), ("10", 50), ("20", 50), ("50", 95)]:
    beta = mp.mpf(beta_s)
    r = setup(beta, dps)
    for s_s in ["0", "0.2", "0.5", "0.8", "1.1", "1.4"]:
        s = mp.mpf(s_s)
        ds = [Delta(r, m, s, beta) for m in MList]
        neg = [(j, ds[j + 1] - ds[j]) for j in range(len(ds) - 1) if ds[j + 1] - ds[j] > 0]
        tot += 1
        tag = "OK" if not neg else "NO"
        if neg:
            bad += 1
            print("  beta=%-5s s=%-6s %s  first increase at m=%.0f: %s -> %s" % (
                beta_s, s_s, tag, MList[neg[0][0]], mp.nstr(ds[neg[0][0]], 8), mp.nstr(ds[neg[0][0] + 1], 8)))
        else:
            print("  beta=%-5s s=%-6s %s  Delta_m: %-12s -> %-12s -> %-12s (m=1,4,30)" % (
                beta_s, s_s, tag, mp.nstr(ds[0], 6), mp.nstr(ds[3], 6), mp.nstr(ds[-1], 6)))
    guard("delta")
print("  SUMMARY: %d/%d non-monotone" % (bad, tot))
print("\ndone %.1fs" % (time.time() - t0))
