# c2attack25_scan2.py -- mpmath (cancellation-safe) wide scan for C2ATTACK-25.
#  r_n = I_n(beta)/I_1(beta) in (0,1],  r_0 = I_0/I_1
#  D_theta(m) = sum_n n r_n^m sin(n theta)                       (sin(theta) dropped throughout)
#  P_theta(m) = sum_n n r_n^{m-1} (r_{n-1}+r_{n+1})/2 sin(n theta)
#  psi(theta) = m(1+1/beta) - m P_theta/D_theta ;  Delta_m(s) = psi(pi-s)-psi(s) = -m[P_{pi-s}/D_{pi-s} - P_s/D_s]
#  R_m(s) = D_{pi-s}(m)/D_s(m);   Q_m(s) = R_m(s) e^{2 beta cos s}
#  theta=0,pi limits: chi_n -> n, (-1)^{n+1} n.
# AGENTS.md 7.1 / 7.5.
import time
import mpmath as mp

t0 = time.time()
print("EST PEAK: 0.002 GB")


def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD %s at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


NMAX = 220


def setup(beta, dps=50):
    mp.mp.dps = dps
    I = [mp.besseli(n, beta) for n in range(0, NMAX + 2)]
    r = [mp.mpf(1)] * (NMAX + 2)
    for n in range(0, NMAX + 2):
        r[n] = I[n] / I[1]
    r[1] = mp.mpf(1)
    return r


def sums(r, m, s):
    """returns (D_s, D_pi_minus_s, P_s, P_pi_minus_s) for s in (0,pi)."""
    Ds = mp.mpf(0); Dq = mp.mpf(0); Ps = mp.mpf(0); Pq = mp.mpf(0)
    for n in range(1, NMAX + 1):
        sn = mp.sin(n * s)
        if sn == 0:
            continue
        base = mp.power(r[n], m)
        pr = mp.power(r[n], m - 1) * (r[n - 1] + r[n + 1]) / 2
        Ds += n * base * sn
        Ps += n * pr * sn
        sg = 1 if (n % 2 == 1) else -1
        Dq += n * base * sn * sg
        Pq += n * pr * sn * sg
    return Ds, Dq, Ps, Pq


def sums_end(r, m):
    """theta=0 and pi."""
    D0 = mp.mpf(0); Dp = mp.mpf(0); P0 = mp.mpf(0); Pp = mp.mpf(0)
    for n in range(1, NMAX + 1):
        base = mp.power(r[n], m)
        pr = mp.power(r[n], m - 1) * (r[n - 1] + r[n + 1]) / 2
        D0 += n * base * n; P0 += n * pr * n
        sg = 1 if (n % 2 == 1) else -1
        Dp += n * base * n * sg; Pp += n * pr * n * sg
    return D0, Dp, P0, Pp


print("=== (E2) Q_m monotone in m (mpmath); m = 1..14,18,24,30 ===")
MList = list(range(1, 15)) + [18, 24, 30]
BETAS = [("0.1", 50), ("1", 50), ("2.3", 50), ("10", 50), ("20", 50), ("50", 95)]
bad = 0; tot = 0; worst = (mp.mpf(1e9), None)
for beta_s, dps in BETAS:
    beta = mp.mpf(beta_s)
    r = setup(beta, dps)
    for s_s in ["1e-9", "0.2", "0.5", "0.8", "1.1", "1.4"]:
        s = mp.mpf(s_s)
        Qs = []
        for m in MList:
            Ds, Dq, Ps, Pq = sums(r, m, s)
            Qs.append(Dq / Ds * mp.e ** (2 * beta * mp.cos(s)))
        neg = [(j, Qs[j + 1] - Qs[j]) for j in range(len(Qs) - 1) if Qs[j + 1] - Qs[j] < 0]
        tot += 1
        if neg:
            bad += 1
            j, d = neg[0]
            print("    NO-MONO beta=%-5s s=%-8s m=%.0f->%.0f Q=%-12s -> %-12s" % (
                beta_s, s_s, MList[j], MList[j + 1], mp.nstr(Qs[j], 8), mp.nstr(Qs[j + 1], 8)))
        else:
            print("    beta=%-5s s=%-8s Q_m: %-12s ... %-12s monotone" % (
                beta_s, s_s, mp.nstr(Qs[0], 6), mp.nstr(Qs[-1], 8)))
        for j in range(len(Qs) - 1):
            if Qs[j + 1] - Qs[j] < worst[0]:
                worst = (Qs[j + 1] - Qs[j], (beta_s, s_s, MList[j]))
    guard("E2")
print("  SUMMARY: %d/%d (beta,s) non-monotone; worst step %s at %s" % (
    bad, tot, mp.nstr(worst[0], 6), worst[1]))

print("\n=== (F2) (P) itself: max_s Delta_m/(2cos s) (<1 required) ===")
for m in [2, 3, 4, 9, 16, 25, 36]:
    row = []
    for beta_s, dps in [("0.5", 50), ("2.3", 50), ("10", 50), ("20", 50)]:
        beta = mp.mpf(beta_s)
        r = setup(beta, dps)
        worst_ratio = mp.mpf(-9); arg = None
        for k in range(0, 12):
            s = mp.pi / 2 * mp.mpf(k) / 12
            if k == 0:
                D0, Dp, P0, Pp = sums_end(r, m)
                Delta = -m * (Pp / Dp - P0 / D0)
            elif k == 11:
                continue
            else:
                Ds, Dq, Ps, Pq = sums(r, m, s)
                Delta = -m * (Pq / Dq - Ps / Ds)
            ratio = Delta / (2 * mp.cos(s))
            if ratio > worst_ratio:
                worst_ratio = ratio; arg = s
        row.append("b=%s: %.6f@s=%s" % (beta_s, float(worst_ratio), mp.nstr(arg, 4)))
    print("  m=%-2d  %s" % (m, "  ".join(row)))
    guard("F2")

print("\n=== (G2) fallback Q_inf = e^{2 beta cos s} vs 2cos s ===")
for beta_s in ["0.1", "0.3", "0.34657", "0.5", "1", "10"]:
    beta = mp.mpf(beta_s)
    print("  beta=%-8s Q_inf(s=0)=%-14s 2cos(0)=2  %s" % (
        beta_s, mp.nstr(mp.e ** (2 * beta), 10), "OK" if mp.e ** (2 * beta) <= 2 else "FAILS"))
print("\ndone %.1fs" % (time.time() - t0))
