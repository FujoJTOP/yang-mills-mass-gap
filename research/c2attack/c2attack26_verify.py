# c2attack26_verify.py -- C2ATTACK-26: verification of the small-beta window endpoints beta_1(m).
# Reports, at beta_1 and beta_1+0.05, the criterion value
#    crit(beta) := min_{s in S-grid} [ Dbar(s)(1-e^{-2 beta cos s}) - 2 cos(s) S_e ]
# with two truncations (nmax, nmax+60) to exhibit truncation stability, and the s-argmin.
import time
import mpmath as mp

mp.mp.dps = 45
t0 = time.time()
print("EST PEAK: 0.0000 GB")
PI = mp.pi


def guard(tag=""):
    if time.time() - t0 > 185:
        print("TIME GUARD(%s)" % tag)
        raise SystemExit(3)


def ive_list(beta, nmax):
    e = mp.e ** (-beta)
    return [mp.besseli(n, beta) * e for n in range(nmax + 1)]


def crit(beta, m, nmax, NEX=6, NS=48):
    ive = ive_list(beta, nmax)
    rho = [mp.mpf(0)] * (nmax + 1)
    for n in range(2, nmax + 1):
        rho[n] = mp.mpf(n) * (ive[n] / ive[1]) ** m
    Se = sum(mp.mpf(n) * rho[n] for n in range(2, nmax + 1) if n % 2 == 0)
    So_hi = sum(mp.mpf(n) * rho[n] for n in range(NEX + 1, nmax + 1) if n % 2 == 1)
    Se_hi = sum(mp.mpf(n) * rho[n] for n in range(NEX + 1, nmax + 1) if n % 2 == 0)
    best = None
    for j in range(NS):
        s = (PI / 2) * mp.mpf(j) / NS
        c = mp.cos(s)
        Dbar = 1 + 2 * rho[2] * c
        for n in range(3, NEX + 1):
            Dbar += rho[n] * (mp.sin(n * s) / mp.sin(s) if s != 0 else mp.mpf(n))
        Dbar -= So_hi + c * Se_hi
        val = Dbar * (1 - mp.e ** (-2 * beta * c)) - 2 * c * Se
        if best is None or val < best[0]:
            best = (val, s, Dbar, Se)
    return best


CASES = [(4, "6.35"), (9, "13.90"), (16, "24.45")]
for m, b1 in CASES:
    for delta, tag in (("-0.10", "inside"), ("0", "at beta_1"), ("+0.05", "just outside")):
        beta = mp.mpf(b1) + mp.mpf(delta)
        nm1 = int(3.3 * float(beta)) + 90
        c1 = crit(beta, m, nm1)
        c2 = crit(beta, m, nm1 + 60)
        print("  m=%-2d beta=%-7s (%s)  crit=%-13s arg=%-8s  crit(nmax+60)=%-13s  s-stable=%s" % (
            m, mp.nstr(beta, 6), tag, mp.nstr(c1[0], 8), mp.nstr(c1[1], 5),
            mp.nstr(c2[0], 8), abs(c1[1] - c2[1]) < mp.mpf('1e-10')))
        guard("chk")
    print("     (S_e and Dbar at the argmin of beta_1: S_e=%-12s Dbar=%-12s)" % (
        mp.nstr(c1[3], 8), mp.nstr(c1[2], 8)))

print("done %.1fs" % (time.time() - t0))
