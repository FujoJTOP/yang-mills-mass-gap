# C2ATTACK-51 / step 2 : convergence + positivity region + (P)-margin in the sheet model
import time
t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD at %.0fs" % (time.time() - t0)); raise SystemExit(3)
print("EST PEAK: %.2e GB" % (400 * 8 * 8 / 1e9))

import mpmath as mp

def run(dps, N, b, beta, s):
    mp.mp.dps = dps
    m = b * b
    def chi(n, th):
        sn = mp.sin(th)
        return (n + 1) * (mp.mpf(-1) ** n) if abs(sn) < mp.mpf('1e-40') else mp.sin((n + 1) * th) / sn
    c = []
    for n in range(N):
        an = 2 * (n + 1) * mp.besseli(n + 1, beta) / beta
        c.append(an ** m / mp.mpf(n + 1) ** (m - 1))
    def Z(th):
        return mp.exp(-beta * m) * sum(c[n] * chi(n, th) for n in range(N))
    def psi(th):
        return -mp.diff(lambda be: mp.log(mp.exp(-be * m) * sum(
            ((2 * (n + 1) * mp.besseli(n + 1, be) / be) ** m / mp.mpf(n + 1) ** (m - 1)) * chi(n, th)
            for n in range(N)) if False else
            sum(((2 * (n + 1) * mp.besseli(n + 1, be) / be) ** m / mp.mpf(n + 1) ** (m - 1)) * chi(n, th)
                for n in range(N))), beta)
    phi = lambda th: m * (1 - mp.cos(th / m))
    return (psi(mp.pi - s) - phi(mp.pi - s)) - (psi(s) - phi(s)), Z

print("=== convergence check at the positive point b=2, beta=10, s=1.0 ===")
for dps in [30, 45, 60]:
    for N in [60, 120, 200]:
        v, _ = run(dps, N, 2, mp.mpf(10), mp.mpf(1))
        print("  dps=%-3d N=%-4d  Delta_delta = %s" % (dps, N, mp.nstr(v, 12)))
        guard()

print()
print("=== positivity region: b=2, s-grid x beta-grid ===")
mp.mp.dps = 45
ss = ['0.1', '0.3', '0.5', '0.7', '0.9', '1.1', '1.3', '1.5']
bb = ['1', '2.3', '5', '10', '20', '40', '80']
print("      " + " ".join("%-11s" % ("s=" + x) for x in ss))
for bs in bb:
    beta = mp.mpf(bs); N = int(50 + 4 * beta)
    row = []
    for xs in ss:
        v, _ = run(45, N, 2, beta, mp.mpf(xs))
        row.append(v)
        guard()
    print("b%-4s" % bs + " ".join("%-11s" % mp.nstr(x, 5) for x in row))

print()
print("=== (P) margin in the sheet model:  B(s) - Delta_delta , B=2cos s - Delta_phi ===")
for b in [2, 3, 4]:
    m = b * b
    for bs in ['1', '10', '40']:
        beta = mp.mpf(bs); N = int(50 + 4 * beta)
        for xs in ['0.1', '0.8', '1.4']:
            s = mp.mpf(xs)
            Dd, _ = run(45, N, b, beta, s)
            Dphi = m * (1 - mp.cos((mp.pi - s) / m)) - m * (1 - mp.cos(s / m))
            B = 2 * mp.cos(s) - Dphi
            print("  b=%d beta=%-5s s=%-4s  Dd=%-13s B=%-14s  margin=%-13s"
                  % (b, bs, xs, mp.nstr(Dd, 7), mp.nstr(B, 8), mp.nstr(B - Dd, 8)))
            guard()
print("Elapsed %.1fs" % (time.time() - t0))
