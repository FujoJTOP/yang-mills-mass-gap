# C2ATTACK-51 / step 1
# Face-sheet model: the fibre restricted to the b x b sheet of fine plaquettes whose
# product is the block plaquette V.  For SU(2) the constrained integral is EXACTLY
# diagonal in the spin basis:
#     Z_b(theta) = e^{-beta m} * sum_n c_n chi_n(theta),   c_n = a_n^m / d_n^{m-1}
# with m = b^2, a_n = 2(n+1) I_{n+1}(beta)/beta, d_n = n+1, chi_n = sin((n+1)theta)/sin(theta).
# Mirror theta -> pi-theta  <=>  U -> -U  <=>  chi_n -> (-1)^n chi_n.
# Convention check b=1: Z_1 = e^{-beta} e^{beta cos}, psi_1 = 1-cos = phi_1, delta_1 == 0.
import time
t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD at %.0fs" % (time.time() - t0)); raise SystemExit(3)
PEAK = 400 * 8 * 8
assert PEAK < 3e9
print("EST PEAK: %.2e GB" % (PEAK / 1e9))

import mpmath as mp
mp.mp.dps = 45

def chi(n, th):
    # sin((n+1)th)/sin(th), with the theta=pi limit (n+1)(-1)^n
    s = mp.sin(th)
    if abs(s) < mp.mpf('1e-40'):
        return (n + 1) * (mp.mpf(-1) ** n)
    return mp.sin((n + 1) * th) / s

def coefs(beta, m, N):
    out = []
    for n in range(N):
        an = 2 * (n + 1) * mp.besseli(n + 1, beta) / beta
        out.append(an ** m / mp.mpf(n + 1) ** (m - 1))
        guard()
    return out

def Zsum(beta, m, th, N):
    c = coefs(beta, m, N)
    tot = mp.mpf(0)
    for n in range(N):
        tot += c[n] * chi(n, th)
    return mp.exp(-beta * m) * tot

def psi(beta, m, th, N):
    f = lambda b: mp.log(Zsum(b, m, th, N))
    return -mp.diff(f, beta)

def phi(b, th):
    return b * b * (1 - mp.cos(th / (b * b)))

print("=== sanity: b=1 must give delta == 0 identically ===")
for beta in [mp.mpf('0.5'), mp.mpf(2), mp.mpf(10)]:
    for th in [mp.mpf('0.3'), mp.mpf('1.4'), mp.mpf('2.8')]:
        d = psi(beta, 1, th, 40) - phi(1, th)
        print("  beta=%-5s th=%-5s delta_1=%s" % (mp.nstr(beta, 3), mp.nstr(th, 3), mp.nstr(d, 8)))
    guard()

print()
print("=== Delta_delta^{sheet}(s) = delta(pi-s) - delta(s)   [want <= 0] ===")
print("%-4s %-6s %-12s %-12s %-12s %-12s" % ("b", "beta", "s=0.1", "s=0.5", "s=1.0", "s=1.4"))
for b in [1, 2, 3, 4]:
    m = b * b
    for beta in [mp.mpf('0.5'), mp.mpf('1'), mp.mpf('2.3'), mp.mpf('5'), mp.mpf('10'), mp.mpf('30')]:
        N = int(40 + 4 * beta)
        row = []
        for ss in ['0.1', '0.5', '1.0', '1.4']:
            s = mp.mpf(ss)
            d = (psi(beta, m, mp.pi - s, N) - phi(b, mp.pi - s)) - (psi(beta, m, s, N) - phi(b, s))
            row.append(d)
        print("%-4d %-6s " % (b, mp.nstr(beta, 3)) + " ".join("%-12s" % mp.nstr(x, 7) for x in row))
        guard()

print()
print("=== window check: is Delta_delta in [-Delta_phi, 0]?  (b=2..4) ===")
for b in [2, 3, 4]:
    m = b * b
    for beta in [mp.mpf('1'), mp.mpf('5'), mp.mpf('30')]:
        N = int(40 + 4 * beta)
        for ss in ['0.1', '0.8']:
            s = mp.mpf(ss)
            Dd = (psi(beta, m, mp.pi - s, N) - phi(b, mp.pi - s)) - (psi(beta, m, s, N) - phi(b, s))
            Dphi = phi(b, mp.pi - s) - phi(b, s)
            print("  b=%d beta=%-5s s=%-4s  Dd=%-14s  -Dphi=%-14s  Dd/(-Dphi)=%s"
                  % (b, mp.nstr(beta, 3), ss, mp.nstr(Dd, 8), mp.nstr(-Dphi, 8),
                     mp.nstr(Dd / (-Dphi) if Dphi != 0 else 0, 6)))
            guard()

print("Elapsed %.1fs" % (time.time() - t0))
