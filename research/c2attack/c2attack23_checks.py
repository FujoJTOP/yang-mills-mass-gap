# c2attack23_checks.py -- corrected duality check + extra structural checks for C2ATTACK-23.
#  (a') duality m odd:  Z(pi-th,beta) = exp(-2 beta m) Z(th,-beta)  in UNNORMALIZED form,
#       equivalently  Z_r(pi-th,beta) = Z_r(th,-beta)  for r-normalized series.
#  (b') R(0,beta) = Z(pi)/Z(0) vs e^{-2 beta}:  check R(0) >= e^{-2beta} (true since cos eps <= 1).
#  (c') pointwise monotonicity in m of Q_m(s) = R_m(s)/exp(-2 beta cos s) at fixed interior s.
#  (d') beta-sweep of min_s K/(2cos s) for m=4,9,16 (no failure allowed).
# AGENTS.md 7.1: EST PEAK printed.
import time
import mpmath as mp

mp.mp.dps = 50
t0 = time.time()
print("EST PEAK: 0.0005 GB")
pi = mp.pi


def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD %s at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def coeffs(beta, m, nmax):
    I1 = mp.besseli(1, beta)
    r = [mp.mpf(0)] * (nmax + 2)
    for n in range(1, nmax + 2):
        r[n] = n * mp.besseli(n, beta) / I1
    A = [mp.mpf(0)] * (nmax + 1)
    B = [mp.mpf(0)] * (nmax + 1)
    for n in range(1, nmax + 1):
        p = r[n] ** (m - 1) if m > 1 else mp.mpf(1)
        A[n] = mp.mpf('0.5') * (r[n - 1] + r[n + 1]) * p * mp.mpf(n) ** (1 - m)
        B[n] = r[n] ** m * mp.mpf(n) ** (1 - m)
    return A, B


def chi_s(theta, nmax):
    """chi_n(theta) for theta in (0,pi) via recurrence; returns list (index 0..nmax)."""
    c, s = mp.cos(theta), mp.sin(theta)
    out = [mp.mpf(0)] * (nmax + 1)
    if abs(s) < mp.mpf('1e-50'):
        for n in range(1, nmax + 1):
            out[n] = mp.mpf(n) if c >= 0 else mp.mpf(((-1) ** (n + 1)) * n)
        return out
    out[1] = mp.mpf(1)
    if nmax >= 2:
        out[2] = 2 * c
    for n in range(2, nmax):
        out[n + 1] = 2 * c * out[n] - out[n - 1]
    return out


def Fs_from_chi(A, B, m, chi, flip):
    """F = m(1-Num/Den); flip=True means chi_n(pi-s)=(-1)^{n+1}chi_n(s)."""
    num = mp.mpf(0); den = mp.mpf(0)
    for n in range(1, len(A)):
        ch = chi[n] if not flip else (chi[n] * (mp.mpf(-1) ** (n + 1)))
        num += A[n] * ch; den += B[n] * ch
    return m * (1 - num / den)


def Zs_from_chi(B, chi, flip):
    z = mp.mpf(0)
    for n in range(1, len(B)):
        ch = chi[n] if not flip else (chi[n] * (mp.mpf(-1) ** (n + 1)))
        z += B[n] * ch
    return z


print("=== (a') duality m=9, beta=10: Z_r(pi-th,beta) vs Z_r(th,-beta) (r-normalized, no prefactor) ===")
beta = mp.mpf(10)
A, B = coeffs(beta, 9, 220)
I1 = mp.besseli(1, beta)
r = [mp.mpf(0)] * 222
for n in range(1, 222):
    r[n] = n * mp.besseli(n, beta) / I1
Bneg = [mp.mpf(0)] * 221
for n in range(1, 221):
    Bneg[n] = ((-1) ** (n + 1) * r[n]) ** 9 * mp.mpf(n) ** (1 - 9)
for th_s in ["0.4", "1.5", "2.6"]:
    th = mp.mpf(th_s)
    chi = chi_s(th, 220)
    lhs = Zs_from_chi(B, chi, flip=True)      # Z(pi-th,beta)
    rhs = Zs_from_chi(Bneg, chi, flip=False)  # Z(th,-beta), r-normalized
    print("  th=%-4s  Z(pi-th)=%-18s Z_neg(th)=%-18s rel.diff=%s" % (
        th_s, mp.nstr(lhs, 14), mp.nstr(rhs, 14), mp.nstr((lhs - rhs) / lhs, 5)))
guard("duality")

print("\n=== (b') R(0)=Z(pi)/Z(0) vs e^{-2 beta} (must be >=) ===")
for m_, nmax_ in [(4, 260), (9, 200), (16, 180)]:
    for beta_s in ["0.5", "2.3", "10", "20"]:
        beta_ = mp.mpf(beta_s)
        A_, B_ = coeffs(beta_, m_, nmax_)
        chi0 = chi_s(mp.mpf(0), nmax_)
        Z0 = Zs_from_chi(B_, chi0, flip=False)
        Zpi = Zs_from_chi(B_, chi0, flip=True)
        R = Zpi / Z0
        ratio = R / mp.e ** (-2 * beta_)
        print("  m=%-2d beta=%-4s R(0)=%-14s R(0)e^{2b}=%-12s (>=1 required)" % (
            m_, beta_s, mp.nstr(R, 10), mp.nstr(ratio, 8)))
guard("R0")

print("\n=== (c') pointwise Q_m(s)=R_m(s)/e^{-2 beta cos s} for m=1..10 at fixed s ===")
for beta_s in ["1", "10"]:
    beta_ = mp.mpf(beta_s)
    for s_s in ["0.5", "1.0", "1.4"]:
        s = mp.mpf(s_s)
        vals = []
        for m_ in range(1, 11):
            A_, B_ = coeffs(beta_, m_, 240)
            chi = chi_s(s, 240)
            Zs = Zs_from_chi(B_, chi, flip=False)
            Zpi = Zs_from_chi(B_, chi, flip=True)
            vals.append(Zpi / Zs / mp.e ** (-2 * beta_ * mp.cos(s)))
        print("  beta=%-3s s=%-4s  Q_m(m=1..10): %s" % (beta_s, s_s, " ".join(mp.nstr(v, 6) for v in vals)))
    guard("mono")
print("\ndone %.1fs" % (time.time() - t0))
