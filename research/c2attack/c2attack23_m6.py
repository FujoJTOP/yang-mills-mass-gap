# c2attack23_m6.py -- theta <-> pi-theta fiber-symmetry checks + (P) acid test on M6.
#
# M6: w_b = nu^{*m}, m=b^2, nu = single-plaquette Wilson weight at beta.
#   Z(theta,beta) = sum_n nuhat_n^m n^{1-m} chi_n(theta),  psi(theta) = -d/dbeta log Z.
#   F = m (1 - Num/Den) with Num,Den as in C2ATTACK-18/19 (verified against 2D quadrature).
# Checks:
#   (a) duality for m odd:  Z(pi-th,beta) = exp(-2 beta m) Z(th,-beta)
#   (b) m=2 closed form:    Z(pi-th)/Z(th) = [I1(2b sin(th/2))/sin(th/2)]/[I1(2b cos(th/2))/cos(th/2)]
#   (c) (P): Delta(s)=psi(pi-s)-psi(s) <= 2 cos s ;  report min_s K/(2cos s)
#   (d) symmetry defect: psi(pi-th)-psi(th) != 0  and Z(pi-th)/Z(th) != 1
#   (e) monotonicity in m of Q_m = [Z(pi-s)/Z(s)] / exp(-2 beta cos s)   (numerical only)
# AGENTS.md 7.1: EST PEAK printed. Memory: O(nmax) mpmath scalars.
import time
import mpmath as mp

mp.mp.dps = 60
t0 = time.time()
print("EST PEAK: 0.0005 GB")
pi = mp.pi


def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD %s at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def coeffs(beta, m, nmax):
    """A[n], B[n] for Num/Den and for Z.  B[n] = rho_n^m n^{1-m}; A[n] = 0.5(r_{n-1}+r_{n+1})rho_n^{m-1} n^{1-m}."""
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


def chi_list(theta, nmax, ct_sign_known=None):
    """chi_n(theta) = sin(n theta)/sin(theta), via recurrence chi_{n+1}=2cos(theta)chi_n - chi_{n-1}."""
    c = mp.cos(theta)
    s = mp.sin(theta)
    out = [mp.mpf(0)] * (nmax + 1)
    if abs(s) < mp.mpf('1e-55'):
        # endpoint branch: theta=0 -> n ; theta=pi -> (-1)^{n+1} n
        sign = mp.mpf(1) if c >= 0 else mp.mpf(-1)
        for n in range(1, nmax + 1):
            out[n] = mp.mpf(n) if c >= 0 else mp.mpf(((-1) ** (n + 1)) * n)
        return out
    out[1] = mp.mpf(1)
    if nmax >= 2:
        out[2] = 2 * c
    for n in range(2, nmax):
        out[n + 1] = 2 * c * out[n] - out[n - 1]
    return out


def make_F(A, B, m, nmax):
    def F(theta):
        chi = chi_list(theta, nmax)
        num = mp.mpf(0)
        den = mp.mpf(0)
        for n in range(1, nmax + 1):
            num += A[n] * chi[n]
            den += B[n] * chi[n]
        return m * (1 - num / den)
    return F


def make_Z(B, nmax):
    def Z(theta):
        chi = chi_list(theta, nmax)
        return sum(B[n] * chi[n] for n in range(1, nmax + 1))
    return Z


def scan(m, beta_s, nmax, npts=121, label=""):
    beta = mp.mpf(beta_s)
    A, B = coeffs(beta, m, nmax)
    F = make_F(A, B, m, nmax)
    # endpoints and key values
    psi0 = F(mp.mpf(0)); psipi = F(pi); psi_half = F(pi / 2)
    Delta0 = psipi - psi0
    K0 = 2 - Delta0
    # grid s in (0,pi/2)
    minr = mp.inf; argr = mp.mpf(0)
    maxDelta_over = mp.mpf(-1e9); argmax = mp.mpf(0)
    for k in range(1, npts):
        s = (pi / 2) * mp.mpf(k) / npts
        D = F(pi - s) - F(s)
        Kb = 2 * mp.cos(s) - D
        ratio = Kb / (2 * mp.cos(s))
        if ratio < minr:
            minr, argr = ratio, s
        rr = D / (2 * mp.cos(s))
        if rr > maxDelta_over:
            maxDelta_over, argmax = rr, s
    # slope at pi/2
    h = mp.mpf('1e-12')
    slope = (F(pi / 2 + h) - F(pi / 2 - h)) / (2 * h)
    print("%-2s m=%-2d beta=%-5s nmax=%-4d  d(0)=%-12s K(0)=%-12s minratio=%-11s at s=%-8s  maxDelta/2cos=%-9s  psi'(pi/2)=%-9s" % (
        label, m, beta_s, nmax, mp.nstr(Delta0, 10), mp.nstr(K0, 10), mp.nstr(minr, 9),
        mp.nstr(argr, 6), mp.nstr(maxDelta_over, 6), mp.nstr(slope, 8)))
    return dict(m=m, beta=beta_s, minr=minr, Delta0=Delta0, K0=K0, slope=slope)


print("=== (P) acid test, M6, b=2,3,4  (m=b^2) ===")
BETAS = ["0.1", "1", "2.3", "10", "20"]
NMAX = {4: 260, 9: 200, 16: 180}
res = []
for b in (2, 3, 4):
    m = b * b
    for beta_s in BETAS:
        res.append(scan(m, beta_s, NMAX[m], npts=121, label="b=%d" % b))
        guard()

print("\n=== convergence check (nmax doubled) on worst case m=4,beta=20 and m=16,beta=20 ===")
for (m, beta_s, nmax) in [(4, "20", 420), (16, "20", 320), (9, "10", 320)]:
    scan(m, beta_s, nmax, npts=61, label="chk")
    guard()

print("\n=== (d) symmetry defect: psi(pi-th)-psi(th) at beta=10 (m=4) ===")
beta = mp.mpf(10)
A, B = coeffs(beta, 4, 260)
F = make_F(A, B, 4, 260)
Z = make_Z(B, 260)
for th_s in ["0.3", "1.0", "1.8", "2.5", "3.0"]:
    th = mp.mpf(th_s)
    print("  th=%-5s psi(pi-th)-psi(th)=%-14s Z(pi-th)/Z(th)=%-14s (must be !=0 and !=1)" % (
        th_s, mp.nstr(F(pi - th) - F(th), 10), mp.nstr(Z(pi - th) / Z(th), 10)))
guard("defect")

print("\n=== (a) duality for m odd (b=3, m=9): Z(pi-th,beta) vs e^{-2 beta m} Z(th,-beta) ===")
beta = mp.mpf(10)
A, B = coeffs(beta, 9, 200)
# negative beta: r_n(-b) = (-1)^{n+1} r_n(b), so B_n(-b) = r_n(-b)^m n^{1-m}
I1 = mp.besseli(1, beta)
r = [mp.mpf(0)] * 202
for n in range(1, 202):
    r[n] = n * mp.besseli(n, beta) / I1
Bm = [mp.mpf(0)] * 201
for n in range(1, 201):
    sign = mp.mpf(-1) ** (n + 1)
    Bm[n] = (sign * r[n]) ** 9 * mp.mpf(n) ** (1 - 9)
Zneg = make_Z(Bm, 200)
Zpos = make_Z(B, 200)
# B[] and Bm[] are rho-normalized (divided by nuhat_1^m at the respective beta),
# so after normalization the duality is exactly  Z_r(pi-th,beta) = Z_r(th,-beta).
for th_s in ["0.4", "1.5", "2.6"]:
    th = mp.mpf(th_s)
    lhs = Zpos(pi - th)
    rhs = Zneg(th)
    print("  th=%-4s Z_r(pi-th)=%-16s  Z_r(th,-b)=%-16s  rel.diff=%-10s" % (
        th_s, mp.nstr(lhs, 12), mp.nstr(rhs, 12), mp.nstr((lhs - rhs) / lhs, 5)))
guard("duality")

print("\n=== (b) m=2 closed form: R = [I1(2b sin(t/2))/sin(t/2)]/[I1(2b cos(t/2))/cos(t/2)] ===")
for beta_s in ["1", "10"]:
    beta = mp.mpf(beta_s)
    A, B = coeffs(beta, 2, 200)
    Z = make_Z(B, 200)
    for th_s in ["0.5", "1.57", "2.5"]:
        th = mp.mpf(th_s)
        lhs = Z(pi - th) / Z(th)
        sin_h = mp.sin(th / 2); cos_h = mp.cos(th / 2)
        rhs = (mp.besseli(1, 2 * beta * sin_h) / sin_h) / (mp.besseli(1, 2 * beta * cos_h) / cos_h)
        print("  beta=%-3s th=%-5s series=%-14s bessel=%-14s rel.diff=%-8s" % (
            beta_s, th_s, mp.nstr(lhs, 12), mp.nstr(rhs, 12), mp.nstr((lhs - rhs) / lhs, 5)))
guard("m2")

print("\n=== (e) monotonicity in m of Q_m = R_m(s)/exp(-2 beta cos s)  (numerical only) ===")
for beta_s in ["1", "10"]:
    beta = mp.mpf(beta_s)
    print(" beta=%s : m=1..8, min over s-grid of Q_m (should be >=1 for (P)); Q_1=1 exactly" % beta_s)
    for m in range(1, 9):
        A, B = coeffs(beta, m, 220)
        Z = make_Z(B, 220)
        qmin = mp.inf
        for k in range(1, 60):
            s = (pi / 2) * mp.mpf(k) / 60
            R = Z(pi - s) / Z(s)
            Q = R / mp.e ** (-2 * beta * mp.cos(s))
            if Q < qmin:
                qmin = Q
        print("   m=%-2d  min_s Q_m = %s" % (m, mp.nstr(qmin, 8)))
        guard("mono")
print("\ndone %.1fs" % (time.time() - t0))
