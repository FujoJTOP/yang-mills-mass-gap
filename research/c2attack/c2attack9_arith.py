# -*- coding: utf-8 -*-
"""C2ATTACK-9: L0 window freedom + relaxation exponent delta.

Pure scalar arithmetic (Decimal, prec=50).  No arrays, no lattice objects.
Outputs:
  (1) L0(beta) for several admissible endpoints beta^(K);
  (2) omega_toron = 4/(beta L0^3), a(beta), ratio, needed lift;
  (3) max over window choices (beta^(K) -> beta_max) closed form + numbers;
  (4) delta_min solving omega_toron(L0) = c a(beta)^(1+delta), beta = 2.3, 10;
  (5) bookkeeping checks: b-independence, q-power in a(..)/a(..), brief-formula.
"""
import time
from decimal import Decimal, getcontext

getcontext().prec = 50
t0 = time.time()


def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)


print("EST PEAK: 0.0000 GB (pure scalar arithmetic)")
print("DIMCHECK: N/A (pure arithmetic, no lattice operator)")

PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899")
GAMMA = Decimal(3) * PI * PI / Decimal(11)          # 3*pi^2/11
Q = Decimal(51) / Decimal(121)                       # 51/121
B0 = Decimal(11) / (Decimal(24) * PI * PI)           # 11/(24 pi^2)
E = Decimal(1).exp()

# admissible / reference endpoints beta^(K)
BK_CERT = Decimal("0.000000006391")      # C2E1-3 certified (E2) endpoint 6.391e-9
BK_007 = Decimal("0.007")                # C2E1-2 value
BK_PEN = Decimal("0.01237313")           # C2E2-2 Penrose-conditional certified I
BK_36 = Decimal(1) / Decimal(36)         # C2E1-1 old
BK_EDGE = Decimal(1) / Decimal(9)        # Dobrushin window edge (absolute ceiling)


def a(beta):
    """a(beta) = Lambda^{-1} exp(-gamma* beta) beta^q, Lambda=1 (lattice units)."""
    return (-GAMMA * beta + Q * beta.ln()).exp()


def L0(beta, bk):
    """L0(beta) = b^K = exp(gamma* (beta - beta^(K)))."""
    return (GAMMA * (beta - bk)).exp()


def omega(beta, l0):
    """free-theory toron gap omega_toron = 4/(beta L^3)."""
    return Decimal(4) / (beta * l0 * l0 * l0)


def delta_min(beta, bk, c):
    """delta solving omega(L0(beta,bk)) = c * a(beta)^(1+delta)."""
    num = Decimal(3) * GAMMA * (beta - bk) + c.ln() + (beta / Decimal(4)).ln()
    den = GAMMA * beta - Q * beta.ln()
    return num / den - Decimal(1)


def fmt(x, nd=15):
    return format(x, "." + str(nd) + "g")


print("\n=== constants ===")
print("gamma* =", fmt(GAMMA, 16))
print("q      =", fmt(Q, 16))
print("8b0    =", fmt(Decimal(8) * B0, 16))
print("e^(gamma*/9) =", fmt((GAMMA / Decimal(9)).exp(), 12),
      " (max L0 gain over beta^K in (0,1/9))")
print("e^(gamma*/3) =", fmt((GAMMA / Decimal(3)).exp(), 12),
      " (max omega gain = cube of the above)")

print("\n=== brief formula check ===")
for beta in (Decimal("2.3"), Decimal("10")):
    brief = (GAMMA * beta).exp() * (Q * beta.ln()).exp() / a(beta)   # e^{gamma beta} beta^q / a
    print("beta=%s: e^{gamma*beta}beta^q/a = %s ; e^{2 gamma* beta} = %s ; ratio = %s"
          % (fmt(beta), fmt(brief, 12), fmt((2 * GAMMA * beta).exp(), 12),
             fmt(brief / (2 * GAMMA * beta).exp(), 12)))
    print("        correct form e^{-gamma*betaK}beta^q/a at betaK=0.007: %s ; L0 = %s"
          % (fmt((-GAMMA * BK_007).exp() * (Q * beta.ln()).exp() / a(beta), 12),
             fmt(L0(beta, BK_007), 12)))

print("\n=== b-independence of L0 (step-count identity) ===")
beta_test = Decimal("1")
for b in (Decimal("2"), Decimal("3"), Decimal("7"), Decimal("1.5")):
    lnb = b.ln()
    K = (beta_test - BK_007) / (Decimal(8) * B0 * lnb)
    bK = (K * lnb).exp()
    print("b=%s  K=%s  b^K=%s  L0=%s  diff=%s"
          % (fmt(b, 6), fmt(K, 10), fmt(bK, 14), fmt(L0(beta_test, BK_007), 14),
             fmt(bK - L0(beta_test, BK_007), 4)))

print("\n=== q-power: a(betaK)/a(beta) is NOT b^K ===")
for beta in (Decimal("2.3"), Decimal("10")):
    for bk, name in ((BK_007, "0.007"), (BK_CERT, "6.391e-9")):
        bK = L0(beta, bk)
        aratio = a(bk) / a(beta)
        qpow = (bk / beta) ** Q
        print("beta=%s betaK=%s: b^K=%s ; a(betaK)/a(beta)=%s ; ratio=%s ; (betaK/beta)^q=%s"
              % (fmt(beta, 6), name, fmt(bK, 12), fmt(aratio, 12),
                 fmt(aratio / bK, 12), fmt(qpow, 12)))

print("\n=== main table: L0, omega, a, ratio, needed lift ===")
header = ("beta", "betaK", "L0", "omega_toron", "a(beta)", "omega/a", "a/omega")
print("%-6s %-12s %-16s %-14s %-14s %-14s %-14s" % header)
rows = []
for beta in (Decimal("2.3"), Decimal("3"), Decimal("10")):
    av = a(beta)
    for bk, name in ((BK_CERT, "6.391e-9"), (BK_007, "0.007"),
                     (BK_PEN, "0.01237313"), (BK_36, "1/36"), (BK_EDGE, "1/9")):
        l0 = L0(beta, bk)
        om = omega(beta, l0)
        ratio = om / av
        print("%-6s %-12s %-16s %-14s %-14s %-14s %-14s"
              % (fmt(beta, 6), name, fmt(l0, 12), fmt(om, 10), fmt(av, 10),
                 fmt(ratio, 10), fmt(1 / ratio, 10)))
        if name in ("6.391e-9", "1/9"):
            rows.append((beta, name, l0, om, av, ratio))

print("\n=== max over choice: closed form at beta_max = 1/9 (ceiling) and 0.01237313 ===")
for beta in (Decimal("2.3"), Decimal("10")):
    av = a(beta)
    for bk, name in ((BK_EDGE, "1/9"), (BK_PEN, "0.01237313")):
        l0min = L0(beta, bk)
        ratio = omega(beta, l0min) / av
        closed = Decimal(4) * (Decimal(3) * GAMMA * bk - 2 * GAMMA * beta).exp() \
            / (beta * (Q * beta.ln()).exp())
        print("beta=%s beta_max=%s: L0min=%s ratio=%s closed=%s rel.diff=%s"
              % (fmt(beta, 6), name, fmt(l0min, 12), fmt(ratio, 12),
                 fmt(closed, 12), fmt(closed / ratio - 1, 4)))

print("\n=== delta_min: omega(L0) = c a^(1+delta) ===")
print("(delta_min = [3 gamma*(beta-betaK) + ln c + ln(beta/4)] / [gamma* beta - q ln beta] - 1)")
for beta in (Decimal("2.3"), Decimal("10")):
    for bk, name in ((BK_CERT, "6.391e-9"), (BK_007, "0.007"), (BK_PEN, "0.01237313")):
        for c, cname in ((Decimal(1), "c=1"), (Decimal("1.66502"), "c1=1.66502")):
            d = delta_min(beta, bk, c)
            # plug back
            l0 = L0(beta, bk)
            om = omega(beta, l0)
            rhs = c * ((Decimal(1) + d) * (-GAMMA * beta + Q * beta.ln())).exp()
            print("beta=%-5s betaK=%-12s %-12s delta_min=%-14s check omega/rhs=%s"
                  % (fmt(beta, 6), name, cname, fmt(d, 12), fmt(om / rhs, 10)))
    # residual at delta=2 (c=1)
    bk = BK_CERT
    l0 = L0(beta, bk)
    ratio_d2 = omega(beta, l0) / ((Decimal(3) * (-GAMMA * beta + Q * beta.ln())).exp())
    print("  beta=%s: at delta=2, omega/(c a^3) = %s  (must be >=1 to work)"
          % (fmt(beta, 6), fmt(ratio_d2, 10)))
    # asymptotic coefficient
    print("  beta=%s: asymptotic delta_min - 2 ~ (1+3q) ln(beta)/(gamma* beta) = %s"
          % (fmt(beta, 6), fmt((Decimal(1) + 3 * Q) * beta.ln() / (GAMMA * beta), 10)))

print("\n=== b=2 integer-step window (rounding only makes L0 larger) ===")
b = Decimal(2)
lnb = b.ln()
for beta in (Decimal("2.3"), Decimal("10")):
    K = (beta - BK_007) / (Decimal(8) * B0 * lnb)
    Kc = K.to_integral_value(rounding="ROUND_CEILING")
    lint = (Kc * lnb).exp()
    lcont = L0(beta, BK_007)
    print("beta=%s: K=%s ceil=%s L0_int=%s L0_cont=%s ratio=%s omega ratio=%s"
          % (fmt(beta, 6), fmt(K, 10), fmt(Kc, 6), fmt(lint, 12), fmt(lcont, 12),
             fmt(lint / lcont, 8), fmt((lcont / lint) ** 3, 8)))

print("\n=== delta_min at the ceiling window beta_max=1/9 (c=1) ===")
for beta in (Decimal("2.3"), Decimal("10")):
    d = delta_min(beta, BK_EDGE, Decimal(1))
    print("beta=%s delta_min(beta_max=1/9, c=1) = %s" % (fmt(beta, 6), fmt(d, 12)))

print("\n=== delta_min sweep (c=1, betaK=6.391e-9) ===")
for beta in (Decimal("2.3"), Decimal("3"), Decimal("4"), Decimal("5"),
             Decimal("6"), Decimal("10"), Decimal("100")):
    print("beta=%-6s delta_min=%s" % (fmt(beta, 6), fmt(delta_min(beta, BK_CERT, Decimal(1)), 12)))

print("\n=== elapsed: %.3f s ===" % (time.time() - t0))
