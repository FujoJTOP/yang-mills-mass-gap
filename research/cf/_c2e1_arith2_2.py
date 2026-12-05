# -*- coding: utf-8 -*-
"""
_c2e1_arith2_2.py  (辅助证明bot1, 数值执手)  -- 体积墙单 W41: C2E1 第 2 轮纯算术独立核验 (高精度版)
约定 (逐字, 本轮 betaK = 0.007):
  gamma = 3*pi^2/11 ; 8b0 = 1/gamma ; q = 51/121 ; betaK = 0.007
  beta1 = betaK + ln2/gamma ; L0(beta) = exp(gamma*(beta-betaK)) ; K(beta,b) = (beta-betaK)/(8b0*ln b)
  a(beta) = exp(-gamma*beta)*beta^q (Lambda=1) ; xi_lat(beta) = exp(gamma*beta)/1.5
精度: Decimal, 60 位有效数字; pi 用 Machin 公式; 级数 C_SC^(6) 用 Fraction 精确有理数.
判据: |computed - expected| <= 0.5*10^(-dp)  (dp = 期望值所给小数位) => 能四舍五入到 expected.
纯算术, 无格点对象.
"""
import time
from decimal import Decimal, getcontext
from fractions import Fraction

t0 = time.time()


def guard():
    if time.time() - t0 > 200.0:
        print("TIME GUARD: %.1fs" % (time.time() - t0))
        raise SystemExit(3)


print("DIMCHECK: N/A (pure arithmetic, no lattice operator)")
print("APPLICABILITY: AGENTS.md 7.7 NOT APPLICABLE -- pure arithmetic constants; no lattice/transfer-matrix operator")
peak = 2.0e6
print("EST PEAK: %.6f GB  (limit 3 GB)" % (peak / 1e9))
assert peak < 3e9

getcontext().prec = 60
D = Decimal

TAGS = []


def cmp(name, val, exp_str, dp):
    exp = D(exp_str)
    d = abs(val - exp)
    unit = D(5) * (D(10) ** (-dp - 1))
    tag = "MATCH" if d <= unit else "MISMATCH"
    TAGS.append(tag == "MATCH")
    print("%-24s = %s | expected %s | |diff|=%.3e (half-ulp=%.1e) | %s"
          % (name, format(val, '.18e'), exp_str, d, unit, tag), flush=True)
    return d


def pi_machin():
    def atan_inv(n):
        n = D(n)
        s = D(0)
        term = D(1) / n
        k = 0
        while True:
            t = term / (2 * k + 1)
            if t == 0:
                break
            s += t if k % 2 == 0 else -t
            term = term / (n * n)
            k += 1
        return s
    return 16 * atan_inv(5) - 4 * atan_inv(239)


PI = pi_machin()
gamma = 3 * PI * PI / 11
b0 = D(1) / (8 * gamma)
q = D(51) / D(121)
betaK = D("0.007")
ln2 = D(2).ln()
beta1 = betaK + ln2 / gamma


def L0(beta):
    return (gamma * (beta - betaK)).exp()


def K(beta, bb=2):
    return (beta - betaK) / (8 * b0 * D(bb).ln())


def a_of(beta):
    return (-gamma * beta).exp() * (beta ** q)


def xi_lat(beta):
    return (gamma * beta).exp() / D("1.5")


betas = [D(1) / D(9), beta1, D("0.5"), D(1), D(2), D("2.3"), D("2.5"), D(3), D(10)]

# ------------------------------------------------------------------ A1
guard()
print("\n--- A1 ---")
cmp("A1 gamma", gamma, "2.691710291206189", 15)
cmp("A1 8b0=1/gamma", 8 * b0, "0.371511006688572", 15)
cmp("A1 q", q, "0.421487603306", 12)
print("A1 8b0*gamma - 1 = %s" % format(8 * b0 * gamma - 1, '.3e'))
print("A1 q - Fraction(51,121) = %s" % format(q - D(Fraction(51, 121).numerator) / D(Fraction(51, 121).denominator), '.3e'))

# ------------------------------------------------------------------ A2
guard()
print("\n--- A2 ---")
cmp("A2 beta1", beta1, "0.264511806833", 12)
expL = ["1.323443364", "2.000000000", "3.769766916", "14.481447091", "213.701164251",
        "479.187373694", "820.926644074", "3153.565200789", "480580670548.4"]
dpL = [9, 9, 9, 9, 9, 9, 9, 9, 1]
for i, beta in enumerate(betas):
    cmp("A2 L0(%.9f)" % float(beta), L0(beta), expL[i], dpL[i])

# ------------------------------------------------------------------ A3
guard()
print("\n--- A3 ---")
expK = ["0.404296457", "1.000000000", "1.914475325", "3.856133869", "7.739450958",
        "8.904446084", "9.681109502", "11.622768046", "38.805987667"]
for i, beta in enumerate(betas):
    cmp("A3 K(%.9f)" % float(beta), K(beta, 2), expK[i], 9)
K2 = K(D(2), 2)
Ke = K(D(2), D(1).exp())
print("A3 selfcheck literal  : K(b=2)=%s ; K(b=e)*ln2=%s ; |diff|=%.3e"
      % (format(K2, '.18e'), format(Ke * ln2, '.18e'), abs(K2 - Ke * ln2)))
print("A3 selfcheck corrected: K(b=2)*ln2=%s ; K(b=e)=%s ; |diff|=%.3e"
      % (format(K2 * ln2, '.18e'), format(Ke, '.18e'), abs(K2 * ln2 - Ke)))
for bb in (2, 3, 7):
    bD = D(bb)
    lhs = bD ** K(D(2), bb)
    rhs = (gamma * (D(2) - betaK)).exp()
    print("A3 b^K(b=%d) - exp(gamma(beta-betaK)) @beta=2 : %.3e" % (bb, abs(lhs - rhs)))

# ------------------------------------------------------------------ A4
guard()
print("\n--- A4 ---")
cmp("A4 beta(L0=3)", betaK + D(3).ln() / gamma, "0.415146557324", 12)
cmp("A4 beta(L0=4)", betaK + D(4).ln() / gamma, "0.522023613666", 12)

# ------------------------------------------------------------------ A5
guard()
print("\n--- A5 ---")
expB = ["0.264511807", "0.522023614", "1.037047227", "2.278300221"]
for i, Lv in enumerate((2, 4, 16, 452)):
    cmp("A5 beta_*(L=%d)" % Lv, betaK + D(Lv).ln() / gamma, expB[i], 9)

# ------------------------------------------------------------------ A6
guard()
print("\n--- A6 ---")
bmax = q / gamma
amax = a_of(bmax)
cmp("A6 beta_max=q/gamma", bmax, "0.156587283811", 12)
cmp("A6 a_max", amax, "0.300296384163", 12)
cmp("A6 a(0.007)", a_of(betaK), "0.121213941410", 12)
cmp("A6 a(0.007)/a_max", a_of(betaK) / amax, "0.403647689", 9)
cmp("A6 1/(2a_max)", 1 / (2 * amax), "1.665021713", 9)
# 自检: d/dbeta ln a = -gamma + q/beta , 在 beta=q/gamma 处为 0
print("A6 (d/dbeta)ln a at q/gamma = %.3e" % (abs(-gamma + q / bmax)))

# ------------------------------------------------------------------ A7
guard()
print("\n--- A7 ---")
x23 = xi_lat(D("2.3"))
l23 = L0(D("2.3"))
cmp("A7 xi_lat(2.3)", x23, "325.534537", 6)
cmp("A7 L0(2.3)", l23, "479.187374", 6)
cmp("A7 L0/xi_lat", l23 / x23, "1.472001642", 9)
print("A7 L0/xi_lat - 1.5*exp(-gamma*0.007) = %.3e" % abs(l23 / x23 - D("1.5") * (-gamma * betaK).exp()))

# ------------------------------------------------------------------ A8
guard()
print("\n--- A8 ---")
F = (gamma * (D(1) / D(36) - betaK)).exp()
cmp("A8 F", F, "1.057519", 6)
cmp("A8 453.123148*F", D("453.123148") * F, "479.187374", 6)
print("A8 453.123148*1.057519 = %s" % format(D("453.123148") * D("1.057519"), '.12f'))

# ------------------------------------------------------------------ A9 (exact rational)
guard()
print("\n--- A9 ---")
C6 = {1: 105, 2: 2282, 3: 53928, 4: 1333620, 5: 33950013}
b = Fraction(7, 1000)
val007 = sum(C6[n] * b ** n for n in C6)
print("A9 C_SC^(6)(0.007) exact = %s = %s" % (val007, format(D(val007.numerator) / D(val007.denominator), '.20f')))
cmp("A9 C_SC^(6)(0.007)", D(val007.numerator) / D(val007.denominator), "0.869087", 6)
val136 = sum(C6[n] * Fraction(1, 36) ** n for n in C6)
print("A9 C_SC^(6)(1/36) exact = %s = %s" % (val136, format(D(val136.numerator) / D(val136.denominator), '.20f')))
cmp("A9 C_SC^(6)(1/36)", D(val136.numerator) / D(val136.denominator), "7.1888074", 7)
v2 = (1 + D(val007.numerator) / D(val007.denominator)) * D("0.007")
cmp("A9 (1+C6)*0.007", v2, "0.013084", 6)
cmp("A9 105/36", D(105) / D(36), "2.916667", 6)

# ------------------------------------------------------------------ A10
guard()
print("\n--- A10 ---")
expP = ["0.981334", "1.559257", "2.590029"]
for i, bet in enumerate((D(1), D(3), D(10))):
    cmp("A10 L0*a(beta=%d)" % int(bet), L0(bet) * a_of(bet), expP[i], 6)
print("A10 L0*a - exp(-gamma*0.007)*beta^q : residuals %s"
      % ["%.2e" % abs(L0(bet) * a_of(bet) - (-gamma * betaK).exp() * bet ** q) for bet in (D(1), D(3), D(10))])

# ------------------------------------------------------------------ B1
guard()
print("\n--- B1 ---")
res = D(0)
for bet in (D("0.5"), D(1), D(2), D(5), D(10)):
    lhs = (1 / (bet * L0(bet))) / a_of(bet)
    rhs = (gamma * betaK).exp() * bet ** (-1 - q)
    res = max(res, abs(lhs - rhs))
print("B1 max |(c/(beta L0))/a - c*Lambda*exp(gamma*betaK)*beta^(-1-q)| = %.3e" % res)
cmp("B1 1+q", 1 + q, "1.421487603", 9)

# ------------------------------------------------------------------ B2
print("\n--- B2 (c=1, Lambda=1, betaK=0.007) ---")
for bet in (2, 5, 10, 20):
    v = (gamma * betaK).exp() * D(bet) ** (-1 - q)
    print("B2 beta=%4d : exp(gamma*betaK)*beta^(-1-q) = %s" % (bet, format(v, '.15f')))

# ------------------------------------------------------------------ B3
print("\n--- B3 ---")
L0c = Fraction(103, 10)
Ls = [Lv for Lv in range(2, 11) if Fraction(Lv) < L0c]
mn = min(Fraction(1, Lv) for Lv in Ls)
print("B3 min_{2<=L<10.3} 1/L = %s (L=%d) ; min{1,that} = %s ; >0 : %s"
      % (float(mn), max(Ls), float(min(Fraction(1), mn)), min(Fraction(1), mn) > 0))

# ------------------------------------------------------------------ summary
print("\n=== summary ===")
print("DIMCHECK: N/A (pure arithmetic, no lattice operator)")
print("EST PEAK: %.6f GB" % (peak / 1e9))
print("elapsed = %.2f s" % (time.time() - t0))
print("verdict = %s" % ("OK" if all(TAGS) else "MISMATCH"))
print("items = %d ; MISMATCH = %d" % (len(TAGS), sum(1 for x in TAGS if not x)))
print("TOOL-FAIL: 0")
