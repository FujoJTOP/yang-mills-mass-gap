# -*- coding: utf-8 -*-
"""
_c2e1_arith2_1.py  (辅助证明bot1, 数值执手)  -- 体积墙单: C2E1 第 2 轮纯算术独立核验
约定 (逐字, 本轮 betaK = 0.007):
  gamma = 3*pi^2/11 ; 8b0 = 1/gamma ; q = 51/121 ; betaK = 0.007
  beta1 = betaK + ln2/gamma ; L0(beta) = exp(gamma*(beta-betaK)) ; K(beta,b) = (beta-betaK)/(8b0*ln b)
  a(beta) = exp(-gamma*beta)*beta^q (Lambda=1) ; xi_lat(beta) = exp(gamma*beta)/1.5
判据: |computed - expected| <= 0.5*10^(-dp)  (dp = 期望值所给的小数位) => computed 能四舍五入到 expected.
纯算术, 无格点对象.
"""
import math
import time

t0 = time.time()


def guard():
    if time.time() - t0 > 200.0:
        print("TIME GUARD: %.1fs" % (time.time() - t0))
        raise SystemExit(3)


print("DIMCHECK: N/A (pure arithmetic, no lattice operator)")
print("APPLICABILITY: AGENTS.md 7.7 NOT APPLICABLE -- pure arithmetic constants; no lattice/transfer-matrix operator")
peak = 1.0e5
print("EST PEAK: %.6f GB  (limit 3 GB)" % (peak / 1e9))
assert peak < 3e9

TAGS = []


def cmp(name, val, exp, dp):
    d = abs(val - exp)
    unit = 0.5 * 10.0 ** (-dp)
    tag = "MATCH" if d <= unit else "MISMATCH"
    TAGS.append(tag == "MATCH")
    print("%-24s = %.15g | expected %.15g | |diff|=%.2e (half-ulp=%.1e) | %s"
          % (name, val, exp, d, unit, tag), flush=True)
    return d


gamma = 3.0 * math.pi ** 2 / 11.0
b0 = 1.0 / (8.0 * gamma)
q = 51.0 / 121.0
betaK = 0.007
ln2 = math.log(2.0)
beta1 = betaK + ln2 / gamma


def L0(beta):
    return math.exp(gamma * (beta - betaK))


def K(beta, bb=2.0):
    return (beta - betaK) / (8.0 * b0 * math.log(bb))


def a_of(beta):
    return math.exp(-gamma * beta) * beta ** q


def xi_lat(beta):
    return math.exp(gamma * beta) / 1.5


betas = [1.0 / 9.0, beta1, 0.5, 1.0, 2.0, 2.3, 2.5, 3.0, 10.0]

# ------------------------------------------------------------------ A1
guard()
print("\n--- A1 ---")
cmp("A1 gamma", gamma, 2.691710291206189, 15)
cmp("A1 8b0=1/gamma", 8.0 * b0, 0.371511006688572, 15)
cmp("A1 q", q, 0.421487603306, 12)
print("A1 q - 51/121 = %.3e" % (q - 51.0 / 121.0))

# ------------------------------------------------------------------ A2
guard()
print("\n--- A2 ---")
cmp("A2 beta1", beta1, 0.264511806833, 12)
expL = [1.323443364, 2.000000000, 3.769766916, 14.481447091, 213.701164251,
        479.187373694, 820.926644074, 3153.565200789, 480580670548.4]
dpL = [9, 9, 9, 9, 9, 9, 9, 9, 1]
for i, beta in enumerate(betas):
    cmp("A2 L0(%.9f)" % beta, L0(beta), expL[i], dpL[i])

# ------------------------------------------------------------------ A3
guard()
print("\n--- A3 ---")
expK = [0.404296457, 1.000000000, 1.914475325, 3.856133869, 7.739450958,
        8.904446084, 9.681109502, 11.622768046, 38.805987667]
for i, beta in enumerate(betas):
    cmp("A3 K(%.9f)" % beta, K(beta, 2.0), expK[i], 9)
K2 = K(2.0, 2.0)
Ke = K(2.0, math.e)
print("A3 selfcheck literal  : K(b=2) = %.15g ; K(b=e)*ln2 = %.15g ; |diff| = %.3e"
      % (K2, Ke * ln2, abs(K2 - Ke * ln2)))
print("A3 selfcheck corrected: K(b=2)*ln2 = %.15g ; K(b=e) = %.15g ; |diff| = %.3e"
      % (K2 * ln2, Ke, abs(K2 * ln2 - Ke)))
print("A3 b^K(b=2) - exp(gamma(beta-betaK)) at beta=2 : %.3e"
      % abs(2.0 ** K2 - math.exp(gamma * (2.0 - betaK))))

# ------------------------------------------------------------------ A4
guard()
print("\n--- A4 ---")
cmp("A4 beta(L0=3)", betaK + math.log(3.0) / gamma, 0.415146557324, 12)
cmp("A4 beta(L0=4)", betaK + math.log(4.0) / gamma, 0.522023613666, 12)

# ------------------------------------------------------------------ A5
guard()
print("\n--- A5 ---")
expB = [0.264511807, 0.522023614, 1.037047227, 2.278300221]
for i, Lv in enumerate((2.0, 4.0, 16.0, 452.0)):
    cmp("A5 beta_*(L=%g)" % Lv, betaK + (1.0 / gamma) * math.log(Lv), expB[i], 9)

# ------------------------------------------------------------------ A6
guard()
print("\n--- A6 ---")
bmax = q / gamma
amax = a_of(bmax)
cmp("A6 beta_max=q/gamma", bmax, 0.156587283811, 12)
cmp("A6 a_max", amax, 0.300296384163, 12)
cmp("A6 a(0.007)", a_of(0.007), 0.121213941410, 12)
cmp("A6 a(0.007)/a_max", a_of(0.007) / amax, 0.403647689, 9)
cmp("A6 1/(2a_max)", 1.0 / (2.0 * amax), 1.665021713, 9)

# ------------------------------------------------------------------ A7
guard()
print("\n--- A7 ---")
x23 = xi_lat(2.3)
l23 = L0(2.3)
cmp("A7 xi_lat(2.3)", x23, 325.534537, 6)
cmp("A7 L0(2.3)", l23, 479.187374, 6)
cmp("A7 L0/xi_lat", l23 / x23, 1.472001642, 9)
print("A7 identity L0/xi_lat - 1.5*exp(-gamma*betaK) = %.3e"
      % (l23 / x23 - 1.5 * math.exp(-gamma * betaK)))

# ------------------------------------------------------------------ A8
guard()
print("\n--- A8 ---")
F = math.exp(gamma * (1.0 / 36.0 - betaK))
cmp("A8 F", F, 1.057519, 6)
cmp("A8 453.123148*F", 453.123148 * F, 479.187374, 6)
print("A8 cross: 453.123148*1.057519 = %.9f (product of the two quoted numbers) ; 453.123148*F = %.9f"
      % (453.123148 * 1.057519, 453.123148 * F))

# ------------------------------------------------------------------ A9
guard()
print("\n--- A9 ---")


def C6(b):
    return 105.0 * b + 2282.0 * b ** 2 + 53928.0 * b ** 3 + 1333620.0 * b ** 4 + 33950013.0 * b ** 5


cmp("A9 C_SC^(6)(0.007)", C6(0.007), 0.869087, 6)
cmp("A9 C_SC^(6)(1/36)", C6(1.0 / 36.0), 7.1888074, 7)
cmp("A9 (1+C6)*0.007", (1.0 + C6(0.007)) * 0.007, 0.013084, 6)
cmp("A9 105/36", 105.0 / 36.0, 2.916667, 6)

# ------------------------------------------------------------------ A10
guard()
print("\n--- A10 ---")
expP = [0.981334, 1.559257, 2.590029]
for i, beta in enumerate((1.0, 3.0, 10.0)):
    cmp("A10 L0*a(beta=%g)" % beta, L0(beta) * a_of(beta), expP[i], 6)
print("A10 identity L0*a - exp(-gamma*betaK)*beta^q : residuals %s"
      % ["%.2e" % abs(L0(bb) * a_of(bb) - math.exp(-gamma * betaK) * bb ** q) for bb in (1.0, 3.0, 10.0)])

# ------------------------------------------------------------------ B1
guard()
print("\n--- B1 ---")
res = 0.0
for beta in (0.5, 1.0, 2.0, 5.0, 10.0):
    lhs = (1.0 / (beta * L0(beta))) / a_of(beta)
    rhs = math.exp(gamma * betaK) * beta ** (-1.0 - q)
    res = max(res, abs(lhs - rhs))
print("B1 max |(c/(beta L0))/a - c*Lambda*exp(gamma*betaK)*beta^(-1-q)| = %.3e" % res)
cmp("B1 1+q", 1.0 + q, 1.421487603, 9)

# ------------------------------------------------------------------ B2
print("\n--- B2 (c=1, Lambda=1, betaK=0.007) ---")
for beta in (2.0, 5.0, 10.0, 20.0):
    print("B2 beta=%4g : exp(gamma*betaK)*beta^(-1-q) = %.12f" % (beta, math.exp(gamma * betaK) * beta ** (-1.0 - q)))

# ------------------------------------------------------------------ B3
print("\n--- B3 ---")
L0c = 10.3
Ls = [Lv for Lv in range(2, 11) if Lv < L0c]
mn = min(1.0 / Lv for Lv in Ls)
print("B3 min_{2<=L<%.1f} m_L = 1/L = %.12f (L=%d)" % (L0c, mn, max(Ls)))
print("B3 min{1, that} = %.12f ; >0 : %s" % (min(1.0, mn), min(1.0, mn) > 0))

# ------------------------------------------------------------------ summary
print("\n=== summary ===")
print("DIMCHECK: N/A (pure arithmetic, no lattice operator)")
print("EST PEAK: %.6f GB" % (peak / 1e9))
print("elapsed = %.2f s" % (time.time() - t0))
print("verdict = %s" % ("OK" if all(TAGS) else "MISMATCH"))
print("items = %d ; MISMATCH = %d" % (len(TAGS), sum(1 for x in TAGS if not x)))
print("TOOL-FAIL: 0")
