# -*- coding: utf-8 -*-
"""
_c2e1_arith_1.py  (辅助证明bot1, 数值执手)  -- W33: C-2 (E1) 纯算术表第二路
无格点/无矩阵/无数组; 只按 docs/C2E1-1.md §1.4/§6.2 的常数定义逐项复算并比对.
"""
import time
import math

t0 = time.time()


def guard():
    if time.time() - t0 > 200.0:
        print("TIME GUARD: %.1fs" % (time.time() - t0))
        raise SystemExit(3)


print("DIMCHECK: N/A (pure arithmetic, no lattice operator)")


def step(name, val, exp, rtol, digits=15):
    ok = abs(val - exp) <= rtol * max(1.0, abs(exp))
    print("%s = %.*g | expected = %.*g | %s" % (name, digits, val, digits, exp, "MATCH" if ok else "DIFF"))
    return ok


peak = 1.0e5
print("EST PEAK: %.6f GB" % (peak / 1e9))
assert peak < 3e9

# ------------------------------------------------------------------ constants
b0 = 11.0 / (24.0 * math.pi ** 2)
gamma = 1.0 / (8.0 * b0)
b = 2.0
beta_star = 1.0 / 36.0
q = 51.0 / 121.0


def K(beta, bb=b):
    return (beta - beta_star) / (8.0 * b0 * math.log(bb))


def L0(beta):
    return math.exp(gamma * (beta - beta_star))


def a_of(beta):
    return math.exp(-gamma * beta) * beta ** q


def xi(beta):
    return math.exp(gamma * beta) / 1.5


beta_1 = beta_star + math.log(2.0) / gamma

guard()
# ------------------------------------------------------------------ (A)
step("(A1) gamma", gamma, 2.69171029120619, 1e-14)
step("(A2) 8*b_0", 8.0 * b0, 0.371511006688572, 1e-14)
step("(A3) 8*b_0*log(2)", 8.0 * b0 * math.log(2.0), 0.257511806833171, 1e-14)
step("(A4) beta_1", beta_1, 0.285289584610948, 1e-14)
step("(A4b) beta_1/(1/9)", beta_1 / (1.0 / 9.0), 2.567606, 1e-6)
step("(A5a) L_0(beta_1)", L0(beta_1), 2.0, 1e-12)
step("(A5b) L_0(1/9)", L0(1.0 / 9.0), 1.2515, 5e-5)

# ------------------------------------------------------------------ (B)
guard()
mx = 0.0
for (bb, beta) in ((2, 1.0), (3, 2.3), (7, 10.0)):
    lhs = bb ** ((beta - beta_star) / (8.0 * b0 * math.log(bb)))
    rhs = math.exp(gamma * (beta - beta_star))
    d = abs(lhs - rhs)
    mx = max(mx, d)
    print("(B) (b,beta)=(%g,%g) : LHS=%.15g RHS=%.15g |diff|=%.3e" % (bb, beta, lhs, rhs, d))

print("(B) max|LHS-RHS| = %.3e | expected < 1e-12 | %s" % (mx, "MATCH" if mx < 1e-12 else "DIFF"))
mxrel = max(abs(bb ** ((beta - beta_star) / (8.0 * b0 * math.log(bb))) - math.exp(gamma * (beta - beta_star))) / math.exp(gamma * (beta - beta_star)) for (bb, beta) in ((2, 1.0), (3, 2.3), (7, 10.0)))
print("(B) max RELATIVE diff = %.3e | expected < 1e-12 | %s" % (mxrel, "MATCH" if mxrel < 1e-12 else "DIFF"))

# ------------------------------------------------------------------ (C)
guard()
betas = [1.0 / 9.0, 0.285290, 0.5, 1.0, 2.0, 2.3, 2.5, 3.0, 10.0]
expL = [1.2515, 2.0000, 3.5647, 13.6938, 202.0774, 453.1231, 776.2743, 2982.0347, 4.5444e11]
expK = [0.3236, 1.0000, 1.8338, 3.7754, 7.6588, 8.8238, 9.6004, 11.5421, 38.7253]
print("(C) beta | K | L_0 | exp(gamma*beta) | floor(log_b(L_0))")
for i, beta in enumerate(betas):
    kk = K(beta)
    l0 = L0(beta)
    lc = math.exp(gamma * beta)
    fl = math.floor(math.log(l0, b) + 1e-12)
    dk = "MATCH" if abs(kk - expK[i]) <= 5e-5 * max(1.0, abs(expK[i])) else "DIFF"
    dl = "MATCH" if abs(l0 - expL[i]) <= 5e-5 * max(1.0, abs(expL[i])) else "DIFF"
    print("  beta=%.6f : K=%.15g | expected %.15g | %s" % (beta, kk, expK[i], dk))
    print("            L_0=%.15g | expected %.15g | %s" % (l0, expL[i], dl))
    print("            L_0(conservative)=%.15g ; floor(log_b(L_0))=%d" % (lc, fl))

# ------------------------------------------------------------------ (D)
guard()
expD = [0.285290, 0.542801, 1.057825, 2.299078]
for i, Lv in enumerate((2.0, 4.0, 16.0, 452.0)):
    v = beta_star + math.log(Lv) / gamma
    step("(D) beta_*(L=%g)" % Lv, v, expD[i], 5e-6)

# ------------------------------------------------------------------ (E)
guard()
b23 = 2.3
l23 = L0(b23)
x23 = xi(b23)
print("(E) beta=2.3 : L_0=%.15g ; xi=%.15g ; L_0/xi=%.15g" % (l23, x23, l23 / x23))
step("(E) L_0(2.3)", l23, 453.123148, 1e-7)
step("(E) xi(2.3)", x23, 325.534537, 1e-7)
step("(E) L_0/xi", l23 / x23, 1.391935713, 1e-8)

# ------------------------------------------------------------------ (F)
guard()
print("(F) floor(log(2,2)) = %d | 预期 = 1 | %s" % (math.floor(math.log(2.0, 2.0)), "MATCH" if math.floor(math.log(2.0, 2.0)) == 1 else "DIFF"))
print("(F) K(2.3) - 1 = %.15g | 预期 = 7.8238 | %s"
      % (K(2.3) - 1.0, "MATCH" if abs((K(2.3) - 1.0) - 7.8238) <= 5e-5 * 7.8238 else "DIFF"))
print("(F) ceil(L_0(2.3)) = %d | 预期 = 454 | %s"
      % (math.ceil(L0(2.3)), "MATCH" if math.ceil(L0(2.3)) == 454 else "DIFF"))

# ------------------------------------------------------------------ self-checks
print("\n=== self-checks ===")
print("gamma - 3*pi^2/11 = %.3e" % (gamma - 3.0 * math.pi ** 2 / 11.0))
print("max|LHS-RHS| (B) = %.3e" % mx)
print("L_0(beta_1) - 2 = %.3e" % (L0(beta_1) - 2.0))
print("TOOL-FAIL: 0")
print("elapsed = %.2f s" % (time.time() - t0))
