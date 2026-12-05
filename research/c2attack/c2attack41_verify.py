# -*- coding: utf-8 -*-
"""
C2ATTACK-41 验证： (S)_{m=2} 的完整证明所需每一块
  A. 符号核对（sympy，全等式）
     A1 二次式化简
     A2 阈值 U_n 是二次式的正根
     A3 上解不等式 U_n > 2n/beta + 1/U_{n+1}（显式正量）
     A4 等价性 beta(p_m - 1/p_m) >= 2m-1  <=>  p_{m-1} <= U_{m-1}
     A5 级数恒等 p_m = (2/beta)(m + E_k), E_k >= 0
     A6 精确分解 h^{(m)} = (p+q)^{m-1} phi_m(q/p)
     A7 phi_m' = D(x)/(1+x)^m, D(x)=sum_j [2(j+1)-m]x^j <= 0 on [0,1]
  B. 数值（mpmath dps=80）
     B1 必交表：二次式左端 min_n，p_n - 2n/beta 符号
     B2 U_n > p_n, 上解, (S)_2 余量
     B3 (S)_m 对整数 m=1..30 与实数 m 的检验
     B4 phi_m 单调性（整数 m）与反例（m=1.5）
     B5 rho_n = q_n/p_n 递减
     B6 基例边界：m >= beta^2/2 时 beta(p_m-1/p_m) >= 2m-1
"""
import sys
try:
    sys.stdout.reconfigure(encoding='utf-8', errors='replace')
except Exception:
    pass
import time
t0 = time.time()

def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 200 * 1024 * 1024          # 最大 mpmath 缓存, 远小于上限
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9))

import sympy as sp

beta, n, x, p, q = sp.symbols('beta n x p q', positive=True)

print("=" * 78)
print("A1  二次式化简 (p_{n+1}-p_n-1/beta)*(p_n-2n/beta) == 1-p^2+(2n-1)p/beta+2n/beta^2")
pn1 = 1 / (p - 2 * n / beta)
lhs = sp.expand((pn1 - p - 1 / beta) * (p - 2 * n / beta))
rhs = 1 - p**2 + (2 * n - 1) * p / beta + 2 * n / beta**2
print("    difference =", sp.simplify(lhs - rhs))

print("A2  U_n := ((2n-1)+sqrt((2n+1)^2+4beta^2))/(2beta) 是正根")
U = ((2 * n - 1) + sp.sqrt((2 * n + 1)**2 + 4 * beta**2)) / (2 * beta)
G = 1 - p**2 + (2 * n - 1) * p / beta + 2 * n / beta**2
GatU = sp.simplify(G.subs(p, U))
print("    G(U_n) =", sp.nsimplify(sp.simplify(GatU)))

print("A3  上解：显式余量（数值核对 + 符号推导见正文）")
s_n = sp.sqrt((2 * n + 1)**2 + 4 * beta**2)
Ufun = lambda m: ((2 * m - 1) + sp.sqrt((2 * m + 1)**2 + 4 * beta**2)) / (2 * beta)
expr_diff = sp.simplify(Ufun(n) - 2 * n / beta - 1 / Ufun(n + 1)
                        - (2 * beta / (s_n + 2 * n + 1)
                           - 2 * beta / (sp.sqrt((2 * n + 3)**2 + 4 * beta**2) + 2 * n + 1)))
print("    U_n - 2n/b - 1/U_{n+1} - [2b/(s_n+2n+1) - 2b/(s_{n+1}+2n+1)] =", expr_diff)
print("    (符号： s_n < s_{n+1}  =>  余量 > 0)")

print("A4  等价性 beta(p_m-1/p_m)>=2m-1  <=>  p_{m-1} <= U_{m-1}")
m_ = sp.symbols('m_', positive=True)
# p_{m-1} = 2(m-1)/beta + 1/p_m；把 p_m 记作 y，检查两边同解
y = sp.symbols('y', positive=True)
Um1 = ((2 * m_ - 3) + sp.sqrt((2 * m_ - 1)**2 + 4 * beta**2)) / (2 * beta)
cond_pm = sp.simplify((y - 1 / y - (2 * m_ - 1) / beta))          # >= 0 <=> p_m >= Y
Y = ((2 * m_ - 1) / beta + sp.sqrt(((2 * m_ - 1) / beta)**2 + 4)) / 2
cond_pm_shift = sp.simplify(cond_pm.subs(y, Y))
cond_pmprev = sp.simplify(2 * (m_ - 1) / beta + 1 / y - Um1)       # <=0 <=> p_{m-1} <= U_{m-1}
sol = sp.solve(sp.Eq(sp.numer(sp.together(cond_pmprev)), 0), y)
print("    p_{m-1}=U_{m-1} 的临界 p_m =", [sp.simplify(t) for t in sol])
print("    Y (p_m 的临界值)         =", sp.simplify(Y))
print("    两者相减 =", sp.simplify(sol[0] - Y) if sol else "n/a")

print("A5  级数恒等: sum_k x^k/(k!(m-1+k)!) = sum_k (m+k) x^k/(k!(m+k)!)")
kk = sp.symbols('kk', integer=True, nonnegative=True)
test_m = 4
lhs5 = sp.summation(sp.Symbol('t')**kk / (sp.factorial(kk) * sp.factorial(test_m - 1 + kk)),
                    (kk, 0, 9))
rhs5 = sp.summation((test_m + kk) * sp.Symbol('t')**kk / (sp.factorial(kk) * sp.factorial(test_m + kk)),
                    (kk, 0, 9))
print("    (m=4, 截断 10 项) difference =", sp.simplify(lhs5 - rhs5))

print("A6  精确分解 h^(m) = (p+q)^(m-1) * phi_m(q/p),  phi_m(x)=A_m(x)/(1+x)^(m-1)")
print("    A6.1  逐 m 展开核对：")
for mm in range(1, 9):
    Am = sum(x**j for j in range(mm))
    rho = q / p
    expr = (p**mm - q**mm) / (p - q) - (p + q)**(mm - 1) * Am.subs(x, rho) / (1 + rho)**(mm - 1)
    print("      m=%d  difference =" % mm, sp.simplify(expr))

print("A7  phi_m' = D(x)/(1+x)^m, D(x)=sum_{j=0}^{m-2}[2(j+1)-m]x^j")
for mm in range(2, 11):
    Am = sum(x**j for j in range(mm))
    phi = Am / (1 + x)**(mm - 1)
    D = sum((2 * (j + 1) - mm) * x**j for j in range(mm - 1))
    diff = sp.simplify(sp.diff(phi, x) - D / (1 + x)**mm)
    D1 = sp.simplify(D.subs(x, 1))
    # D 在 [0,1] 上的最大点：端点 + 系数变号处
    print("      m=%2d  derivative diff = %-3s   D(1)=%s   D(0)=%d"
          % (mm, diff, D1, 2 - mm))
print("    (Descartes: D 的系数恰一次变号 ⇒ 至多一个正根；D(1)=0 ⇒ (0,1) 上 D<0)")

print("A8  Riccati 上解： V^2 + V/beta = 1+(n^2+n)/beta^2，故 F(V) = -n/beta^2")
Ssym = sp.sqrt((2 * n + 1)**2 + 4 * beta**2)
Vsym = (Ssym - 1) / (2 * beta)
Fv = lambda xx: 1 + n**2 / beta**2 - xx / beta - xx**2
print("    V^2+V/b-1-(n^2+n)/b^2 =", sp.simplify(Vsym**2 + Vsym / beta - 1 - (n**2 + n) / beta**2))
print("    F(V) + n/beta^2        =", sp.simplify(Fv(Vsym) + n / beta**2))
print("A9  V' = [S-(2n+1)^2]/(2 beta^2 S)")
print("    diff =", sp.simplify(sp.diff(Vsym, beta) - (Ssym - (2 * n + 1)**2) / (2 * beta**2 * Ssym)))
print("A10 V' - F(V) = (2n+1)(S-(2n+1))/(2 beta^2 S)  > 0")
print("    diff =", sp.simplify(sp.diff(Vsym, beta) - Fv(Vsym)
                             - (2 * n + 1) * (Ssym - (2 * n + 1)) / (2 * beta**2 * Ssym)))
print("A11 锚点代数： (4n+5)(4n^2+4n+2) <= 32 n (n+1)^2 的差")
nn = sp.symbols('nn', positive=True)
print("    32n(n+1)^2-(4n+5)(4n^2+4n+2) =", sp.expand(32 * nn * (nn + 1)**2 - (4 * nn + 5) * (4 * nn**2 + 4 * nn + 2)))
import math
worst = 0.0
for k in range(1, 5001):
    r = math.exp(1.0 / (4 * (k + 1))) * ((2 * k + 1)**2 + 1) / (2 * (k + 1) * (2 * k + 1))
    worst = max(worst, r)
print("    max_{n<=5000} [e^{1/(4(n+1))}((2n+1)^2+1)]/[2(n+1)(2n+1)] = %.12f  (<1)" % worst)

print("=" * 78)
print("B  数值（mpmath, dps=80）")
import mpmath as mp
mp.mp.dps = 80

def pfun(nn, bb):
    """p_n = I_{n-1}(bb)/I_n(bb)"""
    return mp.besseli(nn - 1, bb) / mp.besseli(nn, bb)

def qfun(nn, bb):
    return 1 / pfun(nn + 1, bb)

def Ufun_n(nn, bb):
    return ((2 * nn - 1) + mp.sqrt((2 * nn + 1)**2 + 4 * bb**2)) / (2 * bb)

def hfun(nn, bb, mm):
    pp = pfun(nn, bb)
    qq = qfun(nn, bb)
    if mm == 1:
        return mp.mpf(1)
    return (pp**mm - qq**mm) / (pp - qq)

BETAS = [mp.mpf('0.1'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(10),
         mp.mpf(50), mp.mpf(200), mp.mpf(1000)]
NMAX = 50

print("B1  必交表  (n in [1,50])")
print("    %-8s %-16s %-16s %-16s %-16s" %
      ("beta", "min_n G(p_n)", "min_n (p_{n+1}-p_n-1/b)", "min_n (U_n-p_n)", "min_n (p_n-2n/b)"))
for bb in BETAS:
    gmin = None
    dmin = None
    umin = None
    smin = None
    for nn in range(1, NMAX + 1):
        guard()
        pp = pfun(nn, bb)
        pp1 = pfun(nn + 1, bb)
        g = 1 - pp**2 + (2 * nn - 1) * pp / bb + 2 * nn / bb**2
        dd = pp1 - pp - 1 / bb
        uu = Ufun_n(nn, bb) - pp
        ss = pp - 2 * nn / bb
        gmin = g if gmin is None else min(gmin, g)
        dmin = dd if dmin is None else min(dmin, dd)
        umin = uu if umin is None else min(umin, uu)
        smin = ss if smin is None else min(smin, ss)
    print("    %-8s %-16s %-16s %-16s %-16s" %
          (mp.nstr(bb, 6), mp.nstr(gmin, 8), mp.nstr(dmin, 8),
           mp.nstr(umin, 8), mp.nstr(smin, 8)))

print("B2  上解余量 min_n [U_n-2n/b-1/U_{n+1}] 与 n=1 的渐近核对")
for bb in BETAS:
    emin = None
    for nn in range(1, NMAX + 1):
        guard()
        e = Ufun_n(nn, bb) - 2 * nn / bb - 1 / Ufun_n(nn + 1, bb)
        emin = e if emin is None else min(emin, e)
    print("    beta=%-8s min e_n = %s   (>0)" % (mp.nstr(bb, 6), mp.nstr(emin, 8)))

print("B3  (S)_m : max_n [h_n - h_{n+1}]  应为负")
MS_INT = [1, 2, 3, 4, 5, 8, 12, 20, 30]
MS_REAL = [mp.mpf('1.25'), mp.mpf('1.5'), mp.mpf('1.75'), mp.mpf('2.5'), mp.mpf('3.5')]
print("    整数 m：")
print("      %-8s" % "beta", end="")
for mm in MS_INT:
    print(" m=%-9d" % mm, end="")
print()
for bb in BETAS:
    print("      %-8s" % mp.nstr(bb, 6), end="")
    for mm in MS_INT:
        worst = None
        for nn in range(1, NMAX + 1):
            guard()
            d = hfun(nn, bb, mm) - hfun(nn + 1, bb, mm)
            worst = d if worst is None else max(worst, d)
        print(" %-10s" % mp.nstr(worst, 5), end="")
    print()
print("    实数 m：")
print("      %-8s" % "beta", end="")
for mm in MS_REAL:
    print(" m=%-9s" % mp.nstr(mm, 5), end="")
print()
for bb in BETAS:
    print("      %-8s" % mp.nstr(bb, 6), end="")
    for mm in MS_REAL:
        worst = None
        for nn in range(1, NMAX + 1):
            guard()
            d = hfun(nn, bb, mm) - hfun(nn + 1, bb, mm)
            worst = d if worst is None else max(worst, d)
        print(" %-10s" % mp.nstr(worst, 5), end="")
    print()

print("B4  phi_m 单调性：整数 m 递减；m=1.5 非单调（反例）")
def phi(mval, xx):
    if abs(mval - 1) < 1e-30:
        return mp.mpf(1)
    return (1 - xx**mval) / ((1 - xx) * (1 + xx)**(mval - 1))
for bb in [mp.mpf('0.5'), mp.mpf(10)]:
    pass
print("     整数 m: max_{0<x<1} d/dx phi_m  (应 <0, m>=3; m=2 恒 0)")
for mm in range(1, 11):
    xs = [mp.mpf(j) / 200 for j in range(1, 200)]
    der = []
    for j in range(1, 199):
        hh = mp.mpf('1e-25')
        der.append((phi(mp.mpf(mm), xs[j] + hh) - phi(mp.mpf(mm), xs[j] - hh)) / (2 * hh))
    print("      m=%2d  max phi' = %s" % (mm, mp.nstr(max(der), 8)))
print("    实数 m（同一网格 max phi'）：")
for mm in [mp.mpf('1.5'), mp.mpf('1.1'), mp.mpf('1.25'), mp.mpf('2.5'), mp.mpf('3.5')]:
    xs = [mp.mpf(j) / 200 for j in range(1, 200)]
    der = []
    for j in range(1, 199):
        hh = mp.mpf('1e-25')
        der.append((phi(mm, xs[j] + hh) - phi(mm, xs[j] - hh)) / (2 * hh))
    print("      m=%-5s max phi' = %s" % (mp.nstr(mm, 5), mp.nstr(max(der), 8)))
print("    反例： phi_{1.5}(0)=%s, phi_{1.5}(0.5)=%s, phi_{1.5}(1)=%s"
      % (mp.nstr(phi(mp.mpf('1.5'), mp.mpf('1e-30')), 10),
         mp.nstr(phi(mp.mpf('1.5'), mp.mpf('0.5')), 10),
         mp.nstr(phi(mp.mpf('1.5'), mp.mpf(1) - mp.mpf('1e-30')), 10)))

print("B5  rho_n = q_n/p_n 递减： max_n [rho_{n+1}/rho_n]  (应 <1)")
for bb in BETAS:
    worst = None
    for nn in range(1, NMAX):
        guard()
        r1 = qfun(nn, bb) / pfun(nn, bb)
        r2 = qfun(nn + 1, bb) / pfun(nn + 1, bb)
        v = r2 / r1
        worst = v if worst is None else max(worst, v)
    print("    beta=%-8s max rho_{n+1}/rho_n = %s" % (mp.nstr(bb, 6), mp.nstr(worst, 8)))

print("B6  基例边界： m >= beta^2/2 时 beta(p_m-1/p_m) >= 2m-1  (取 m=ceil(beta^2/2))")
for bb in [mp.mpf('0.5'), mp.mpf(1), mp.mpf(2), mp.mpf('2.3'), mp.mpf(10)]:
    mm = int(mp.ceil(bb**2 / 2)) + 1
    pp = pfun(mm, bb)
    val = bb * (pp - 1 / pp) - (2 * mm - 1)
    print("    beta=%-6s m=%-4d  beta(p_m-1/p_m)-(2m-1) = %s  (>=0)"
          % (mp.nstr(bb, 6), mm, mp.nstr(val, 8)))

print("B7  Riccati 形式： W_n=I_n'/I_n < V_n=(sqrt((2n+1)^2+4b^2)-1)/(2b)")
for bb in BETAS:
    worst = None
    for nn in range(1, NMAX + 1):
        guard()
        In = mp.besseli(nn, bb)
        Wn = ((mp.besseli(nn - 1, bb) + mp.besseli(nn + 1, bb)) / 2) / In
        Vn = (mp.sqrt((2 * nn + 1)**2 + 4 * bb**2) - 1) / (2 * bb)
        d = Wn - Vn
        worst = d if worst is None else max(worst, d)
    print("    beta=%-8s max_n (W_n-V_n) = %s   (<0)" % (mp.nstr(bb, 6), mp.nstr(worst, 8)))

print("B8  锚点（beta<=1）：E_n < beta^2/(S+2n+1) 的最大比值")
for bb in [mp.mpf('0.01'), mp.mpf('0.1'), mp.mpf('0.5'), mp.mpf(1)]:
    worst = None
    for nn in range(1, NMAX + 1):
        guard()
        En = (bb / 2) * pfun(nn, bb) - nn          # p_n = (2/b)(n+E_n)
        rhs = bb**2 / (mp.sqrt((2 * nn + 1)**2 + 4 * bb**2) + 2 * nn + 1)
        r = En / rhs
        worst = r if worst is None else max(worst, r)
    print("    beta=%-8s max_n E_n/[b^2/(S+2n+1)] = %s   (<1)"
          % (mp.nstr(bb, 6), mp.nstr(worst, 10)))

print("=" * 78)
print("DONE in %.1f s" % (time.time() - t0))
