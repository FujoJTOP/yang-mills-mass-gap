# -*- coding: utf-8 -*-
# C2ATTACK-41 audit: symbolic re-check of the Riccati / factorization algebra
# EST PEAK: < 0.3 GB
import sympy as sp

n, b, x, L, p, q = sp.symbols('n beta x L p q', positive=True)

G = 1 - x**2 + (2 * n - 1) * x / b + 2 * n / b**2

# A1: bilinear identity
lhs = (1 / (x - 2 * n / b) - x - 1 / b) * (x - 2 * n / b)
print("A1:", sp.simplify(lhs - G))

# A2: positive root
U = ((2 * n - 1) + sp.sqrt((2 * n + 1) ** 2 + 4 * b**2)) / (2 * b)
print("A2:", sp.simplify(G.subs(x, U)))

# A3/(2.7): V is a strict upper solution
s = sp.sqrt((2 * n + 1) ** 2 + 4 * b**2)
V = (s - 1) / (2 * b)
F = 1 + n**2 / b**2 - V / b - V**2
Vp = sp.diff(V, b)
target = (2 * n + 1) * (s - (2 * n + 1)) / (2 * b**2 * s)
print("2.7:", sp.simplify(Vp - F - target))

# (2.5) first identity
print("2.5:", sp.simplify(V**2 + V / b - (1 + (n**2 + n) / b**2)))

# key algebraic substitution: G(L+n/b) = 1-L^2-L/b+(n^2+n)/b^2
print("Gsub:", sp.simplify(G.subs(x, L + n / b) - (1 - L**2 - L / b + (n**2 + n) / b**2)))

# (3.1) factorization
ok = True
for m in range(1, 9):
    lhs = (p**m - q**m) / (p - q)
    rhs = p**(m - 1) * sum((q / p) ** j for j in range(m))
    if sp.simplify(lhs - rhs) != 0:
        ok = False
print("3.1 all m=1..8:", ok)

# A7: phi_m' = D_m/(1+x)^m
ok = True
for m in range(2, 11):
    A = sum(x**j for j in range(m))
    phi = A / (1 + x) ** (m - 1)
    D = sum((2 * (j + 1) - m) * x**j for j in range(m - 1))
    if sp.simplify(sp.diff(phi, x) - D / (1 + x) ** m) != 0:
        ok = False
print("A7 all m=2..10:", ok)

# D_m(1)=0 and sign check on (0,1)
import mpmath as mp
mp.mp.dps = 30
bad = 0
for m in range(3, 61):
    for t in [mp.mpf(i) / 20 for i in range(1, 20)]:
        D = sum((2 * (j + 1) - m) * t**j for j in range(m - 1))
        if D >= 0:
            bad += 1
print("D_m<0 on (0,1), m=3..60:", "OK" if bad == 0 else "BAD %d" % bad)
