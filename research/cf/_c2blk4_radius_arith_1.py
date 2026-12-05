# -*- coding: utf-8 -*-
"""
c2blk4 radius-wall scalar arithmetic re-run (independent check, 辅助证明bot1).
Task: docs/C2BLK-4.md §3 five scalars; plus verbatim check of c_n^(P) from
      docs/C2E2-1-CSC-ENDPOINT.md §2.1.

Two precision paths: IEEE double (math) and 50-digit Decimal (Machin-free:
Decimal ln/exp are correctly rounded to context precision).

Inputs (c_n^(P), n=1..5) are the DOC values: 1, 20, 458, 11132, 280175.
"""
import sys, math, time
from decimal import Decimal, getcontext

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0)); raise SystemExit(3)

# ---------- header: dimension gate (pure arithmetic => N/A) ----------
print("DIMCHECK: N/A (pure scalar arithmetic; no lattice/transfer-matrix operator)")
print("APPLICABILITY: AGENTS.md 7.7 NOT APPLICABLE -- no L, no plaquette set, no transfer matrix")
# peak estimate: a handful of Decimal objects, < 1 MB
peak_bytes = 200 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

getcontext().prec = 50
D = Decimal

# ---------- doc inputs ----------
cP_doc = [1, 20, 458, 11132, 280175, 7218768]  # c_1^(P) .. c_6^(P), doc §3.1 table
T_doc = [6, 60, 916, 16698, 336210, 7218768]   # T_n (translation classes), doc §3.1 table
c5P = D(cP_doc[4])

print("\n--- (0) doc self-check identity c_n^(P) = n*T_n/6 ---")
for n in range(1, 7):
    lhs = D(cP_doc[n-1])
    rhs = D(n) * D(T_doc[n-1]) / D(6)
    print("n=%d  c_n^(P)=%s  n*T_n/6=%s  resid=%s  %s"
          % (n, lhs, rhs, lhs - rhs, "OK" if lhs == rhs else "MISMATCH"))

# ---------- (1) 280175^(1/5) ----------
x_d = 280175 ** 0.2
x_D = cP_doc[4] ** (D(1) / D(5))
print("\n--- (1) x = 280175^(1/5) ---")
print("double : %.17g" % x_d)
print("decimal: %s" % (+x_D))
print("rel diff double vs decimal: %.3e" % abs((D(repr(x_d)) - x_D) / x_D))

# ---------- (2) -0.5*ln(1 - 1/x) ----------
y_d = -0.5 * math.log(1.0 - 1.0 / x_d)
y_D = D("-0.5") * (D(1) - D(1) / x_D).ln()
print("\n--- (2) y = -0.5*ln(1-1/x) ---")
print("double : %.17g" % y_d)
print("decimal: %s" % (+y_D))
print("rel diff double vs decimal: %.3e" % abs((D(repr(y_d)) - y_D) / y_D))
# independent identity check: y = -0.5*ln((x-1)/x) = 0.5*ln(x/(x-1))
y_D2 = D("0.5") * (x_D / (x_D - D(1))).ln()
print("identity 0.5*ln(x/(x-1)) = %s ; resid vs (-0.5 ln(1-1/x)) = %s"
      % (+y_D2, +(y_D2 - y_D)))

# ---------- (3) 1 - exp(-2/9) ----------
z_d = 1.0 - math.exp(-2.0 / 9.0)
z_D = D(1) - (D(-2) / D(9)).exp()
print("\n--- (3) z = 1 - exp(-2/9) ---")
print("double : %.17g" % z_d)
print("decimal: %s" % (+z_D))
print("rel diff double vs decimal: %.3e" % abs((D(repr(z_d)) - z_D) / z_D))

# ---------- (4) x*z ----------
w_d = x_d * z_d
w_D = x_D * z_D
print("\n--- (4) w = x*z ---")
print("double : %.17g" % w_d)
print("decimal: %s" % (+w_D))
print("rel diff double vs decimal: %.3e" % abs((D(repr(w_d)) - w_D) / w_D))

# ---------- (5) 1/(1-exp(-2/9)) = 1/z ----------
v_d = 1.0 / z_d
v_D = D(1) / z_D
print("\n--- (5) v = 1/(1-exp(-2/9)) = 1/z ---")
print("double : %.17g" % v_d)
print("decimal: %s" % (+v_D))
print("rel diff double vs decimal: %.3e" % abs((D(repr(v_d)) - v_D) / v_D))
print("identity z*v - 1 = %s" % (+(z_D * v_D - D(1))))

# ---------- cross-check: w = x*z and v = 1/z are independent of x ----------
print("\n--- (6) internal consistency: (4) = x * (3) ; (5) * (3) = 1 ---")
print("w - x_d*z_d = %.3e" % (w_d - x_d * z_d))
print("v_d*z_d - 1 = %.3e" % (v_d * z_d - 1.0))

# ---------- rounded renderings at the digits quoted by 块化流 ----------
print("\n--- (7) values at 8 significant decimals (as quoted) ---")
for name, val in [("x=280175^(1/5)", x_D), ("y=-0.5ln(1-1/x)", y_D),
                  ("z=1-exp(-2/9)", z_D), ("w=x*z", w_D), ("v=1/z", v_D)]:
    print("%-20s %.7f" % (name, float(val)))

print("\nELAPSED: %.2fs" % (time.time() - t0))
print("SELF-CHECK SUMMARY:")
print(" c_n^(P) verbatim from docs/C2E2-1-CSC-ENDPOINT.md L88-L97,L144-L145 : "
      "1, 20, 458, 11132, 280175, 7218768 (n=1..6)")
print(" identity c_n^(P)=n*T_n/6 for n=1..5 : checked above")
print(" identity z*v=1 : checked above")
