# C2ATTACK-45 / step 1
# Exact constants for the plaquette-coefficient functional pi, and the witness that
# pi is NOT order preserving (so no Jensen/Pythagorean/FKG argument can give the
# sign of u_k).
#
#   pi := "coefficient of |X|=1, j=1/2", normalised by pi(S_W) = 1.
#   With q_P = (1/2) Re tr U_P, S_W = sum_P (1 - q_P), so for a single-plaquette
#   density f(q):   pi(f) = -(coefficient of q in the character expansion of f).
#
# Claims verified here:
#   (C1)  int dU |chi_{1/2}(U)| = 8/(3 pi)          (chi_{1/2} = tr U = 2q)
#   (C1b) int dU |chi_{1/2}(U)|^2 = 1               (orthonormality)
#   (C2)  |pi(F)| <= (16/(3 pi)) * || f ||_inf      (single-plaquette density f)
#   (C3)  pi((1+q)^3) = -7/2     while (1+q)^3 >= 0 on q in [-1,1]
#   (C4)  pi((1-q)^3) = +7/2     while (1-q)^3 >= 0 on q in [-1,1]
#   (C5)  pi(1-q^2)   = 0        while 1-q^2 > 0 on (-1,1)
#   => pi is neither >=0 nor <=0 on the cone of nonnegative functions, and its
#      kernel meets the interior of that cone.  (This is "pi not order preserving".)
#
import time
t0 = time.time()
print("EST PEAK: 0.00 GB")
import sympy as sp

def guard():
    if time.time() - t0 > 190:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

th = sp.symbols('theta', positive=True)
q = sp.cos(th)
dU = (2 / sp.pi) * sp.sin(th) ** 2          # SU(2) Haar in the class angle, total mass 1

# ---------------------------------------------------------------- (C0)
print("C0 : exact representation  pi(F) = -(4/N_p) sum_P int F q_P dU")
for name, f in [("1-q", 1 - q), ("(1+q)^3", (1 + q) ** 3),
                ("(1-q)^3", (1 - q) ** 3), ("1-q^2", 1 - q ** 2)]:
    val = sp.integrate(sp.expand(f * q) * dU, (th, 0, sp.pi))
    print("     f=%-9s : int f q dU = %-8s -> pi(f) = %s"
          % (name, sp.nsimplify(val), sp.nsimplify(-4 * val)))
tv = sp.integrate(sp.Abs(q) * dU, (th, 0, sp.pi))
print("     int |q| dU =", tv, " ; total variation of pi = 4*int|q|dU = 16/(3pi) =",
      sp.N(16 / (3 * sp.pi), 20))
guard()

# ---------------------------------------------------------------- (C1),(C1b)
I1 = sp.simplify(sp.integrate(sp.Abs(2 * q) * dU, (th, 0, sp.pi)))
print("C1 : int |chi_1/2| dU =", I1, " = ", sp.N(I1, 30))
print("     8/(3pi)            =", sp.N(8 / (3 * sp.pi), 30),
      "   residual =", sp.N(I1 - 8 / (3 * sp.pi), 30))
print("C1b: int |chi_1/2|^2 dU =",
      sp.N(sp.integrate((2 * q) ** 2 * dU, (th, 0, sp.pi)), 30), "(should be 1)")
guard()

# ---------------------------------------------------------------- (C3)-(C5)
def char_expansion(f_poly, nmax=6):
    """coefficients a_n with f = sum_n a_n chi_n, chi_n = U_n(q) = sin((n+1)th)/sin(th)."""
    syms = [sp.Symbol('a%d' % n) for n in range(nmax)]
    expr = sp.expand(f_poly - sum(syms[n] * sp.expand(sp.chebyshevu(n, q))
                                  for n in range(nmax)))
    coeffs = sp.Poly(expr, q).coeffs()
    A, b = sp.linear_eq_to_matrix(coeffs, syms)
    return [sp.nsimplify(sp.simplify(s)) for s in A.LUsolve(b)]

grid = [sp.Rational(-100 + 2 * k, 100) for k in range(101)]
for name, pol in [("C3", (1 + q) ** 3), ("C4", (1 - q) ** 3), ("C5", 1 - q ** 2)]:
    f = sp.expand(pol)
    a = char_expansion(f, 6)
    cq = sp.simplify(2 * a[1])            # chi_1 = 2q, so coeff of q = 2*a_1
    pi_val = sp.simplify(-cq)
    fvals = [sp.N(f.subs(q, x), 25) for x in grid]
    print("%s: f = %s" % (name, f))
    print("    Chebyshev coeffs a_n =", a)
    print("    coeff of q = %s ;  pi(f) = %s = %s" % (cq, pi_val, sp.N(pi_val, 25)))
    print("    min over q in [-1,1] (201-pt grid) =", min(fvals),
          " ; f(-1) =", sp.N(f.subs(q, -1), 20), " ; f(1) =", sp.N(f.subs(q, 1), 20))
    guard()

# ---------------------------------------------------------------- (C2)
print("C2 : sup-norm of pi on a single-plaquette density")
print("     |c_q| <= 2 * ||f||_inf * int|chi_1/2| = 2 * 8/(3pi) * ||f||_inf")
print("     16/(3pi) =", sp.N(16 / (3 * sp.pi), 30))
print("     C3 check: |pi| = 7/2 =", sp.N(sp.Rational(7, 2), 20),
      " <= 16/(3pi)*8 =", sp.N(16 / (3 * sp.pi) * 8, 20))
print("     C1 check: pi(1-q) = 1, ||1-q||_inf = 2, bound =",
      sp.N(16 / (3 * sp.pi) * 2, 20), ">= 1  OK")

print()
print("VERDICT: 'f >= 0 => pi(f) >= 0' is FALSE (C3); 'f >= 0 => pi(f) <= 0' is FALSE (C4);")
print("         pi(f) = 0 on a strictly positive f is possible (C5).")
print("         => any positivity input of the form 'pi is order preserving' is dead.  [T]")
print()
print("elapsed %.1fs" % (time.time() - t0))
