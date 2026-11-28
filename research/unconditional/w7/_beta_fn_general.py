from fractions import Fraction as F
import numpy as np
print("EST PEAK: 0.01 GB")
# Standard 2-loop coefficients for a simple gauge group (C_A = h^vee):
#   b0 = 11 C_A / (3 (4pi)^2)
#   b1 = 34 C_A^2 / (3 (4pi)^4)
# => b1/(2 b0^2) = ?
print("=== b1/(2 b0^2) as an exact rational, for several C_A ===")
for CA in (2,3,4,5,6,7,9,12,18,30):
    b0 = F(11*CA, 3)           # up to (4pi)^2 factor
    b1 = F(34*CA*CA, 3)        # up to (4pi)^4 factor
    ratio = b1/(2*b0*b0)
    print("  C_A=h^vee=%-3d : b1/(2 b0^2) = %-8s = %.12f"%(CA, str(ratio), float(ratio)))
print()
print("=== symbolic check: b1/(2 b0^2) = (34 C_A^2/3) / (2 * 121 C_A^2/9) = 34*9/(3*2*121) = %s ==="%(F(34*9,3*2*121)))
print("  float = %.12f   (my earlier ROUND311/326 value was 0.4214876033)"%float(F(34*9,3*2*121)))
print()
print("=== => ???? -b1/(2b0^2) ? G ???????? 1/(8b0) ? G ? ===")
groups=[("SU(2)=A1",2),("SU(3)=A2",3),("Sp(4)=C2",3),("Sp(6)=C3",4),("SO(7)=B3",5),
        ("SO(8)=D4",6),("G2",4),("F4",9),("E6",12),("E7",18),("E8",30)]
print()
print("%-12s %6s %-16s %-16s"%("group","h_vee","1/(8b0)=6pi^2/(11h)","a(beta) power"))
for (nm,hv) in groups:
    c=F(6,11*hv)  # times pi^2
    print("%-12s %6d %-16.10f %-16s"%(nm,hv,6*np.pi**2/(11*hv),"-51/121 = -0.4214876 (same for all)"))
print()
print("=== a(beta) ????? [T] ===")
print("  a(beta) ~ Lambda^{-1} exp(-(6 pi^2/(11 h^vee)) beta) * beta^{-51/121}")
print("  ? a ~ C_G * exp(-beta/(8 b0)) * beta^{-b1/(2 b0^2)}??? b1/(2b0^2)=51/121 ????")
