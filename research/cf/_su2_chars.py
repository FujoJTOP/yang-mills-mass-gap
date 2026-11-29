import numpy as np, io, sys
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3 ; target 3+1D ; this is a 1-link algebraic check, dimension-free")
print("  SU(2) Wilson character coefficients c_j(beta) = 2(2j+1)/beta * I_{2j+1}(beta)")
print("  question: do they alternate sign for beta > 1/48 ?")
print("")
print("%-8s %-14s %-14s %-14s %-14s" % ("beta","c_0 (j=0)","c_1 (j=1)","c_2 (j=2)","c_3 (j=3)"))
for beta in (0.0208, 0.1, 1.0, 2.5, 5.0, 10.0, 20.0):
    vals=[2*(2*j+1)/beta*iv(2*j+1,beta) for j in range(4)]
    print("%-8.4f %-14.6e %-14.6e %-14.6e %-14.6e" % (beta,*vals))
print("")
print("  => all POSITIVE for all beta>0 (I_nu(x)>0 for x>0). NO sign alternation for SU(2).")
print("  => the 'sign problem' quoted in the repo is for SU(3) (Weyl formula), not pure SU(2).")
print("  => the beta<1/48 wall is the CONVERGENCE radius of the cluster expansion, not a sign issue.")
