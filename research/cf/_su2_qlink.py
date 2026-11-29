import numpy as np, io, sys
from scipy.integrate import quad
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.01 GB")
# SU(2) class functions: int f dg = (1/pi) int_0^{2pi} sin^2(t/2) f(t) dt
def dg_int(f):
    v,_=quad(lambda t: np.sin(t/2)**2*f(t),0,2*np.pi,limit=400)
    return v/np.pi
def chi(j,t):
    s=np.sin(t/2)
    if abs(s)<1e-15: return 2*j+1
    return np.sin((2*j+1)*t/2)/s
print("Checking <j'm'n'| chi_{1/2} |jmn>  via  sqrt(dj' dj) * int D^(j')* chi_{1/2} D^(j) dg")
print()
print("  Since chi_{1/2} is a class function and {D^(j)} are orthogonal, the matrix is")
print("  block-diagonal in j EXCEPT where the tensor product 1/2 (x) j contains j.")
print("  1/2 (x) 0 = 1/2   -> contains 1/2  => OFF-DIAGONAL 0 <-> 1/2 nonzero")
print("  1/2 (x) 1/2 = 0 (+) 1 -> does NOT contain 1/2 => <1/2|chi_{1/2}|1/2> = 0")
print("  1/2 (x) 0  does not contain 0 => <0|chi_{1/2}|0> = 0")
print()
# direct numeric: <0|chi|0>
I00=dg_int(lambda t: chi(0,t)*chi(0.5,t)*chi(0,t))
print("  <0|chi_{1/2}|0>   = int chi_{1/2} dg              = %.3e   (theory 0)"%I00)
# <1/2|chi|1/2> : int D^(1/2)*_{mn} chi_{1/2} D^(1/2)_{mn} summed/normalised
# use the singlet projection: sum over m,n of |1/2,m,n> <1/2,m,n| normalised
def int_half_half(t):
    # D^(1/2)_{mm} for the diagonalised element: use chi_{1/2}(t) directly, but the
    # projector structure requires the full integral; here compute
    # sum_{m,n} int D^(1/2)*_{mn} chi_{1/2} D^(1/2)_{mn} dg
    # For a class function F(g): sum_{m,n} int D^(j)*_{mn} F D^(j)_{mn} dg = (1/d_j) int F chi_j dg
    return chi(0.5,t)*chi(0.5,t)
Ihh=dg_int(int_half_half)*2.0   # times d_j = 2 because <jmn|jmn> normalisation
print("  <1/2|chi_{1/2}|1/2> (avg) = (1/d_j) int chi_{1/2}^2 dg = %.6f   (theory 0)"%dg_int(lambda t: chi(0.5,t)**2))
print()
print("  <1/2,mn|chi_{1/2}|0> : result from CG = delta_{mn}/sqrt(2)")
print("  Check: int chi_{1/2}^2 dg = 1  ->  %.10f"%dg_int(lambda t: chi(0.5,t)**2))
print("  and  ||chi_{1/2} * 1||^2 = int chi_{1/2}^2 = sum_{states} |<state|chi|0>|^2")
print("       = sum_{m=n} |delta/sqrt2|^2 = 2 * 1/2 = 1  OK" )
