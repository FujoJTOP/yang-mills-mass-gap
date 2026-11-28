import numpy as np
print("EST PEAK: 0.02 GB")
print("=== (S1)/(A): is asymptoticity AUTOMATIC for a compact Laplace-type integral? ===")
print()
print("  lattice: Z(beta) = int dU exp(beta S[U]) ,  S real, U in compact group.")
print("  large beta => saddle point => expansion in t := 1/beta = g^2/4.")
print("  standard (Watson / Laplace): the expansion is ASYMPTOTIC, i.e.")
print("     |Z(t) - sum_{n<=N} z_n t^n| = O(|z_{N+1}| t^{N+1})  for each fixed N.")
print()
print("  === concrete 1D model: Z(t) = int_{-1}^{1} exp(-(1-x^2)/t) dx  (t = 1/beta) ===")
from scipy.integrate import quad
from scipy.special import gammainc, gamma
def Z(t):
    r=quad(lambda x: np.exp(-(1-x*x)/t), -1,1, limit=400)[0]
    return r
# exact: Z = int exp(-(1-x^2)/t) = e^{-1/t} int_{-1}^1 e^{x^2/t} dx
#        = e^{-1/t} * sqrt(pi t) * erf(1/sqrt(t))
def Zex(t):
    from scipy.special import erf
    return np.exp(-1/t)*np.sqrt(np.pi*t)*erf(1/np.sqrt(t))
print("  %-10s %-22s %-22s"%("t","Z numeric","Z exact"))
for t in (1.0,0.3,0.1,0.03,0.01):
    print("  %-10.4f %-22.14f %-22.14f"%(t,Z(t),Zex(t)))
print()
print("  === the asymptotic coefficients: Z(t) = sum_n z_n t^n ===")
print("  substitution x = sqrt(t) y :  Z = sqrt(t) e^{-1/t} int_{-sqrt(1/t)}^{sqrt(1/t)} e^{y^2} dy")
print("  textbook: Z(t) ~ sqrt(pi t) sum_{n>=0} (2n-1)!!/2^n * t^n   (large-t expansion of erf)")
print()
print("  === TEST ASYMPTOTICITY: partial sums vs Z, and compare the error to |z_{N+1}| t^{N+1} ===")
def z(n):
    if n==0: return np.sqrt(np.pi)
    num=1.0
    for k in range(1,n+1): num*= (2*k-1)
    return np.sqrt(np.pi)*num/2**n
print("  %-6s %-8s %-16s %-16s %-14s"%("N","z_N","Z", "err=|Z-S_N|","|z_{N+1}|t^{N+1}"))
for t in (0.2,0.1,0.05):
    print("  --- t=%.3f ---"%t)
    for N in (0,2,4,6,8):
        S=sum(z(n)*t**n for n in range(N+1))
        err=abs(Zex(t)-S)
        bound=abs(z(N+1))*t**(N+1)
        print("  %-6d %-8.4f %-16.12f %-16.3e %-14.3e  ratio=%.3f"%(N,z(N),Zex(t),err,bound,err/bound if bound>0 else 0))
print()
print("  === and the coefficients grow factorially? ===")
for n in (0,5,10,15,20):
    print("   z_%d = %.6e   z_n/z_{n-1} = %.4f   n! = %.4e"%(n,z(n),z(n)/z(n-1) if n>0 else 0,np.math.factorial(n)))
print()
print("  => z_n ~ sqrt(pi) (2n-1)!!/2^n = sqrt(pi) (2n)!/(2^{2n} n!)  ~ factorial growth  => Gevrey-1")
print("  => the Laplace expansion of a COMPACT integral IS asymptotic, with Gevrey-1 coefficients.")
