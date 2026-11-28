import numpy as np
from scipy.special import ive
print("EST PEAK: 0.01 GB")
print("=== independent verification of: sum_j (2j+1)(2 I_{2j+1}(bt)/bt) chi_j(g) = exp(bt tr(g)/2) ===")
print("    SU(2): j=0,1/2,1,3/2,... ; chi_j(theta)=sin((2j+1)theta)/sin(theta) ; tr(g)/2=cos(theta)")
print()
def chi(j,theta):
    n=2*j+1
    if abs(np.sin(theta))<1e-14: return n
    return np.sin(n*theta)/np.sin(theta)
def lhs(bt,theta,JMAX=400):
    s=0.0
    for k in range(JMAX):
        j=k/2.0
        n=2*j+1  # n=1,2,3,...
        coef=(2*j+1)*2.0*ive(n,bt)/bt
        s+=coef*chi(j,theta)
        if k>50 and abs(coef*chi(j,theta))<1e-18: break
    return s
def rhs(bt,theta): return np.exp(bt*np.cos(theta))
print("%-8s %-10s %-20s %-20s %-12s"%("beta_t","theta","LHS","RHS","reldiff"))
for bt in (0.5,1.0,2.0,5.0):
    for th in (0.3,1.0,2.0,np.pi-0.1,np.pi):
        L=lhs(bt,th); R=rhs(bt,th)
        print("%-8.2f %-10.4f %-20.12e %-20.12e %-12.3e"%(bt,th,L,R,abs(L-R)/max(abs(R),1e-300)))
    print()
print("=== also: is the kernel K1(g,g') = exp(bt tr(g^-1 g')/2) strictly positive? ===")
print("    tr(U)/2 = cos(theta) in [-1,1]  =>  K1 in [exp(-bt), exp(bt)] : strictly positive, bounded below by exp(-bt)")
for bt in (0.5,2.0,5.0):
    print("  beta_t=%.1f : K1 ranges over [%.6e, %.6e] (both > 0)"%(bt,np.exp(-bt),np.exp(bt)))
print()
print("=== Hilbert projective diameter of K1 ===")
for bt in (0.5,2.0,5.0):
    D=2*bt
    print("  beta_t=%.1f : Delta=log(max/min)=2*beta_t=%.4f  => kappa=tanh(Delta/4)=tanh(beta_t/2)=%.6f"%(bt,D,np.tanh(bt/2)))
