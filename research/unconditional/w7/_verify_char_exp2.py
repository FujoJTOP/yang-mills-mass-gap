import numpy as np
from scipy.special import ive
print("EST PEAK: 0.01 GB")
print("=== CORRECTED identity: sum_j (2j+1)(2 I_{2j+1}(bt)/bt) chi_j(g) = exp(bt (tr(g)/2 - 1)) ===")
print("    SU(2): j=0,1/2,1,...; n=2j+1; chi_j(theta)=sin(n theta)/sin(theta)  (limit at theta=pi: n(-1)^(n-1))")
print()
def chi(n,theta):
    num=np.sin(n*theta); den=np.sin(theta)
    if abs(den)<1e-12:
        # limit at theta -> pi: n*(-1)^(n-1)
        return n*((-1.0)**(n-1))
    return num/den
def lhs(bt,theta,JMAX=600):
    s=0.0
    for k in range(JMAX):
        n=k+1
        coef=n*2.0*ive(n,bt)/bt
        term=coef*chi(n,theta)
        s+=term
        if k>60 and abs(term)<1e-20*max(abs(s),1e-300): break
    return s
def rhs(bt,theta): return np.exp(bt*(np.cos(theta)-1.0))
print("%-8s %-10s %-20s %-20s %-12s"%("beta_t","theta","LHS","RHS","reldiff"))
worst=0.0
for bt in (0.5,1.0,2.0,5.0,10.0):
    for th in (0.3,1.0,2.0,np.pi-0.1,np.pi):
        L=lhs(bt,th); R=rhs(bt,th)
        rd=abs(L-R)/max(abs(R),1e-300); worst=max(worst,rd)
        print("%-8.2f %-10.4f %-20.12e %-20.12e %-12.3e"%(bt,th,L,R,rd))
    print()
print("  worst relative diff over all tests: %.3e"%worst)
print()
print("=== CONCLUSION: the identity holds with the (tr/2 - 1) normalization;")
print("    ALL coefficients 2 I_{2j+1}(bt)/bt > 0  and  RHS = exp(bt(cos-1)) > 0 strictly")
print("    => K1(g,g') = exp(bt(tr(g^-1 g')/2 - 1)) > 0 strictly  [positivity conclusion UNAFFECTED]")
