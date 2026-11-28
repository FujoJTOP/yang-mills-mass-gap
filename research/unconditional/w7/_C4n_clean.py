import numpy as np
from scipy.special import gammaln
from scipy.integrate import quad
print("=== clean check of C_d = int_{R^d} (1+|x|)^{-(d+1)} dx ===")
print()
for d in (4,8,12):
    num=quad(lambda r: r**(d-1)*(1+r)**(-(d+1)),0,np.inf)[0]
    ang=2*np.pi**(d/2)/np.exp(gammaln(d/2))
    C_num=ang*num
    C_closed=ang/d
    print("  d=%-3d  int_0^inf r^{d-1}(1+r)^{-(d+1)}dr = %.12f   (1/d = %.12f)   C_d = %.10e"%(
        d,num,1.0/d,C_num))
    print("         closed form |S^{d-1}|/d = %.10e   |S^{d-1}| = %.10e   ratio = %.6f"%(
        C_closed,ang,ang/C_closed))
print()
print("  => C_d = |S^{d-1}|/d  (the '1/d' is the beta integral B(d,1)=1/d)")
print()
print("=== fork4 stated C_{4n} = 2 pi^{2n}/Gamma(2n) : that is |S^{4n-1}|, i.e. 4n times too large ===")
ratios=[]
for n in range(1,40):
    d=4*n
    C_correct=(2*np.pi**(d/2)/np.exp(gammaln(d/2)))/d
    sig=(2*C_correct)**n
    ratios.append(sig/np.exp(gammaln(n+1)))
r=np.array(ratios)
print("  with the CORRECT C_{4n}:  max_n sigma_n/n! = %.6f at n=%d  => A=%.0f suffices"%(
    r.max(), int(r.argmax())+1, np.ceil(r.max())))
print()
print("  with fork4's C_{4n}=4n*(correct):  sigma_n is multiplied by (4n)^n")
print("  => their sigma_n/n! is larger, so their A=5500 is VALID but far from optimal.")
print()
for n in (1,2,3,5,8):
    d=4*n
    Cc=(2*np.pi**(d/2)/np.exp(gammaln(d/2)))/d
    Cf=4*n*Cc
    print("  n=%-3d C_correct=%-12.6e C_fork4=%-12.6e  sigma_corr=%-12.4e  sigma_fork4=%-12.4e"%(
        n,Cc,Cf,(2*Cc)**n,(2*Cf)**n))
