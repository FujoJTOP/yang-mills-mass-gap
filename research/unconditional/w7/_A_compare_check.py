import numpy as np
from scipy.special import gammaln
print("=== verify fork4: my 'fixed C' route with the CORRECT C_4 gives A=2449, not 33 ===")
print()
print("  my route: sigma_n = (2C)^n with C FIXED  =>  A = sup_n (2C)^n/n!")
print()
for Clabel,C in (("old C_4 = 2 pi^2      ",19.7392088022),
                 ("exact C_4 = pi^2/2    ",np.pi**2/2),
                 ("C = 1                 ",1.0)):
    a=2*C
    ns=np.arange(1,300)
    lg=ns*np.log(a)-gammaln(ns+1)
    A=np.exp(lg.max()); nstar=ns[np.argmax(lg)]
    # asymptotic e^a/sqrt(2 pi a)
    asym=np.exp(a)/np.sqrt(2*np.pi*a)
    print("  %s : 2C=%-14.8f  A=%-14.6e  at n=%-4d  (asympt e^a/sqrt(2 pi a)=%.6e)"%(Clabel,a,A,nstar,asym))
print()
print("  => with the exact C_4: A = 2449 at n=9  (NOT 33 at n=2)")
print()
print("=== the two routes are structurally different ===")
print("  (i) FIXED C      : sigma_n=(2C)^n exponential ; max of (2C)^n/n! at n ~ 2C ; A ~ e^{2C}/sqrt(4 pi C)")
C=[];S=[]
for n in range(1,300):
    Cd=(2*np.pi**(2*n)/np.exp(gammaln(2*n)))/(4*n)
    C.append(Cd); S.append((2*Cd)**n/np.exp(gammaln(n+1)))
S=np.array(S)
print("  (ii) DECAYING C_{4n}: sigma_n super-exponential ; max at n=%d ; A=%.4f"%(int(S.argmax())+1,S.max()))
print()
print("  CONCLUSION: my 'n=2 gives the max' claim applies ONLY to the decaying-C route.")
print("              With a fixed C the max sits at n ~ 2C, so the two routes must not be mixed.")
