import numpy as np
from scipy.special import iv
print("EST PEAK: 0.02 GB")
print("=== 1) TRUE identity with genuine I_nu (scipy.special.iv), NOT ive ===")
def chi(n,t):
    if abs(np.sin(t))<1e-12: return n*((-1.0)**(n-1))
    return np.sin(n*t)/np.sin(t)
def S_true(bt,t,N=200):
    s=0.0
    for n in range(1,N+1):
        s+=n*(2.0*iv(n,bt)/bt)*chi(n,t)
    return s
print("%-8s %-8s %-22s %-22s %-12s"%("beta_t","theta","sum (true I_n)","exp(beta cos)","absdiff"))
for bt in (0.5,1.0,2.0,5.0):
    for th in (0.3,1.0,2.0,3.0):
        L=S_true(bt,th); R=np.exp(bt*np.cos(th))
        print("%-8.2f %-8.3f %-22.12e %-22.12e %-12.2e"%(bt,th,L,R,abs(L-R)))
    print()
print("  => FORK1's identity IS CORRECT with genuine I_n:  sum = exp(beta_t tr(g)/2)")
print("  => my 'correction' was an artifact of using scipy.special.ive (= I_nu * exp(-|z|))")
print()
print("=== 2) Hilbert PROJECTIVE DIAMETER of K1(a,c)=exp(bt tr(a^-1 c)/2) ===")
print("    Delta = sup log( K(a,c)K(b,d)/(K(a,d)K(b,c)) ) = (bt/2) * sup|tr(a^-1 c)+tr(b^-1 d)-tr(a^-1 d)-tr(b^-1 c)|")
rng=np.random.default_rng(7)
def rand_su2(n):
    q=rng.standard_normal((n,4)); q/=np.linalg.norm(q,axis=1,keepdims=True)
    w,x,y,z=q[:,0],q[:,1],q[:,2],q[:,3]
    return np.stack([np.stack([w+1j*x,y+1j*z],axis=-1),
                     np.stack([-y+1j*z,w-1j*x],axis=-1)],axis=-2)
best=0.0
for trial in range(200000):
    A,B,C,D=rand_su2(4)
    Ai=np.conj(A.T); Bi=np.conj(B.T); Ci=np.conj(C.T); Di=np.conj(D.T)
    val=np.real(np.trace(Ai@C)+np.trace(Bi@D)-np.trace(Ai@D)-np.trace(Bi@C))
    if abs(val)>abs(best): best=val
print("    sampled sup |...| = %.10f   (fork1 claims 8)"%abs(best))
print("    => Delta(single link) = (bt/2)*8 = 4*bt ;  for 4-link tensor product Delta = 16*bt")
print()
print("=== 3) so the Birkhoff coefficient for the 4-link K is ===")
for bt in (0.5,2.0,5.0):
    D4=16*bt; k=np.tanh(D4/4)
    print("  beta_t=%-5.1f : Delta=16*bt=%.3f  kappa=tanh(Delta/4)=tanh(4bt)=%.10f  -ln(kappa)=%.6e"%(bt,D4,k,-np.log(k)))
print()
print("=== 4) retract my earlier Delta=2*bt claim: it used log(max/min), not the projective diameter ===")
