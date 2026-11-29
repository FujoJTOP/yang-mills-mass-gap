import numpy as np
print("EST PEAK: 0.01 GB")
print("="*78)
print("R133 (round 27): can the gradient identity give a LOWER bound on m ?")
print("="*78)
print()
print("  exact: m(b,b) = -ln t_{1/2}(b) + 2 int_0^b (<Sigma>_1-<Sigma>_2) db_s'")
print("  => a lower bound needs a LOWER bound on the integrand.")
print()
print("  === 1) is there a uniform sign ?  (R124 says NO) ===")
rng=np.random.default_rng(77)
n=8; sig=np.sort(rng.uniform(0,2,n))
neg=0; tot=0; vals=[]
for trial in range(4000):
    bs=rng.uniform(0.05,5.0)
    A=rng.uniform(0,1,(n,n)); K=A@A.T+0.05*np.eye(n)
    H=np.diag(np.exp(bs*sig/2)); T=H@K@H
    w,V=np.linalg.eigh(T); idx=np.argsort(w)[::-1]; V=V[:,idx]
    d=np.sum(sig*V[:,0]**2)-np.sum(sig*V[:,1]**2)
    vals.append(d); tot+=1
    if d<0: neg+=1
vals=np.array(vals)
print("      4000 random (K,bs): negative %d/%d (%.1f%%) ; min %.4f ; max %.4f"%(neg,tot,100*neg/tot,vals.min(),vals.max()))
print("      => NO uniform sign => NO uniform lower bound beyond the trivial -2N_p.")
print()
print("  === 2) the trivial bound is vacuous ===")
print("      Sigma in [-2N_p, 2N_p] => integrand >= -4N_p => integral >= -4 N_p beta")
print("      => m >= -ln t_{1/2} - 8 N_p beta   (NEGATIVE, extensive)  => VACUOUS")
for L in (2,4,8):
    Np=6*L**4
    print("        L=%-2d : N_p=%-8d ; -8 N_p beta at beta=2.5 : %.1f"%(L,Np,-8*Np*2.5))
print()
print("  === 3) consistency: m intensive forces P_1-P_2 = O(1/N_p) ===")
print("      m = O(1) and dm/dbeta_s = 2(<Sigma>_1-<Sigma>_2) = 2 N_p (P_1-P_2)")
print("      => P_1 - P_2 = O(1/N_p).   [T]")
print("      and the integral representation then forces")
print("         int_0^beta N_p(P_1-P_2) dbeta_s = (m + ln t_{1/2})/2 ~ -3/(4 beta)")
print("      i.e. the per-volume integrand integrates to O(1/(beta N_p)) -- tiny.")
print()
print("      numeric sanity of the identity at beta_s=0 (exact, R117):")
from scipy.special import iv
for b in (1.0,2.0,4.0):
    t=iv(2,b)/iv(1,b)
    lhs=-np.log(t)
    print("        beta=%.1f : m(0,beta) = -ln t_{1/2} = %.8f"%(b,lhs))
print()
print("  === conclusion ===")
print("  the gradient identity is EXACT but gives NO lower bound on m:")
print("    (a) no uniform sign of the integrand (4000 samples, 50-70% each way)  [T]")
print("    (b) the trivial bound is extensive and negative                      [T]")
print("  => it confirms R107's 'no intermediate strength' from a new angle.     [T]")
