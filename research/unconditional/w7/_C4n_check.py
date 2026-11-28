import numpy as np
from scipy.special import gammaln
print("=== verify C_{4n} = int_{R^{4n}} (1+|x|)^{-(4n+1)} dx ===")
print()
print("  polar:  C_d = |S^{d-1}| * int_0^inf r^{d-1}(1+r)^{-(d+1)} dr")
print("  sub u=r/(1+r):  the integral = int_0^1 u^{d-1} du = 1/d")
print("  => C_d = |S^{d-1}| / d      (NOT |S^{d-1}|)")
print()
def Sd(d):
    # |S^{d-1}| = 2 pi^{d/2} / Gamma(d/2)
    return 2*np.pi**(d/2)/np.exp(gammaln(d/2))
print("  %-6s %-8s %-20s %-20s %-14s"%( "n","d=4n","|S^{d-1}|","|S^{d-1}|/d  (correct)","fork4 value"))
fork4={1:19.7392,3:16.0232,5:0.516138,8:1.377e-4,12:6.609e-11}
for n in (1,3,5,8,12):
    d=4*n; S=Sd(d)
    print("  %-6d %-8d %-20.6e %-20.6e %-14.6e"%(n,d,S,S/d,fork4[n]))
print()
print("  ratios fork4/(correct): ", [round(fork4[n]/(Sd(4*n)/(4*n)),4) for n in (1,3,5,8,12)])
print("  4n = ", [4*n for n in (1,3,5,8,12)])
print("  => fork4's C_{4n} = 4n * (correct)  (they used the sphere AREA, forgot /d)")
print()
print("=== recompute A with the CORRECT C_{4n} ===")
ratios=[]
for n in range(1,40):
    d=4*n; C=Sd(d)/d
    sig=(2*C)**n
    r=sig/np.exp(gammaln(n+1))
    ratios.append((r,n))
r_arr=np.array([r for r,_ in ratios]); n_arr=np.array([n for _,n in ratios])
print("  max_n sigma_n/n! = %.6e  at n=%d   => A = %.0f suffices"%(r_arr.max(),n_arr[r_arr.argmax()],np.ceil(r_arr.max())))
print()
print("  === also verify numerically by Monte-Carlo that C_4 = 4.9348 ===")
rng=np.random.default_rng(1)
# int_{R^4} (1+|x|)^{-5} dx ; sample in a ball of radius Rmax
Rmax=200.0
# use importance: sample uniformly in ball of radius Rmax, weight = (1+|x|)^{-5}
N=4000000
X=rng.standard_normal((N,4)); X/=np.linalg.norm(X,axis=1,keepdims=True)
r=Rmax*rng.random(N)**(1/4)
pts=X*r[:,None]
w=(1+r)**(-5)
vol=0.5*np.pi**2*Rmax**4     # volume of 4-ball radius Rmax
est=vol*w.mean()
print("  MC estimate of C_4 = %.6f   (analytic 2 pi^2/4 = %.6f)"%(est,np.pi**2/2))
