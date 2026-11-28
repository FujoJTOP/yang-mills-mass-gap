import numpy as np
from scipy.special import ive
print("EST PEAK: 0.05 GB")
print("="*78)
print("R52 (R2/R4): Migdal-Kadanoff step for SU(2) gauge in d=4 -- does it see one-loop b0?")
print("  MK character recursion:  t_j' = (t_j)^{b^{d-2}} = (t_j)^{b^2}   [d=4]")
print("  t_j(beta) = I_{j+1}(beta)/I_1(beta)")
print("="*78)
def t1(beta):
    # I2/I1 with scaled Bessel for stability
    return float(ive(2,beta)/ive(1,beta))
def solve_beta(t_target, lo=1e-3, hi=1e6):
    # t1 is increasing in beta, t1(0+)=0, t1(inf)=1
    for _ in range(200):
        mid=np.sqrt(lo*hi)
        if t1(mid)<t_target: lo=mid
        else: hi=mid
    return np.sqrt(lo*hi)
print("\n%-10s %-4s %-16s %-16s %-14s %s"%("beta","b","t1(beta)","t1'=(t1)^{b^2}","beta' = solve","beta'/beta"))
for b in (2,3):
    for beta in (2.0,5.0,10.0,20.0,50.0):
        t=t1(beta); tp=t**(b**2)
        if tp>=1.0: bp=float('inf')
        else: bp=solve_beta(tp)
        print("%-10.1f %-4d %-16.10f %-16.10e %-14.6g %.6f"%(beta,b,t,tp,bp,bp/beta))
print()
print("  reading: for WEAK coupling (large beta) MK gives beta' > beta (flow to stronger coupling at long distance)")
print("  the ratio beta'/beta -> ? and the implied g^2 flow:")
print("%-10s %-4s %-14s %-14s %-14s %s"%("beta","b","g^2=4/beta","g'^2=4/beta'","delta(1/g^2)","2b0 ln b"))
b0=11*2/(3*(4*np.pi)**2)*1  # careful: b0 = 11N/(48 pi^2)
b0=11*2/(48*np.pi**2)
print("  (b0 = 11N/(48pi^2), N=2 -> %.10f ; 2 b0 ln b is the one-loop prediction)"%b0)
for b in (2,3):
    print("   b=%d : 2 b0 ln b = %.6f"%(b,2*b0*np.log(b)))
for b in (2,3):
    for beta in (20.0,50.0,100.0,200.0):
        t=t1(beta); tp=t**(b**2)
        bp=solve_beta(tp) if tp<1 else float('inf')
        g2=4.0/beta; gp2=4.0/bp
        print("%-10.1f %-4d %-14.8f %-14.8f %-14.8f"%(beta,b,g2,gp2,1/gp2-1/g2))
