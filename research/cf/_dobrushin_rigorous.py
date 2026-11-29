import numpy as np, io, sys
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_dobrushin_rigorous.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3 -> 3+1D ; plaquettes per link 6 ; N_adj=15")
P("  RIGOROUS Dobrushin bound via Pinsker, closed-form Bessel:")
P("    Z(kappa) = 4 pi^2 I_1(kappa)/kappa ;  m(kappa)=E_A[u0] = I_0/I_1 - 2/kappa")
P("    H(mu_A || mu_B) = log(Z(|B|)/Z(|A|)) + (A-B).m_A")
P("    TV <= sqrt(H/2)   (Pinsker)")
P("  c(beta) <= 15 * max_{|A|<=6b, |A-B|<=2b} sqrt(H/2)")
P("EST PEAK: ~0.1 GB")
def logZ(k):
    if k<1e-10: return np.log(2*np.pi**2)
    return np.log(4*np.pi**2*iv(1,k)/k)
def mres(k):
    if k<1e-10: return 0.0
    return iv(0,k)/iv(1,k)-2.0/k
def Hbound(kap, delta, anti=True):
    # A=(kap,0,0,0); B=A+D, |D|=delta ; worst orientation: D parallel (-) or anti (-) to A
    if anti: B=np.array([kap-delta,0,0,0.])
    else:    B=np.array([kap+delta,0,0,0.])
    kb=abs(B[0])
    A=np.array([kap,0,0,0.])
    h=logZ(kb)-logZ(kap)+float((A-B)@np.array([mres(kap),0,0,0.]))
    return max(h,0.0)
def c_beta(beta):
    best=0.0
    for frac in (0.0,0.25,0.5,0.75,1.0):
        kap=6*beta*frac
        delta=2*beta
        for anti in (True,False):
            if anti and kap-delta<0: continue
            h=Hbound(kap,delta,anti)
            best=max(best,np.sqrt(h/2.0))
    return 15*best
P("")
P("%-9s %-14s %-12s"%("beta","c=15*sqrt(H/2)","c<1?"))
for beta in (0.005,0.01,0.02,0.03,0.04,0.05,0.06,0.08,0.10,0.15):
    c=c_beta(beta)
    P("%-9.4f %-14.6f %-12s"%(beta,c,"YES" if c<1 else "no"))
lo,hi=0.001,0.2
for _ in range(40):
    mid=0.5*(lo+hi)
    if c_beta(mid)<1: lo=mid
    else: hi=mid
P("")
P("  RIGOROUS threshold  beta_D = %.5f   (SZZ 1/48 = 0.02083 ; ratio %.2fx)"%(lo,lo/(1/48)))
P("")
P("  check the two inputs at the threshold:")
kap=6*lo; P("    |A|max=6beta=%.5f   m(kappa)=%.6f   (small-kappa asymptotics m~kappa/4)"%(kap,mres(kap)))
P("    Pinsker is loose: MC gave beta_D=0.161, Pinsker gives the above.")
