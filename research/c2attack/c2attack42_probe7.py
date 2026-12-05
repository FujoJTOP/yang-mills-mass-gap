"""C2ATTACK-42 probe 7: records.
 1. equality family G_rho(w)=(1-rho w)/(1-2 rho w+rho^2):  T_beta G_rho = exp(rho beta w) ?
    and (log G_rho)'' sign in w  (log-convex for |rho|<1).
 2. sigma-range of the delta curve s(u,w) over w for the 5x5 (beta,u) grid.
 3. step-function Turan margin: tanD/D >= 1 >= cos2A/cos^2 A  (record a few values).
"""
import numpy as np, time
from numpy.polynomial.legendre import leggauss
from numpy.polynomial import chebyshev as Ch
from scipy.special import ive
t0=time.time(); print("EST PEAK: < 0.3 GB")
NQ=800; xx,ww=leggauss(NQ); ps=0.5*np.pi*(xx+1.0); wq=0.5*np.pi*ww
cs=np.cos(ps); sn=np.sin(ps)

print("\n=== 1. equality family G_rho ===")
for beta in [0.5, 2.3, 10.0]:
    r = np.array([ive(n,beta)/ive(0,beta) for n in range(400)])
    for rho in [0.0, 0.3, 0.7, 0.95]:
        G = (1-rho*cs)/(1-2*rho*cs+rho**2)
        g = np.array([(G*wq*np.cos(n*ps)).sum()/np.pi*(1.0 if n==0 else 2.0) for n in range(300)])
        H = Ch.chebval(cs, g*r[:300])
        target = np.exp(rho*beta*cs)/np.exp(0)   # normalisation: value at w=0
        # compare up to a constant: H / H(0) vs exp(rho beta (w-w0))
        w0 = 0.0
        ratio = H/np.exp(rho*beta*cs)
        # second derivative of log G_rho in w
        wg = np.linspace(-1,1,4001); L = np.log((1-rho*wg)/(1-2*rho*wg+rho**2))
        d2 = np.gradient(np.gradient(L,wg),wg)
        print("  beta=%4.1f rho=%.2f  |H/e^{rho beta w} - const|max = %.3e  (const=%.8f)   max(log G_rho)'' = %+.4e"
              % (beta,rho,np.abs(ratio-ratio[0]).max(),ratio[0],d2.max()))
print("  (log G_rho)''<0 <=> rho^2>1 ; G_rho>0 on [-1,1] <=> |rho|<1  => in C the equality face is G=const")

print("\n=== 2. sigma-range of the delta curve, s(u,w) over w in [-1,1] ===")
print("  beta    u      min_w s      max_w s      argmax w")
for beta in [0.1,1.0,2.3,10.0,50.0]:
    for u in [-0.9,-0.5,0.0,0.5,0.9]:
        sa=np.sqrt(max(0.0,1-u*u)); th=beta*sa*sn
        s = beta*(cs-(u*sn/sa)*np.tanh(th))
        i=int(np.argmax(s))
        print("  %5.1f  %5.1f  %9.4f   %9.4f    %6.3f" % (beta,u,s.min(),s.max(),cs[i]))

print("\n=== 3. step-function Turan margin records:  m1=tanD/D (>=1) , m2=cos2A/cos^2A (<=1) ===")
import math
for D in [0.001,0.1,0.5,1.0,1.5]:
    print("   D=%.3f  tanD/D = %.6f" % (D, math.tan(D)/D))
for A in [0.001,0.3,0.7853981634,1.2,1.5707963268]:
    c2 = math.cos(2*A); cA2 = math.cos(A)**2
    print("   A=%.4f  cos2A/cos^2A = %s" % (A, "cosA=0 (case cos2A<0)" if abs(cA2)<1e-12 else "%.6f"%(c2/cA2)))
print("\nDONE %.1f s"%(time.time()-t0))
