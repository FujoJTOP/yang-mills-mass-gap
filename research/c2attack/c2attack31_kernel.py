# -*- coding: utf-8 -*-
# C2ATTACK-31 part 5: is the von Mises convolution kernel K(u,w)=e^{beta u w} cosh(beta s_u s_w)
# jointly log-concave on (-1,1)^2 ?   (if yes -> Prekopa route to all m)
import numpy as np
EST_PEAK=2000*2000*8
print("EST PEAK: %.1f MB"%(EST_PEAK/1e6)); assert EST_PEAK<3e9
import mpmath as mp
mp.mp.dps=30

def logK(u,w,beta):
    su=mp.sqrt(1-u*u); sw=mp.sqrt(1-w*w)
    return beta*u*w + mp.log(mp.cosh(beta*su*sw))

def hess(u,w,beta):
    f=lambda a,b: logK(a,b,beta)
    h=mp.mpf('1e-8')
    fuu=(f(u+h,w)-2*f(u,w)+f(u-h,w))/h**2
    fww=(f(u,w+h)-2*f(u,w)+f(u,w-h))/h**2
    fuw=(f(u+h,w+h)-f(u+h,w-h)-f(u-h,w+h)+f(u-h,w-h))/(4*h**2)
    return fuu,fww,fuw

for beta in [0.1,0.5,1,2.3,5,10,20]:
    b=mp.mpf(beta)
    worst=mp.mpf(-1e9); wp=None
    for i in range(1,20):
        for j in range(1,20):
            u=mp.mpf(-1)+2*mp.mpf(i)/20; w=mp.mpf(-1)+2*mp.mpf(j)/20
            fuu,fww,fuw=hess(u,w,b)
            # max eigenvalue
            tr=fuu+fww; det=fuu*fww-fuw*fuw
            lam=(tr+mp.sqrt(tr*tr-4*det))/2
            if lam>worst: worst,wp=lam,(float(u),float(w))
    print("  beta=%-5g  max eigenvalue of Hess(logK) = %+.6e  at (u,w)=%s  %s"
          %(beta,float(worst),str(wp),"NEG-SEMIDEF ok" if worst<=1e-8 else "*** NOT CONCAVE ***"))

print()
print("check boundary behaviour u->+-1 (logK = beta*u*w - 1/2 log(1-w^2) type ):")
for beta in [1,10]:
    b=mp.mpf(beta)
    for (u,w) in [(mp.mpf('0.999'),mp.mpf('0.5')),(mp.mpf('0.999'),mp.mpf('0.99')),(mp.mpf('0.5'),mp.mpf('0.999'))]:
        fuu,fww,fuw=hess(u,w,b)
        tr=fuu+fww; det=fuu*fww-fuw*fuw
        disc=tr*tr-4*det
        lam=(tr+mp.sqrt(disc))/2 if disc>0 else tr/2
        print("   beta=%-4g u=%.3f w=%.3f : lam_max=%+.4e (fuu=%+.3e fww=%+.3e fuw=%+.3e)"
              %(beta,float(u),float(w),float(lam),float(fuu),float(fww),float(fuw)))
