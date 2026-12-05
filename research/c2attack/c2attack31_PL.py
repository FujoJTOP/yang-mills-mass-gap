# -*- coding: utf-8 -*-
# C2ATTACK-31 part 14: test the "shape-preserving lemma" (PL):
#   f even on circle, f(arccos u) log-concave in u  =>  (f*rho_1)(arccos u) log-concave ?
import numpy as np
EST_PEAK=8192*8192*8
print("EST PEAK: %.1f MB"%(EST_PEAK/1e6)); assert EST_PEAK<3e9
M=8192
th=2*np.pi*np.arange(M)/M; dth=2*np.pi/M
def conv(a,b): return np.fft.irfft(np.fft.rfft(a)*np.fft.rfft(b), n=M)*dth
def rho1(beta):
    f=np.exp(beta*np.cos(th)); return f/(f.sum()*dth)
def Lpp(g):
    H=np.log(g); F=np.fft.rfft(H); k=np.arange(len(F))
    H1=np.fft.irfft(F*(1j*k),n=M); H2=np.fft.irfft(F*(-k*k),n=M)
    s=np.sin(th)
    with np.errstate(divide='ignore',invalid='ignore'):
        out=(H2*s-H1*np.cos(th))/s**3
    return out
def check(name,f,beta):
    g=conv(f,rho1(beta))
    v=Lpp(g)
    mask=np.sin(th)>0.06
    j=np.argmax(np.where(mask,v,-np.inf))
    # also check the input f itself is cos-log-concave
    vf=Lpp(f); mj=np.max(vf[mask])
    print("  %-34s beta=%-4g : max_u (log(f*rho))'' = %+.4e   [input max = %+.2e]  %s"
          %(name,beta,v[j],mj,"ok" if v[j]<=1e-9 else "*** VIOLATION ***"))
print("="*110)
print("(PL) test: inputs are cos-log-concave by construction; output tested for cos-log-concavity")
print("="*110)
u=np.cos(th)
fams=[("e^{-c(u-0.5)^2}, c=5",lambda u: np.exp(-5*(u-0.5)**2)),
      ("e^{-c(u-0.5)^2}, c=20",lambda u: np.exp(-20*(u-0.5)**2)),
      ("e^{-c|u-0.5|}, c=3",lambda u: np.exp(-3*np.abs(u-0.5))),
      ("e^{-c(u-0.9)^2}, c=50",lambda u: np.exp(-50*(u-0.9)**2)),
      ("1+0.9u",lambda u: 1+0.9*u),
      ("e^{a u}, a=3",lambda u: np.exp(3*u)),
      ("e^{a u}, a=0.2",lambda u: np.exp(0.2*u)),
      ("I_0(2*1.0*sqrt((1+u)/2))",lambda u: np.i0(2*1.0*np.sqrt((1+u)/2))),
     ]
for name,fu in fams:
    f=fu(u)
    for beta in [0.5,2.3,10.0]:
        check(name,f,beta)
    print("  "+"-"*100)
print("DONE")
