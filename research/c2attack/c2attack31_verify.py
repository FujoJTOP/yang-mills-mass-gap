# -*- coding: utf-8 -*-
# C2ATTACK-31 part 11b: verify (*) and the derivative identity for m=3 via FFT convolutions
import numpy as np, time
t0=time.time()
EST_PEAK=4096*4096*16
print("EST PEAK: %.1f MB"%(EST_PEAK/1e6)); assert EST_PEAK<3e9
M=4096
th=2*np.pi*np.arange(M)/M
dth=2*np.pi/M
def conv(a,b):
    return np.fft.irfft(np.fft.rfft(a)*np.fft.rfft(b), n=M)*dth
def rho(beta):
    f=np.exp(beta*np.cos(th)); return f/(f.sum()*dth)
def profile(beta,m):
    r=rho(beta); s=np.sin(th); c=np.cos(th)
    rm1=r.copy()
    for _ in range(m-2): rm1=conv(rm1,r)
    rho_m=conv(rm1,r)
    A_den=m*conv(rm1,c*r); B_den=m*conv(rm1,s*r)
    term1=m*conv(rm1,(s*s)*r)
    rmm2=r.copy()
    for _ in range(m-3): rmm2=conv(rmm2,r)
    term2=m*(m-1)*conv(conv(s*r,s*r),rmm2)
    EA=A_den/rho_m; EB=B_den/rho_m; EB2=(term1+term2)/rho_m
    VarB=EB2-EB**2
    return EA,EB,VarB
print("="*100); print("(*) check :  [EA - beta*VarB] sin th - m EB cos th  >= 0 ?  (m=3)")
print("="*100)
for beta in [0.5,1.0,2.3,5.0,10.0]:
    EA,EB,VarB=profile(beta,3)
    D=(EA-beta*VarB)*np.sin(th)-3*EB*np.cos(th)
    mask=np.abs(np.sin(th))>0.05
    print("  beta=%-5g  min = %+.6e   max EA=%.3f  max VarB=%.4f  (min of E[ImW]cos-scale: %.3f)"
          %(beta,np.min(D[mask]),np.max(np.abs(EA)),np.max(VarB),np.min((3*EB*np.cos(th))[mask])))
print()
print("="*100); print("derivative identity: c_m' = (beta/m)E[cos phi_1] - (beta^2/m^2)Var(sum sin)  (m=3)")
print("="*100)
for beta in [1.0,2.3,5.0]:
    EA,EB,VarB=profile(beta,3)
    f=beta*EB
    F=np.fft.rfft(f); k=np.arange(len(F)); fd=np.fft.irfft(F*(1j*k),n=M)
    rhs=(beta/3)*EA-(beta**2/9)*VarB
    mask=np.abs(np.sin(th))>0.05
    print("  beta=%-5g  max|c_m'-rhs| = %.3e   (max|c_m'| = %.3e)"%(beta,np.max(np.abs((fd-rhs)[mask])),np.max(np.abs(fd[mask]))))
print("DONE %.1fs"%(time.time()-t0))
