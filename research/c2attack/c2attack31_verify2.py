# -*- coding: utf-8 -*-
# C2ATTACK-31 part 13: verify (*) for theta in (0,pi) (mask sin>0!) and the derivative identity
import numpy as np
EST_PEAK=4096*4096*16
print("EST PEAK: %.1f MB"%(EST_PEAK/1e6)); assert EST_PEAK<3e9
M=4096
th=2*np.pi*np.arange(M)/M; dth=2*np.pi/M
def conv(a,b): return np.fft.irfft(np.fft.rfft(a)*np.fft.rfft(b), n=M)*dth
def rho(beta):
    f=np.exp(beta*np.cos(th)); return f/(f.sum()*dth)
def moments(beta,m):
    r=rho(beta); s=np.sin(th); c=np.cos(th)
    rm1=r.copy()
    for _ in range(m-2): rm1=conv(rm1,r)
    rho_m=conv(rm1,r)
    A_den=m*conv(rm1,c*r); B_den=m*conv(rm1,s*r)
    term1=m*conv(rm1,(s*s)*r)
    rmm2=r.copy()
    for _ in range(max(0,m-3)): rmm2=conv(rmm2,r)
    if m==2: rmm2=np.zeros(M); rmm2[0]=1.0/dth      # delta density
    term2=m*(m-1)*conv(conv(s*r,s*r),rmm2)
    EA=A_den/rho_m; EB=B_den/rho_m; EB2=(term1+term2)/rho_m
    return EA,EB,EB2-EB**2
print("="*100); print("(*) check on theta in (0,pi)  [sin>0] :  D:= (EA-beta VarB) sin - m EB cos  >= 0 ?")
print("="*100)
for beta in [0.5,1.0,2.3,5.0,10.0]:
    EA,EB,VarB=moments(beta,3); mask=np.sin(th)>0.03
    D=(EA-beta*VarB)*np.sin(th)-3*EB*np.cos(th)
    j=np.argmin(np.where(mask,D,np.inf))
    print("  beta=%-5g  min D = %+.6e  at theta=%.3f (pi=%.3f) ; D(theta=pi/2)=%+.3e"
          %(beta,D[mask].min(),th[j],np.pi,D[int(round((np.pi/2)/dth))]))
print()
print("="*100); print("derivative identity  c_m' = (beta/m)E[cos phi_1] - (beta^2/m^2) Var(sum sin)  with c_m=beta*E[ImW]/m")
print("="*100)
for beta in [1.0,2.3,5.0]:
    EA,EB,VarB=moments(beta,3)
    cm=beta*EB/3
    F=np.fft.rfft(cm); k=np.arange(len(F)); fd=np.fft.irfft(F*(1j*k),n=M)
    rhs=(beta/9)*(EA-beta*VarB)
    mask=np.sin(th)>0.03
    print("  beta=%-5g  max|c_m'-rhs| = %.3e   max|c_m'| = %.3e"%(beta,np.max(np.abs((fd-rhs)[mask])),np.max(np.abs(fd[mask]))))
print()
print("="*100); print("also L''(u) from the m=3 profile (via H=log rho_3) vs the (*)-implied expression")
print("="*100)
for beta in [1.0,2.3,5.0]:
    EA,EB,VarB=moments(beta,3)
    r=rho(beta); rm1=conv(r,r); rho_m=conv(rm1,r)
    H=np.log(rho_m); F=np.fft.rfft(H); k=np.arange(len(F))
    H1=np.fft.irfft(F*(1j*k),n=M); H2=np.fft.irfft(F*(-k*k),n=M)
    Lpp=(H2*np.sin(th)-H1*np.cos(th))/np.sin(th)**3
    mask=np.sin(th)>0.1
    print("  beta=%-5g  max_u (logP_3)'' = %+.6e   (should be <0)"%(beta,np.max(Lpp[mask])))
print("DONE")
