# -*- coding: utf-8 -*-
# C2ATTACK-31 part 12: debug the m=3 check of (*) : FFT vs brute force at one point
import numpy as np
EST_PEAK=4*3000*3000*8
print("EST PEAK: %.1f MB"%(EST_PEAK/1e6)); assert EST_PEAK<3e9
from scipy.special import ive
M=4096
th=2*np.pi*np.arange(M)/M; dth=2*np.pi/M
def conv(a,b): return np.fft.irfft(np.fft.rfft(a)*np.fft.rfft(b), n=M)*dth
def rho(beta):
    f=np.exp(beta*np.cos(th)); return f/(f.sum()*dth)
beta=1.0; m=3
r=rho(beta); s=np.sin(th); c=np.cos(th)
rm1=conv(r,r); rho_m=conv(rm1,r)
# series value of rho_3
N=200; cn=(ive(np.arange(N+1),beta)/ive(0,beta))**m
th0=1.0
rho_series=(1/(2*np.pi))*np.sum(cn*np.exp(1j*np.arange(N+1)*th0)).real
print("rho_3(1.0): FFT=%.12f   series=%.12f"%(rho_m[int(round(th0/dth))],rho_series))
# brute force quadrature of moments at theta0
NG=1500
g=(np.arange(NG)+0.5)*2*np.pi/NG
P1,P2=np.meshgrid(g,g,indexing='ij')
P3=(th0-P1-P2)%(2*np.pi)
W=np.exp(beta*(np.cos(P1)+np.cos(P2)+np.cos(P3)))
Z=W.sum()
RW=np.cos(P1)+np.cos(P2)+np.cos(P3)
IW=np.sin(P1)+np.sin(P2)+np.sin(P3)
EA_bf=(W*RW).sum()/Z; EB_bf=(W*IW).sum()/Z
EB2_bf=(W*IW*IW).sum()/Z
print("brute force: EA=%.10f EB=%.10f VarB=%.10f"%(EA_bf,EB_bf,EB2_bf-EB_bf**2))
# FFT moments
A_den=m*conv(rm1,c*r); B_den=m*conv(rm1,s*r)
term1=m*conv(rm1,(s*s)*r); term2=m*(m-1)*conv(conv(s*r,s*r),r)
j=int(round(th0/dth))
EA=A_den[j]/rho_m[j]; EB=B_den[j]/rho_m[j]; EB2=(term1[j]+term2[j])/rho_m[j]
print("FFT        : EA=%.10f EB=%.10f VarB=%.10f"%(EA,EB,EB2-EB**2))
print()
print("(*) LHS-RHS at th=1.0 :  FFT = %+.6e   brute = %+.6e"
      %((EA-beta*(EB2-EB**2))*np.sin(th0)-m*EB*np.cos(th0),
        (EA_bf-beta*(EB2_bf-EB_bf**2))*np.sin(th0)-m*EB_bf*np.cos(th0)))
print()
print("c_m = beta*EB/m :  FFT=%.8f  brute=%.8f"%(beta*EB/m,beta*EB_bf/m))
# direct c_m from series derivative: c_m = -d/dth log rho_m
F=np.fft.rfft(np.log(rho_m)); k=np.arange(len(F))
c_direct=-np.fft.irfft(F*(1j*k),n=M)
print("c_m from -d/dth log rho_3 : FFT-grid = %.8f   series-formula(beta*EB/m)=%.8f"%(c_direct[j],beta*EB/m))
