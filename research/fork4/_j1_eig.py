import numpy as np, io, sys
from scipy.integrate import quad
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.05 GB")
print("="*78)
print("R198 (round 97): one-link eigenvalues for j=0,1/2,1 at large beta")
print("="*78)
def chars(t,j):
    if abs(np.sin(t/2))<1e-12: return 2*j+1.0
    return np.sin((j+0.5)*t)/np.sin(t/2)
s,_=quad(lambda t: np.sin(t/2)**2,0,2*np.pi); NORM=1.0/(s*4*np.pi)
def lam(j,b):
    f=lambda t: np.sin(t/2)**2*4*np.pi*NORM*np.exp(b*np.cos(t/2))*chars(t,j)
    v,_=quad(f,0,2*np.pi,limit=800); return v/(2*j+1.0)
print()
print("  %-8s %-12s %-12s %-12s %-14s %-14s"%("beta","lam_1/2/lam_0","lam_1/lam_0","lam_3/2/lam_0","m_full","2*ln(lam_0/lam_1)"))
for b in (2,4,8,16,32,64,128,256):
    l0=lam(0,b); lh=lam(0.5,b); l1=lam(1,b); l32=lam(1.5,b)
    mf=-np.log(lh/l0); mi=-2*np.log(l1/l0)
    print("  %-8d %-12.8f %-12.8f %-12.8f %-14.8f %-14.8f"%(b,lh/l0,l1/l0,l32/l0,mf,mi))
print()
print("  => if 2*ln(lam_0/lam_1) > -ln(lam_1/2/lam_0), the singlet sector's lightest")
print("     state is HEAVIER than the full gap => the gauge-invariant gap is LARGER.")
print()
print("  asymptotic: lam_j/lam_0 = 1 - c_j/beta  with")
for j in (0.5,1,1.5):
    cs=[]
    for b in (256,512,1024):
        cs.append((1-lam(j,b)/lam(0,b))*b)
    print("     j=%-4.1f : c_j = (1-lam_j/lam_0)*beta -> %s"%(j,np.round(cs,6)))
