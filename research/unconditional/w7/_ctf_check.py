import numpy as np
from scipy.special import gammaln
print("EST PEAK: 0.01 GB")
print("=== verify every constant in CONDITIONAL-THEOREM-FINAL.md ===")
ok=0;tot=0
def chk(n,v,r,tol=1e-9):
    global ok,tot; tot+=1
    g=abs(v-r)<=tol*max(1,abs(r)); ok+=g
    print("  %-38s %-20.12g %s"%(n,v,"OK" if g else "MISMATCH ref=%g"%r))
N=2;b0=11*N/(3*(4*np.pi)**2);b1=34*N**2/(3*(16*np.pi**2)**2)
chk("b0",b0,0.046438875836)
chk("b1",b1,1.817934357600e-3)
chk("b1/(2b0^2)",b1/(2*b0**2),51/121)
chk("c_req=1/(8b0)",1/(8*b0),2.691710291206)
chk("2 pi^2",2*np.pi**2,19.7392088022)
chk("c_req/(2pi^2)=3/22",(1/(8*b0))/(2*np.pi**2),3/22)
C=[(2*np.pi**(2*n)/np.exp(gammaln(2*n)))/(4*n) for n in range(1,60)]
r=[(2*C[i])**(i+1)/np.exp(gammaln(i+2)) for i in range(59)]
chk("max_n sigma_n/n! (A needed)",max(r),32.946288,1e-5)
chk("C_inf=1/4-1/pi^2",0.25-1/np.pi**2,0.148678816358)
print()
print("  AUDIT %d/%d"%(ok,tot))
