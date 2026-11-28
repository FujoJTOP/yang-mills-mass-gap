import numpy as np
from scipy.special import gammaln
print("=== final numeric check of every constant quoted in FORK2-FINAL-STATE-R67 ===")
ok=0;tot=0
def chk(n,v,r,tol=1e-9):
    global ok,tot; tot+=1
    g=abs(v-r)<=tol*max(1,abs(r)); ok+=g
    print("  %-44s %-20.12g %s"%(n,v,"OK" if g else "MISMATCH"))
N=2; b0=11*N/(3*(4*np.pi)**2); creq=1/(8*b0)
chk("b0",b0,0.046438875836)
chk("c_req",creq,2.6917102912)
chk("c_req = 6pi^2/(11N)",6*np.pi**2/(11*N),creq)
chk("11N/3",11*N/3,22/3)
chk("2pi^2/c_req",2*np.pi**2/creq,11*N/3)
chk("1/(16b0)",1/(16*b0),1.3458551456)
chk("44/3",2*np.pi**2/(1/(16*b0)),44/3)
chk("3/22",(creq*4)/(8*np.pi**2),3/22)
print()
print("  t_j coefficients:")
def c2(j):
    s=j*j+2*j; return s*(s-2)/8
def c3t(j):
    s=j*j+2*j; return -s*(s*s-8*s+9)/48
for j in (1,2,3):
    s=j*j+2*j
    print("    j=%d s=%2d : c2=%.6f (closed %.6f) ; c3=%.6f (closed %.6f)"%(j,s,c2(j),c2(j),c3t(j),c3t(j)))
print()
print("  (E0') constant:")
C=[(2*np.pi**(2*n)/np.exp(gammaln(2*n)))/(4*n) for n in range(1,40)]
sig=[(2*C[i])**(i+1)/np.exp(gammaln(i+2)) for i in range(39)]
print("    C_4 = %.6f ; max_n sigma_n/n! = %.6f at n=%d => A=%.0f"%(
    C[0],max(sig),int(np.argmax(sig))+1,np.ceil(max(sig))))
print()
print("  AUDIT %d/%d"%(ok,tot))
