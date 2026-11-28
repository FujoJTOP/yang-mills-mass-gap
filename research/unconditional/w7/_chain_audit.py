import numpy as np
from scipy.special import ive, gammaln
print("="*72)
print("CHAIN NUMERICAL AUDIT  (fork2, round 82)")
print("="*72)
ok=0; tot=0
def chk(name,val,ref,tol=1e-9):
    global ok,tot
    tot+=1
    good=abs(val-ref)<=tol*max(1,abs(ref))
    if good: ok+=1
    print("  %-46s %-22.12g %s"%(name,val,"OK" if good else "MISMATCH ref=%g"%ref))
print()
print("[1] SU(2) beta-function constants")
b0=11*2/(3*(4*np.pi)**2); chk("b0 = 11N/(3(4pi)^2), N=2",b0,0.046438875836,1e-12)
chk("b0 alt = 11N/(48 pi^2)",11*2/(48*np.pi**2),b0,1e-14)
creq=1/(8*b0); chk("c_req = 1/(8 b0)",creq,2.6917102912,1e-11)
chk("c_req closed form = 6 pi^2/(11N)",6*np.pi**2/22,creq,1e-14)
print()
print("[2] topological-object constants")
chk("S_inst/beta = 2 pi^2",2*np.pi**2,19.739209,1e-8)
chk("S_inst/(c_req beta) = 22/3",2*np.pi**2/creq,22/3,1e-12)
chk("sphaleron S/beta = (2/3)pi^2",(2/3)*np.pi**2,6.579736,1e-7)
chk("k needed = 2 pi^2/c_req = 11N/3",2*np.pi**2/creq,11*2/3,1e-12)
chk("Cheeger 1/(16 b0)",1/(16*b0),1.3458551456,1e-11)
chk("Cheeger k = 44/3",2*np.pi**2/(1/(16*b0)),44/3,1e-12)
print()
print("[3] Bogomolny ratio")
chk("S_req/S_min = 3/22",(creq*4)/(8*np.pi**2),3/22,1e-14)
print()
print("[4] t_j expansion coefficients  (t_j = I_{j+1}/I_1, s_j=j^2+2j)")
def c2(j):
    s=j*j+2*j; return s*(s-2)/8
def c3(j):
    s=j*j+2*j; return -s*(s*s-8*s+9)/48
for j in (1,2,3):
    s=j*j+2*j
    bt=1e6
    tj=ive(j+1,bt)/ive(1,bt)
    m2=(tj-1+s/(2*bt))*bt**2
    chk("c2(j=%d) numeric vs closed"%j,m2,c2(j),1e-2)
print()
print("[5] (E0') constants")
def C4n(n):
    # C_{4n} = int_{R^{4n}} (1+|x|)^{-(4n+1)} dx = |S^{4n-1}| / (4n)  (beta-function)
    # volume of unit sphere S^{d-1} = 2 pi^{d/2}/Gamma(d/2)
    d=4*n
    return 2*np.pi**(d/2)/np.exp(gammaln(d/2))/d
for n in (1,3,5,8,12):
    print("   n=%-3d C_{4n} = %-14.6e   sigma_n=(2C)^n = %-14.4e   n! = %-14.4e"%(n,C4n(n),(2*C4n(n))**n,np.exp(gammaln(n+1))))
print()
ratios=[(2*C4n(n))**n/np.exp(gammaln(n+1)) for n in range(1,30)]
print("   max_n sigma_n/n! = %.6e  at n=%d   => A=5500 sufficient? %s"%(max(ratios),int(np.argmax(ratios)+1),max(ratios)<=5500))
tot+=1
if max(ratios)<=5500: ok+=1
print()
print("="*72)
print("AUDIT: %d/%d passed"%(ok,tot))
print("="*72)
