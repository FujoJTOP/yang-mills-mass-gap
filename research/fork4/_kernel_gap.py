import numpy as np, io, sys
from scipy.integrate import quad
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.1 GB")
print("="*78)
print("R189 (round 87): the product-kernel structure of K -- EXACT, volume-independent gap")
print("="*78)
print()
print("  K(g,g') = prod_ell e^{beta_t c_ell},  c = (1/2) tr(g^dag g').")
print("  K is a TENSOR PRODUCT of one-link kernels k(x,y) = e^{beta_t c(x,y)}.")
print("  => spec(K) = products of spec(k)  =>  lambda_2(K)/lambda_1(K) = lam_1/lam_0")
print("     where lam_0 > lam_1 > ... are the one-link eigenvalues.  VOLUME-INDEPENDENT.")
print()
print("  For SU(2), k is a CLASS function => Peter-Weyl: eigenfunctions D^j, eigenvalues")
print("     lam_j = (1/d_j) * int dg  e^{beta_t cos(theta/2)} chi_j(theta),   d_j = 2j+1")
print("     chi_j(theta) = sin((j+1/2)theta)/sin(theta/2)")
print()
def chars(theta, j):
    if abs(np.sin(theta/2))<1e-12:
        return 2*j+1.0
    return np.sin((j+0.5)*theta)/np.sin(theta/2)
def haar_norm():
    # int_0^{2pi} sin^2(theta/2) dtheta * 4pi  ; normalize to 1
    s,_=quad(lambda t: np.sin(t/2)**2, 0, 2*np.pi)
    return 1.0/(s*4*np.pi)
NORM=haar_norm()
def lam(j,beta):
    f=lambda t: np.sin(t/2)**2*4*np.pi*NORM*np.exp(beta*np.cos(t/2))*chars(t,j)
    v,_=quad(f,0,2*np.pi,limit=400)
    return v/(2*j+1.0)
print("  --- check beta=0 : lam_0 = 1, lam_j = 0 for j>0 (characters orthogonal) ---")
for j in (0,0.5,1,1.5):
    print("    j=%-4.1f  lam_j(0) = % .10e"%(j,lam(j,0.0)))
print()
print("  --- one-link eigenvalues and the EXACT gap m(K) = -ln(lam_1/lam_0) ---")
print("  %-8s %-14s %-14s %-14s %-14s"%("beta_t","lam_0","lam_1/2","lam_1","m(K)"))
for beta in (0.5,1.0,2.0,3.0,4.0):
    l0=lam(0,beta); lh=lam(0.5,beta); l1=lam(1,beta)
    print("  %-8.1f %-14.8f %-14.8f %-14.8f %-14.8f"%(beta,l0,lh/l0,l1/l0,-np.log(lh/l0)))
print()
print("  R116 says m(0,beta_t) = -ln t_{1/2}(beta_t)  --  so t_{1/2} should BE lam_1/2/lam_0.")
print("  => if the numbers above are positive and volume-free, the product-kernel")
print("     structure reproduces R116 EXACTLY and gives a volume-independent gap.")
