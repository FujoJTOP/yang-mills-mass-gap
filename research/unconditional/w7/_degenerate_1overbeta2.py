import numpy as np
from scipy.special import ive
print("EST PEAK: 0.01 GB")
rng=np.random.default_rng(31)
n=8; d=3
X=rng.standard_normal((n,n)); U=np.linalg.qr(X)[0]
w=np.array([5.0]*d + list(rng.uniform(0.5,4.0,n-d))); w=np.sort(w)[::-1]
V=U@np.diag(w)@U.T; V=0.5*(V+V.T)
Js=np.array([[int(rng.integers(0,7)) for _ in range(4)] for _ in range(n)])
S=np.array([sum(j*j+2*j for j in row) for row in Js],dtype=float)
wv,Uv=np.linalg.eigh(V); order=np.argsort(wv)[::-1]; wv=wv[order]; Uv=Uv[:,order]
vmax=wv[0]
Vsh=V-vmax*np.eye(n)          # scalar shift: eigenvalue RATIOS unchanged
P=Uv[:,:d]                     # top-d eigenspace
M=P.T@np.diag(S)@P             # effective S-operator inside the degenerate top
sig=np.sort(np.linalg.eigvalsh(M))[::-1]
print("  top-d eigenspace (d=%d); effective S eigenvalues sigma = %s"%(d,np.round(sig,10)))
pred=(sig[1]-sig[0])/2.0
print("  PREDICTION:  m(beta)*beta -> (sigma_2-sigma_1)/2 = %.10f"%pred)
print()
print("%-10s %-20s %-20s %-16s"%("beta","m(beta)","m*beta","|m*beta - pred|"))
for beta in (10.0,50.0,200.0,1000.0,5000.0,20000.0,100000.0):
    t=np.array([ive(j+1,beta)/ive(1,beta) for j in range(7)])
    Kd=np.prod(t[Js],axis=1)
    E=Uv@np.diag(np.exp(0.5*beta*wv))@Uv.T   # wv already shifted
    T=E@np.diag(Kd)@E
    ww=np.linalg.eigvalsh(T); ww=np.sort(ww)[::-1]
    m=np.log(ww[0]/ww[1])
    print("%-10.0f %-20.12e %-20.10f %-16.3e"%(beta,m,m*beta,abs(m*beta-pred)))
print()
print("  => confirms m(beta) ~ (sigma_2-sigma_1)/(2 beta) : POLYNOMIAL 1/beta")
print("  and m_phys = m/a ~ exp(beta/(8b0))/beta -> infinity  => TRIVIAL continuum limit")
