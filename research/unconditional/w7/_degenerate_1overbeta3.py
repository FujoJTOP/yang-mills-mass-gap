import numpy as np
from scipy.special import ive
print("EST PEAK: 0.01 GB")
rng=np.random.default_rng(31)
n=8; d=3
X=rng.standard_normal((n,n)); Uq=np.linalg.qr(X)[0]
w0=np.array([5.0]*d + list(rng.uniform(0.5,4.0,n-d)))
V=Uq@np.diag(w0)@Uq.T; V=0.5*(V+V.T)
Js=np.array([[int(rng.integers(0,7)) for _ in range(4)] for _ in range(n)])
S=np.array([sum(j*j+2*j for j in row) for row in Js],dtype=float)
wv,Uv=np.linalg.eigh(V); o=np.argsort(wv)[::-1]; wv=wv[o]; Uv=Uv[:,o]
vmax=wv[0]; wsh=wv-vmax                 # shifted: max = 0
P=Uv[:,:d]
print("  V top eigenvalues:",np.round(wv[:d],10),"   next:",round(wv[d],6))
print("  gap to next level = %.6f"%(wv[0]-wv[d]))
print()
print("%-9s %-20s %-20s %-18s"%("beta","m = ln(lam1/lam2)","ln(mu1/mu2) from P^T K P","diff"))
for beta in (10.0,50.0,200.0,1000.0,10000.0,1000000.0):
    t=np.array([ive(j+1,beta)/ive(1,beta) for j in range(7)])
    Kd=np.prod(t[Js],axis=1)
    K=np.diag(Kd)
    E=Uv@np.diag(np.exp(0.5*beta*wsh))@Uv.T   # shifted -> no overflow
    T=E@K@E
    ww=np.linalg.eigvalsh(T); ww=np.sort(ww)[::-1]
    m=np.log(ww[0]/ww[1])
    mu=np.sort(np.linalg.eigvalsh(P.T@K@P))[::-1]
    mred=np.log(mu[0]/mu[1])
    print("%-9.0f %-20.12e %-20.12e %-18.3e"%(beta,m,mred,abs(m-mred)))
print()
print("=== so is m*beta converging? ===")
print("%-9s %-18s"%("beta","m*beta"))
for beta in (10.0,50.0,200.0,1000.0,10000.0,1000000.0):
    t=np.array([ive(j+1,beta)/ive(1,beta) for j in range(7)])
    Kd=np.prod(t[Js],axis=1); K=np.diag(Kd)
    E=Uv@np.diag(np.exp(0.5*beta*wsh))@Uv.T
    ww=np.linalg.eigvalsh(E@K@E); ww=np.sort(ww)[::-1]
    print("%-9.0f %-18.10f"%(beta,np.log(ww[0]/ww[1])*beta))
print()
print("=== prediction from sigma = eig(P^T diag(S) P) ===")
M=P.T@np.diag(S)@P
sig=np.sort(np.linalg.eigvalsh(M))[::-1]
print("  sigma =",np.round(sig,10))
print("  mu_j ~ 1 - sigma_j/(2 beta) ; LARGEST mu corresponds to SMALLEST sigma")
print("  => m*beta -> (sigma_max - sigma_min)/2 = %.10f"%((sig[0]-sig[-1])/2))
