import numpy as np
rng=np.random.default_rng(41)
print("EST PEAK: 0.1 GB")
print("=== TEST: for K,M > 0 symmetric,  lam2(MKM)/lam1(MKM) <= [lam2(K)/lam1(K)] * [lmax(M)/lmin(M)]^2 ? ===")
print("    proof sketch: MKM = M(KM) ~ KM^2 ; KM^2 <= lmax(M^2) K and KM^2 >= lmin(M^2) K")
viol=0; tot=0; margins=[]
for trial in range(60):
    n=int(rng.integers(3,9))
    X=rng.standard_normal((n,n)); A=X@X.T/n+0.3*np.eye(n); A=0.5*(A+A.T)
    Y=rng.standard_normal((n,n)); B=Y@Y.T/n+0.3*np.eye(n); B=0.5*(B+B.T)
    wK=np.linalg.eigvalsh(A); wK=np.sort(wK)[::-1]
    Y2=rng.standard_normal((n,n)); C=Y2@Y2.T/n+0.3*np.eye(n); C=0.5*(C+C.T)
    M=np.linalg.cholesky(C)@np.linalg.cholesky(C).T + 0.1*np.eye(n)   # positive definite, non-diagonal
    T=M@A@M
    wT=np.linalg.eigvalsh(T); wT=np.sort(wT)[::-1]
    lmaxM=np.linalg.eigvalsh(M)[-1]; lminM=np.linalg.eigvalsh(M)[0]
    lhs=wT[1]/wT[0]
    rhs=(wK[1]/wK[0])*(lmaxM/lminM)**2
    tot+=1; margins.append(rhs-lhs)
    if lhs>rhs+1e-10: viol+=1
print("  trials=%d  violations=%d"%(tot,viol))
print("  margin (rhs-lhs): min=%.3e median=%.3e max=%.3e"%(min(margins),float(np.median(margins)),max(margins)))
print()
print("=== also test with K and M having WIDE spectra (like gauge theory: K in [e^-2,1], M=e^{bV}) ===")
viol=0; tot=0
for trial in range(40):
    n=6
    X=rng.standard_normal((n,n)); A=0.5*(X+X.T)
    wA=np.sort(np.linalg.eigvalsh(A))[::-1]
    wK=np.exp(-np.abs(rng.standard_normal(n))*2.0); wK=np.sort(wK)[::-1]
    Vw=np.sort(rng.uniform(0,5,n))[::-1]
    U=np.linalg.qr(rng.standard_normal((n,n)))[0]
    K=U@np.diag(wK)@U.T; K=0.5*(K+K.T)
    for beta in (0.5,2.0,5.0):
        M=U@np.diag(np.exp(0.5*beta*Vw))@U.T; M=0.5*(M+M.T)
        T=M@K@M
        wT=np.linalg.eigvalsh(T); wT=np.sort(wT)[::-1]
        wKk=np.linalg.eigvalsh(K); wKk=np.sort(wKk)[::-1]
        lhs=wT[1]/wT[0]; rhs=(wKk[1]/wKk[0])*np.exp(2*beta*(Vw[0]-Vw[-1])/2)
        tot+=1
        if lhs>rhs+1e-10: viol+=1
print("  trials=%d  violations=%d  (wide-spectrum case)"%(tot,viol))
print()
print("=== how vacuous is it for the toy model scale? ===")
from scipy.special import ive
for beta in (1.0,2.0,3.0):
    t=ive(2,beta)/ive(1,beta)
    mK=4*np.log(1.0/t)          # K = otimes^4 K1, top ratio I2/I1 = t
    Wmax=5.0311                  # jm=6 V top
    Vrange=Wmax                  # V in [0, Wmax]
    bound=mK-beta*(Vrange)
    print("  beta=%.1f : mK=4ln(I1/I2)=%.4f  beta*range(V)=%.4f  =>  m >= %.4f  (vacuous? %s)"%(
        beta,mK,beta*Vrange,bound,"YES" if bound<0 else "no"))
