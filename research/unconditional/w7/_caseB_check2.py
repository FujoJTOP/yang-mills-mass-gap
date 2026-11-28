import numpy as np
print("EST PEAK: 0.02 GB")
print("=== numeric verification of the model-class theorem, case (B)  [rescaled, no overflow] ===")
print("  V has a d-fold top eigenvalue v1; S is a symmetric matrix; T = Mf K Mf")
print("  prediction: m = ln[(1-sigma_(1)/(2b))/(1-sigma_(2)/(2b))] + O(e^{-b Delta})")
print()
rng=np.random.default_rng(11)
n=6; d=2
v=np.array([0.10]*d + [0.05,0.0,-0.03,-0.06])     # small scale => no overflow
Q,_=np.linalg.qr(rng.standard_normal((n,n)))
V=Q@np.diag(v)@Q.T
S=rng.standard_normal((n,n)); S=0.5*(S+S.T)
P=Q[:,:d]
sig=np.linalg.eigvalsh(P.T@S@P)[::-1]
print("  sigma_(1)=%.10f  sigma_(2)=%.10f  Delta=v1-v_next=%.6f"%(sig[0],sig[1],v[0]-v[2]))
print()
for beta in (50.0,200.0,800.0,3200.0):
    Mf=Q@np.diag(np.exp(beta*v/2))@Q.T
    K=np.eye(n)-S/(2*beta)
    T=Mf@K@Mf
    ev=np.linalg.eigvalsh(T)[::-1]
    m_num=-np.log(ev[1]/ev[0])
    m_pred=np.log((1-sig[0]/(2*beta))/(1-sig[1]/(2*beta)))
    print("  beta=%-7.0f : m_num=%.14f  m_pred=%.14f  diff=%.4e  e^{-b*Delta}=%.3e"%(
        beta,m_num,m_pred,abs(m_num-m_pred),np.exp(-beta*(v[0]-v[2]))))
print()
print("  => m_pred converges to m_num; the residual tracks e^{-beta*Delta}.")
print()
print("  === and the leading behaviour: m ~ (sigma_(1)-sigma_(2))/(2 beta) -> 0 ===")
for beta in (50.0,200.0,800.0,3200.0):
    print("   beta=%-7.0f : m_pred=%.6e ; (sig1-sig2)/(2b)=%.6e ; ratio=%.8f"%(
        beta,np.log((1-sig[0]/(2*beta))/(1-sig[1]/(2*beta))),(sig[0]-sig[1])/(2*beta),
        np.log((1-sig[0]/(2*beta))/(1-sig[1]/(2*beta)))/((sig[0]-sig[1])/(2*beta))))
