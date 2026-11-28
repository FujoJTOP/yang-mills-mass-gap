import numpy as np
print("EST PEAK: 0.02 GB")
print("=== numeric verification of the model-class theorem, case (B) ===")
print("  claim: if the top eigenvalue v1 of V has multiplicity d>=2, then")
print("     m = ln[ (1 - sigma_(1)/(2 beta)) / (1 - sigma_(2)/(2 beta)) ] + O(e^{-beta Delta})")
print("  where sigma_(j) = eigenvalues of  P^T S P |_P  (P = top eigenspace of V)")
print()
rng=np.random.default_rng(11)
for trial in range(4):
    n=6; d=2
    # V: d-fold top eigenvalue v1, then a gap
    v=np.array([3.0]*d + [1.0,0.5,-0.2,-1.0])
    Q,_=np.linalg.qr(rng.standard_normal((n,n)))
    V=Q@np.diag(v)@Q.T
    S=rng.standard_normal((n,n)); S=0.5*(S+S.T)
    P=Q[:,:d]                      # top eigenspace
    M=P.T@S@P
    sig=np.linalg.eigvalsh(M)[::-1]
    for beta in (50.0,200.0,800.0):
        Mf=Q@np.diag(np.exp(beta*v/2))@Q.T
        K=np.eye(n)-S/(2*beta)
        T=Mf@K@Mf
        ev=np.linalg.eigvalsh(T)[::-1]
        m_num=-np.log(ev[1]/ev[0])
        m_pred=np.log((1-sig[0]/(2*beta))/(1-sig[1]/(2*beta)))
        print("  trial %d beta=%-6.0f : m_num=%.12f  m_pred=%.12f  diff=%.3e"%(
            trial,beta,m_num,m_pred,abs(m_num-m_pred)))
    print()
print("  === and the O(e^{-beta Delta}) correction: diff should shrink like e^{-beta*Delta} ===")
print("  (Delta = v1 - v2_next = 3.0-1.0 = 2.0)")
for beta in (50.,200.,800.,3200.):
    Mf=Q@np.diag(np.exp(beta*v/2))@Q.T; K=np.eye(n)-S/(2*beta); T=Mf@K@Mf
    ev=np.linalg.eigvalsh(T)[::-1]
    m_num=-np.log(ev[1]/ev[0]); m_pred=np.log((1-sig[0]/(2*beta))/(1-sig[1]/(2*beta)))
    print("   beta=%-7.0f diff=%.4e   e^{-2 beta}=%.3e   ratio=%.4f"%(beta,abs(m_num-m_pred),np.exp(-2*beta),abs(m_num-m_pred)/np.exp(-2*beta)))
