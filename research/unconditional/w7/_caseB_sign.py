import numpy as np
print("EST PEAK: 0.01 GB")
print("=== SIGN of the case-(B) formula ===")
print()
print("  T|_P = e^{beta v1} (1 - sigma/(2 beta))")
print("  => the LARGEST eigenvalue corresponds to the SMALLEST sigma")
print("  => lambda_1 <-> sigma_min,  lambda_2 <-> sigma_max")
print()
print("  m = -ln(lambda_2/lambda_1) = -ln[ (1-sigma_max/(2b)) / (1-sigma_min/(2b)) ]")
print("    = +ln[ (1-sigma_min/(2b)) / (1-sigma_max/(2b)) ]")
print()
rng=np.random.default_rng(11)
n=6;d=2
v=np.array([0.10]*d+[0.05,0.0,-0.03,-0.06])
Q,_=np.linalg.qr(rng.standard_normal((n,n)))
S=rng.standard_normal((n,n)); S=0.5*(S+S.T)
P=Q[:,:d]
sig=np.sort(np.linalg.eigvalsh(P.T@S@P))   # ascending
smin,smax=sig[0],sig[-1]
print("  sigma_min=%.10f  sigma_max=%.10f"%(smin,smax))
for beta in (50.,200.,800.,3200.):
    Mf=Q@np.diag(np.exp(beta*v/2))@Q.T
    T=Mf@(np.eye(n)-S/(2*beta))@Mf
    ev=np.linalg.eigvalsh(T)[::-1]
    m_num=-np.log(ev[1]/ev[0])
    m_wrong=np.log((1-smax/(2*beta))/(1-smin/(2*beta)))      # what I wrote (descending sigma_1=max)
    m_right=np.log((1-smin/(2*beta))/(1-smax/(2*beta)))      # corrected
    print("  beta=%-7.0f m_num=%.14f  (my formula)=%.14f  (corrected)=%.14f"%(
        beta,m_num,m_wrong,m_right))
print()
print("  => my formula gives -m ; the corrected one matches m_num.")
print("  => the CONCLUSION m ~ (sigma_max-sigma_min)/(2 beta) -> 0 is UNCHANGED (both give |m|).")
