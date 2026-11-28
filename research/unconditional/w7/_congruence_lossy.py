import numpy as np
print("EST PEAK: 0.1 GB")
rng=np.random.default_rng(51)
print("=== Is the round-15 bound lossy? Compare  m >= m(K) - beta*range(V)  with the TRUE gap ===")
print("    (the bound uses ONLY scalar bounds on M^2: lambda_min(M^2)K <= KM^2 <= lambda_max(M^2)K)")
print()
print("%-6s %-14s %-14s %-14s %-14s"%("n","true m(MKM)","m(K)","beta*range(V)","bound"))
gaps=[]
for trial in range(8):
    n=int(rng.integers(4,8))
    X=rng.standard_normal((n,n)); K=X@X.T/n+0.5*np.eye(n); K=0.5*(K+K.T)
    Y=rng.standard_normal((n,n)); A=Y@Y.T/n+0.5*np.eye(n); A=0.5*(A+A.T)
    wA,V=np.linalg.eigh(A); wA=wA[::-1]; V=V[:,::-1]
    beta=2.0
    M=V@np.diag(np.exp(0.5*beta*wA))@V.T
    T=M@K@M
    wT=np.linalg.eigvalsh(T); wT=np.sort(wT)[::-1]
    m_true=np.log(wT[0]/wT[1])
    wK=np.linalg.eigvalsh(K); wK=np.sort(wK)[::-1]
    mK=np.log(wK[0]/wK[1])
    wM=np.linalg.eigvalsh(M)
    brange=beta*(wA[0]-wA[-1])
    bound=mK-brange
    gaps.append(m_true-bound)
    print("%-6d %-14.6f %-14.6f %-14.6f %-14.6f"%(n,m_true,mK,brange,bound))
print()
print("  mean loss (true m - bound) = %.4f  => the bound is far below the truth"%np.mean(gaps))
print()
print("=== KEY POINT: range(V) is EXTENSIVE and does NOT decrease under spatial blocking ===")
print("    V = sum_p P_p over the whole lattice => range(V) = O(volume), independent of the blocking scale.")
print("    => my round-15 'necessary condition range(V)=O(1/beta^2)' can NEVER be met by ANY blocking.")
print("    => it was an ARTIFACT of the crude scalar bound, not a real requirement.")
print()
print("=== what the bound actually loses: ===")
print("    it replaces M by [lambda_min(M), lambda_max(M)] * I  -- it throws away ALL of M's structure.")
print("    the dynamic range of M=e^{beta V/2} is e^{beta*range(V)/2}, which is extensive.")
print("    => any bound of the form  m >= m(K) - C*log(dynamic range)  will be extensive and vacuous.")
print()
print("=== so the correct statement (retract the 'necessary condition') ===")
print("    the congruence bound is structurally too lossy for extended systems;")
print("    it does NOT imply that the theory needs range(V_eff)=O(1/beta^2).")
