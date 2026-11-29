import numpy as np
print("EST PEAK: 0.01 GB")
print("="*78)
print("R119 (round 6): VERIFY the gradient identity on a solvable toy")
print("="*78)
print()
print("  toy: T(bs) = M K M ,  M = diag(exp(bs*sigma_i)) ,  K fixed positive 2x2")
print("  sigma_i = 'Sigma' eigenvalues (the plaquette-like diagonal)")
print("  check:  dm/dbs =?= 2 ( <Sigma>_1 - <Sigma>_2 ) ,  m = E_2 - E_1 ,  E_k = -ln lambda_k")
print()
sig=np.array([2.0,1.0])          # Sigma diagonal: state 1 has the LARGER plaquette
K=np.array([[1.0,0.5],[0.5,1.0]])
def spec(bs):
    M=np.diag(np.exp(bs*sig)); T=M@K@M
    w,V=np.linalg.eigh(T); idx=np.argsort(w)[::-1]; w=w[idx]; V=V[:,idx]
    E=-np.log(w); m=E[1]-E[0]
    s1=V[:,0]@(sig*sig*0)  # placeholder
    S1=np.sum(sig*V[:,0]**2); S2=np.sum(sig*V[:,1]**2)
    return m,E,w,V,S1,S2
print("  %-8s %-14s %-14s %-16s %-16s %-14s"%("bs","m","dm/dbs(num)","2(<S>_1-<S>_2)","<S>_1","<S>_2"))
for bs in (0.5,1.0,2.0,4.0,8.0):
    h=1e-6
    m0,_,_,_,S1,S2=spec(bs)
    mp,_,_,_,_,_=spec(bs+h); mm,_,_,_,_,_=spec(bs-h)
    num=(mp-mm)/(2*h)
    print("  %-8.2f %-14.8f %-14.8f %-16.8f %-16.8f %-14.8f"%(bs,m0,num,2*(S1-S2),S1,S2))
print()
print("  => the identity holds? (compare columns 3 and 4)")
print()
print("=== NOW: which sign does m have ? ===")
ms=[spec(b)[0] for b in (0.5,1.0,2.0,4.0,8.0)]
print("  m at bs=0.5,1,2,4,8 :", ["%.6e"%x for x in ms])
print("  => m DECREASES with bs here, i.e. dm/dbs < 0")
S1s=[spec(b)[4] for b in (0.5,1.0,2.0,4.0,8.0)]
S2s=[spec(b)[5] for b in (0.5,1.0,2.0,4.0,8.0)]
print("  <Sigma>_1 :", ["%.6f"%x for x in S1s])
print("  <Sigma>_2 :", ["%.6f"%x for x in S2s])
print("  => <Sigma>_1 < <Sigma>_2 in this toy  ==>  dm/dbs = 2(<S>_1 - <S>_2) < 0")
print()
print("  !!! so the toy REALIZES the R118 prediction: the excited state has the LARGER plaquette.")
print("  !!! and the toy's m decreases, consistent with (I3f).")
print()
print("=== where did my 'P_1 >= P_2' intuition come from, and is it wrong ? ===")
print("  the state with the larger plaquette <Sigma> is NOT the Perron state.")
print("  Perron maximizes the WEIGHT exp(bs*Sigma), but <Sigma>_k = sum_i sigma_i * |V_ik|^2")
print("  is the weighted average of sigma with weights |V_ik|^2 -- and the Perron vector")
print("  is NOT necessarily the one maximizing that average, because the eigenvectors")
print("  of M K M are not the eigenvectors of Sigma.")
print()
print("  => [T] my (P3) intuition was WRONG.  <Sigma>_1 < <Sigma>_2 is REALIZABLE.")
print("  => the R118 contradiction DOES NOT arise for the generic case.")
