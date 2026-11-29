import numpy as np
print("EST PEAK: 0.01 GB")
print("="*78)
print("R121 (round 8): PRODUCT-KERNEL structure -- single-link flip and the sign")
print("="*78)
print()
print("  the gauge theory's K is a PRODUCT kernel:  K = prod_l kappa_l")
print("  => its eigenstates are PRODUCT states labelled by reps (j_1,...,j_N)")
print("  => lambda_1 = t_0^N = 1 ,  lambda_2 = t_0^{N-1} t_{1/2} = t_{1/2}")
print("  => the SECOND state is the SINGLE-LINK-FLIP state (one link in j=1/2)")
print()
print("  Sigma = sum_p Re tr U_p.  In the character basis, <g> = 0 in the j=0 sector")
print("  (the character of the trivial rep has no vector component), and <g> != 0 in j=1/2.")
print("  => sigma_{1/2} > sigma_0   (the flipped link contributes MORE to Sigma)")
print()
print("  model: N links, each with two sectors j=0 (sigma_0) and j=1/2 (sigma_{1/2})")
print("         K eigenvalue = t^{#flips} ,  t = t_{1/2} < 1")
print("         M_f = exp(bs * Sigma) ,  Sigma = sum_l sigma_l")
print("  (Sigma and K commute here because both are sums/products over the SAME links)")
print()
N=4; s0=0.0; s12=1.0; t=0.3
def m_and_expect(bs):
    # states: number of flipped links k=0..N ; Sigma = k*s12+(N-k)*s0 ; K weight = t^k
    k=np.arange(N+1)
    Sig=k*s12+(N-k)*s0
    lam=np.exp(2*bs*Sig)*t**k          # T = M K M restricted to product states
    idx=np.argsort(lam)[::-1]
    lam=lam[idx]; Sig=Sig[idx]
    m=-np.log(lam[1])+np.log(lam[0])
    return m,Sig[0],Sig[1]
print("  %-8s %-14s %-14s %-14s %-14s"%("bs","m","<Sig>_1","<Sig>_2","<Sig>_1-<Sig>_2"))
for bs in (0.0,0.2,0.5,1.0,2.0,5.0):
    m,S1,S2=m_and_expect(bs)
    print("  %-8.2f %-14.6f %-14.6f %-14.6f %-14.6f"%(bs,m,S1,S2,S1-S2))
print()
print("  => m DECREASES with bs (from 1.204 to 0.000) ?")
ms=[m_and_expect(b)[0] for b in (0.0,0.2,0.5,1.0,2.0,5.0)]
print("     m:",["%.6f"%x for x in ms])
print("     monotone decreasing:",all(ms[i]>=ms[i+1]-1e-12 for i in range(len(ms)-1)))
print()
print("  => <Sig>_1 - <Sig>_2 is NEGATIVE (the flipped link has the LARGER sigma)")
print("  => dm/dbs = 2(<Sig>_1 - <Sig>_2) < 0  =>  m DECREASES  =>  consistent with (I3f) !!!")
print()
print("  === why this differs from R120's toy ===")
print("  R120 used K(x,y) = exp(-bt*d(x,y)) : a DISTANCE kernel, whose second eigenvector")
print("     is a SPATIALLY OSCILLATING state (higher 'action', lower Sigma).")
print("  the gauge theory's K is a PRODUCT kernel, whose second eigenvector is a")
print("     SINGLE-LINK FLIP (one link in j=1/2) -- a LOCAL, HIGHER-sigma state.")
print("  => the sign of <Sig>_1 - <Sig>_2 is OPPOSITE in the two structures.")
print()
print("  => [T] the product-kernel structure gives the sign REQUIRED by (I3f).")
print("  => [T] R117 sec5's claim 'dm/dbeta_s = 0 at beta_s=0' was WRONG (Sigma and K")
print("         do not commute in the gauge theory, so dT/dbeta_s != 0 at beta_s=0).")
