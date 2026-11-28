import numpy as np
print("EST PEAK: 0.01 GB")
print("=== redo the substitution carefully (my previous message had a slip) ===")
print()
print("  iteration:  m_k^2 = b^{2k} m_0^2 prod(1-r_j)          [A]")
print("  substitution: b^k = 1/m_0  =>  b^{2k} = 1/m_0^2       [B]")
print()
print("  put [B] into [A]:   m_k^2 = (1/m_0^2) m_0^2 prod = prod")
print()
print("  =>  m_k^2 = prod(1-r_j)     <-- m_0 CANCELS ENTIRELY")
print()
print("  fork4 wrote:  m_0^2 = m_k^2 prod/b^{2k}  then substituted -> m_0^4 = m_k^2 prod   WRONG")
print("  I wrote:      m_0^2 = m_k^2/(b^{2k} prod) then substituted -> m_0^4 prod = m_k^2   ALSO WRONG")
print("  both made the same error: they treated m_0 as if it did not cancel.")
print()
print("  === numeric confirmation ===")
b=2.0
for (m0,rs) in ((0.25,[0.5,0.5]),(0.5,[0.3,0.4]),(0.125,[0.2,0.3,0.5])):
    k=int(round(np.log(1/m0)/np.log(b)))
    m=m0
    for r in rs[:k]:
        m=np.sqrt(b**2*m**2*(1-r))
    prod=np.prod([1-r for r in rs[:k]])
    print("  m_0=%-8.4f b=%g k=%d prod=%.10f  m_k^2=%.10f  equal? %s   b^k*m_0=%.10f"%(
        m0,b,k,prod,m**2,abs(m**2-prod)<1e-12,b**k*m0))
print()
print("  => m_k^2 == prod EXACTLY.  The 'self-reference' is a TAUTOLOGY:")
print("     [A] already says m_k^2 = b^{2k}m_0^2 prod ; substituting b^k=1/m_0 gives m_k^2=prod.")
print("     No constraint on m_0 is obtained.  fork4's ?3 must be retracted.")
