import numpy as np
print("EST PEAK: 0.01 GB")
print("="*80)
print("R49: ???? -- ????? ? ?? + ????")
print("  iteration: m_j^2 = b^2 m_{j-1}^2 (1-r_j)")
print("="*80)
def iterate(b,rs,m0):
    m2=m0*m0; out=[m2]
    for r in rs:
        m2*=b*b*(1-r); out.append(m2)
    return out
print("\n=== fork-2's numeric example: b=2, r=0.5 (x3), m_0=1 ===")
b=2.0; rs=[0.5,0.5,0.5]; m0=1.0
ms=iterate(b,rs,m0)
for j,m2 in enumerate(ms): print("   m_%d^2 = %.10f   m_%d = %.10f"%(j,m2,j,np.sqrt(m2)))
k=3; prod=np.prod([1-r for r in rs])
print("\n   prod(1-r) = %.10f   b^{2k} = %.10f"%(prod,b**(2*k)))
print("   CORRECT  m_0^2 = m_k^2/(b^{2k} prod) = %.10f"%(ms[k]/(b**(2*k)*prod)))
print("   WRONG(R47) m_0^2 = m_k^2 prod / b^{2k} = %.10f"%(ms[k]*prod/(b**(2*k))))
print("   fork-2 reported 1.0000000000 and 0.0156250000 -> matches CORRECT / WRONG respectively")
print()
print("=== now the self-consistency substitution b^k = 1/m_0 ===")
print("   start from CORRECT: m_0^2 = m_k^2/(b^{2k} prod)")
print("   set b^{2k} = 1/m_0^2  =>  m_0^2 = m_k^2 * m_0^2 / prod  =>  1 = m_k^2/prod  =>  m_k^2 = prod")
print()
print("   NUMERIC CHECK: choose m_0 so that b^k = 1/m_0 with b=2,k=3  =>  m_0 = 1/8")
m0=1/8; ms2=iterate(b,rs,m0)
print("     m_0=%.10f, m_3^2=%.10f, prod=%.10f  => m_3^2 == prod ? %s"%(m0,ms2[3],prod,abs(ms2[3]-prod)<1e-12))
print()
print("   fork-2's version: m_0^4 * prod = m_k^2  =>  m_0^2 = m_k/sqrt(prod)")
print("     with m_k=1, prod=0.9 -> m_0=%.10f ; prod=0.5 -> %.10f ; prod=0.1 -> %.10f"%(
       (1/np.sqrt(0.9))**0.5,(1/np.sqrt(0.5))**0.5,(1/np.sqrt(0.1))**0.5))
print("     but substituting correctly m_0 CANCELS; there is no m_0^4 at all.")
print()
print("=== summary of the three versions ===")
print("   CORRECT : m_0^2 = m_k^2/(b^{2k} prod) ;  substituting b^k=1/m_0 gives  m_k^2 = prod  (m_0 cancels)")
print("   MINE(R47): prod in NUMERATOR -- WRONG (fork-2 is right)")
print("   FORK-2   : m_0^4 prod = m_k^2 -- also WRONG (the substitution cancels m_0, not raises it to 4th)")
