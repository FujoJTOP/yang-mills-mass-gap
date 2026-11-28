import numpy as np
print("EST PEAK: 0.01 GB")
print("=== convergence RATE of m_eff(k) -> m  is the SECOND GAP of nu  (first state above m) ===")
print("  claim:  m_eff(k) - m  ~  C * exp(-Delta * k),  Delta = (second smallest support point) - m")
print()
def eff(s,w,K=40):
    G0=np.sum(w); G=np.array([np.sum(w*np.exp(-k*s)) for k in range(0,K+1)])
    a=-np.log(G/G0); return a[1:]-a[:-1]
cases={
 "two {0.2,2.0}":(np.array([0.2,2.0]),np.array([.5,.5])),
 "two {0.5,1.5} w(1,2)":(np.array([0.5,1.5]),np.array([1.0,2.0])),
 "three {0.3,1.1,2.5}":(np.array([0.3,1.1,2.5]),np.array([.5,.3,.2])),
 "delta{1.2} (no second point)":(np.array([1.2]),np.array([1.0])),
}
for name,(s,w) in cases.items():
    e=eff(s,w); m=s.min()
    print("  [%s]  m=%.4f"%(name,m))
    if len(s)==1:
        print("      m_eff(k)-m : all zero (single delta) ->",np.max(np.abs(e-m)))
        continue
    Delta=s[1]-s[0]
    d=e-m
    # estimate Delta from d(10)/d(20)
    ratio=d[19]/d[9] if d[9]>0 else np.nan
    est=-np.log(ratio)/10 if ratio>0 else np.nan
    print("      second point=%.2f  Delta(known)=%.4f  Delta(estimated from d(20)/d(10))=%.4f"%(s[1],Delta,est))
    print("      k=10: m_eff-m=%.6e ; k=20: %.6e ; ratio=%.6f ; exp(-Delta*10)=%.6e"%(d[9],d[19],ratio,np.exp(-Delta*10)))
print()
print("=== 1D QFT expectation: spectrum is {0} U {m} U [2m,inf)  =>  Delta = m ===")
print("  => m_eff(k) - m  <=  C * exp(-m k)   (two-particle threshold dominates)")
print("  => this ties the convergence rate to the mass gap itself (self-consistent, not a clean lower bound)")
print()
print("=== numerical check on a 2-state vs 3-state mixture: Delta = s_2 - s_1 ===")
for s,w in [(np.array([0.4,1.4]),np.array([.5,.5])),
            (np.array([0.4,1.4,3.0]),np.array([.5,.3,.2]))]:
    e=eff(s,w); d=e-s.min(); Delta=s[1]-s[0]
    est=-np.log(d[29]/d[19])/10
    print("  s=%s Delta=%.3f  estimated=%.3f  rel.err=%.2e"%(s,Delta,est,abs(est-Delta)/Delta))
