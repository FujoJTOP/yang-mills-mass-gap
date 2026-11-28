import numpy as np
print("EST PEAK: 0.01 GB")
# Test the sandwich  m <= a_k/k <= S   where  a_k := -ln( Gamma(k)/Gamma(0) ),
#   Gamma(k) = int e^{-k s} d nu(s),  m = inf supp nu,  S = sup supp nu
def make_measure(kind):
    if kind=="delta":   return np.array([1.5]), np.array([1.0])
    if kind=="uniform": s=np.linspace(0.8,2.4,20001); return s, np.ones_like(s)/len(s)
    if kind=="mixture": return np.array([0.7,1.4,2.6]), np.array([0.5,0.3,0.2])
    if kind=="twoscale":s=np.linspace(0.5,0.6,5001);  return s, np.ones_like(s)/len(s)
print("%-10s %-8s %-8s %-10s %-10s %-10s"%("measure","m","S","a_1","a_5/5","a_10/10"))
for kind in ("delta","uniform","mixture","twoscale"):
    s,w=make_measure(kind)
    m,S=s.min(),s.max()
    G0=np.sum(w)
    row=[]
    for k in (1,5,10):
        Gk=np.sum(w*np.exp(-k*s))
        row.append(-np.log(Gk/G0)/k)
    print("%-10s %-8.4f %-8.4f %-10.6f %-10.6f %-10.6f"%(kind,m,S,row[0],row[1],row[2]))
print()
print("check: is  m <= a_k/k <= S  always?  and does a_k/k -> S ?")
ok=True
for kind in ("delta","uniform","mixture","twoscale"):
    s,w=make_measure(kind); m,S=s.min(),s.max(); G0=np.sum(w)
    for k in (1,2,3,5,10,30,100):
        Gk=np.sum(w*np.exp(-k*s)); a=-np.log(Gk/G0)/k
        if not (m-1e-12 <= a <= S+1e-12): ok=False; print("  VIOLATION",kind,k,a,m,S)
print("  sandwich holds on all tested (measure,k):",ok)
print()
print("consequence:  a_1 = -ln(Gamma(1)/Gamma(0))  gives an UPPER bound on m:")
for kind in ("delta","uniform","mixture","twoscale"):
    s,w=make_measure(kind); m=s.min(); G0=np.sum(w); G1=np.sum(w*np.exp(-s))
    a1=-np.log(G1/G0)
    print("  %-10s m=%.4f  -ln(Gamma(1)/Gamma(0))=%.6f   m <= bound ? %s   gap=%.6f"%(kind,m,a1,m<=a1+1e-12,a1-m))
print()
print("=> the bound m <= a_1 is TIGHT only if the spectrum is concentrated (delta: gap=0);")
print("   spread measures give a large slack => a_1 alone cannot LOWER-bound m.")
