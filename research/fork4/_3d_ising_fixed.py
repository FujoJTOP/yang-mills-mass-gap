import numpy as np
print("EST PEAK: 0.1 GB")
print("="*78)
print("R177b (round 4, fixed): tau from the ODD parity sector ; M with a small field")
print("="*78)
print()
Ns=4
states=np.array([[1 if (m>>i)&1 else -1 for i in range(Ns)] for m in range(2**Ns)],dtype=float)
bonds=[(0,1),(1,3),(3,2),(2,0)]
EL=np.array([sum(s[a]*s[b] for a,b in bonds) for s in states])
# parity: s -> -s  <=>  index m -> (2^Ns - 1) ^ m
perm=np.array([((2**Ns-1)^m) for m in range(2**Ns)])
def build(K,h):
    T=np.zeros((2**Ns,2**Ns))
    for a in range(2**Ns):
        for b in range(2**Ns):
            T[a,b]=np.exp(K*EL[a]/2+K*EL[b]/2+K*np.dot(states[a],states[b])+h*states[a].sum()/2+h*states[b].sum()/2)
    return T
print("  [T] tau = -ln(lambda_max(odd sector)/lambda_max(even sector))")
print("  %-6s %-14s %-14s %-16s"%("K","lam_even","lam_odd","tau"))
for K in (0.2,0.3,0.4,0.5,0.6,0.8):
    T=build(K,0.0); T=(T+T.T)/2
    w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    ev=[]; od=[]
    for k in range(len(w)):
        v=V[:,k]
        if np.linalg.norm(v-v[perm])<np.linalg.norm(v+v[perm]): ev.append(w[k])
        else: od.append(w[k])
    le=max(ev); lo=max(od) if od else np.nan
    print("  %-6.2f %-14.6e %-14.6e %-16.6f"%(K,le,lo,-np.log(lo/le)))
print()
print("  === M with a small field ===")
print("  %-6s %-8s %-16s"%("K","h","M=<sum s>"))
for K in (0.3,0.4,0.5,0.6):
    for h in (1e-3,1e-4):
        T=build(K,h); T=(T+T.T)/2
        w,V=np.linalg.eigh(T); k=np.argmax(w)
        v=V[:,k]; p=v*v; p=p/p.sum()
        M=np.sum(p*states.sum(axis=1))
        print("  %-6.2f %-8.0e %-16.8f"%(K,h,M))
print()
print("  => tau is the parity-sector gap (exact, no field needed).")
print("     M needs the field limit; h=1e-4 is already saturated if M is h-independent.")
