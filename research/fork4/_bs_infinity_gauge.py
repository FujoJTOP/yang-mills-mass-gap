import numpy as np
print("EST PEAK: 0.02 GB")
print("="*78)
print("R135 (round 29): the beta_s -> infinity limit on an exactly diagonalisable gauge model")
print("="*78)
print()
print("  model: 2x2 periodic Z_2 gauge theory. 8 links, 4 plaquettes.")
print("         Sigma = sum_p chi_p , chi_p = product of the 4 links around p  in {+1,-1}")
print("         M_f = exp(bs * Sigma)   (DIAGONAL in the link basis)")
print("         K(l,l') = prod_{links} exp(bt * l_link * l'_link)  (link overlap kernel)")
print("         T = M_f K M_f")
print()
L=2
# enumerate links: horizontal (x,y,mu=0) and vertical (mu=1)
links=[(x,y,mu) for x in range(L) for y in range(L) for mu in (0,1)]
idx={l:i for i,l in enumerate(links)}
plaqs=[(x,y) for x in range(L) for y in range(L)]
def plaq_val(cfg,p):
    x,y=p
    # links around the plaquette (x,y): (x,y,0),(x+1,y,1),(x,y+1,0),(x,y,1)  with Z2 signs
    a=cfg[idx[((x)%L,(y)%L,0)]]
    b=cfg[idx[((x+1)%L,(y)%L,1)]]
    c=cfg[idx[((x)%L,(y+1)%L,0)]]
    dd=cfg[idx[((x)%L,(y)%L,1)]]
    return a*b*c*dd
cfgs=[np.array([1 if (m>>i)&1 else -1 for i in range(len(links))]) for m in range(2**len(links))]
N=len(cfgs)
Sigma=np.array([sum(plaq_val(c,p) for p in plaqs) for c in cfgs],dtype=float)
print("  number of configurations: %d ; Sigma values: %s"%(N,sorted(set(Sigma.tolist()))))
print()
def build(bs,bt):
    Mf=np.diag(np.exp(bs*Sigma))
    # K as product over links of exp(bt * l*l')
    Kloc=np.exp(bt*np.array([[1.0,-1.0],[-1.0,1.0]]))  # rows l=+1,-1 ; cols l'=+1,-1 -> exp(bt*l*l')
    cols=[]
    for c in cfgs:
        v=np.ones(N)
        for i,l in enumerate(links):
            # operator exp(bt * l_i * l'_i) acting on the i-th factor
            op=np.zeros((N,N))
            for j,c2 in enumerate(cfgs):
                if np.all(c2[:i]==c[:i]) and np.all(c2[i+1:]==c[i+1:]):
                    op[j,j]=0
            # simpler: apply as a diagonal-times-shift in the i-th coordinate
            cols.append(None)
        break
    # direct construction: K = prod_i (I + sinh? ) -- use the explicit form
    K=np.zeros((N,N))
    for a in range(N):
        for b in range(N):
            s=0.0
            for i in range(len(links)):
                s+=bt*cfgs[a][i]*cfgs[b][i]
            K[a,b]=np.exp(s)
    return Mf@K@Mf
print("  %-8s %-8s %-14s %-14s %-14s"%("bs","bt","m(T)","-ln tanh(bt)","diff"))
for bt in (0.5,1.0,2.0):
    for bs in (0.5,1.0,2.0,4.0,8.0):
        T=build(bs,bt); T=(T+T.T)/2
        w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
        m=-np.log(w[1]/w[0])
        pred=-np.log(np.tanh(bt))
        print("  %-8.1f %-8.1f %-14.6f %-14.6f %-14.3e"%(bs,bt,m,pred,m-pred))
    print()
print("  => does m approach -ln tanh(bt) as bs grows ?  (data-driven, R4)")
