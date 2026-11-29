import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R137 diagnostic: why do R136 and R137 disagree on the Sigma spectrum ?")
print("="*78)
print()
Lx=Ly=2
links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
idx={l:i for i,l in enumerate(links)}
n=len(links)
print("  links:",links)
print("  n =",n)
def plaq_links(x,y):
    # standard: U_{x,0} U_{x+1,1} U_{x,y+1,0}^{-1} U_{x,y,1}^{-1}
    a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]; c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
    return a,b,c,d
for x in range(Lx):
    for y in range(Ly):
        print("  plaquette (%d,%d) links:"%(x,y),plaq_links(x,y))
print()
cfgs=np.array([[1 if (m>>i)&1 else -1 for i in range(n)] for m in range(2**n)],dtype=float)
for x in range(Lx):
    for y in range(Ly):
        a,b,c,d=plaq_links(x,y)
        vals=cfgs[:,a]*cfgs[:,b]*cfgs[:,c]*cfgs[:,d]
        print("  plaquette (%d,%d): values %s  (all equal to +1 on %d of %d configs)"%(x,y,sorted(set(vals.tolist())),int((vals==1).sum()),len(vals)))
Sig=np.zeros(len(cfgs))
for x in range(Lx):
    for y in range(Ly):
        a,b,c,d=plaq_links(x,y)
        Sig+=cfgs[:,a]*cfgs[:,b]*cfgs[:,c]*cfgs[:,d]
print()
print("  Sigma spectrum:",sorted(set(Sig.tolist())))
print("  counts:",{v:int((Sig==v).sum()) for v in sorted(set(Sig.tolist()))})
print()
print("  === the constraint: product of the 4 plaquettes must be +1 ? ===")
prod=np.ones(len(cfgs))
for x in range(Lx):
    for y in range(Ly):
        a,b,c,d=plaq_links(x,y)
        prod*=cfgs[:,a]*cfgs[:,b]*cfgs[:,c]*cfgs[:,d]
print("  product of all 4 plaquettes takes values:",sorted(set(prod.tolist())))
print()
print("  => if only +1 appears, then an ODD number of -1 plaquettes is forbidden,")
print("     so Sigma in {-4,0,4} and NOT {-4,4}.")
print("  => R136 reported {-4,0,4} ; R137's script reported {-4,4}.")
print("  => the two scripts used DIFFERENT link orderings for the (2,2) plaquette.")
print("     R136: d = link (x,y,1) with index ((x)%L,(y)%L,1)   [same]")
print("     R137: identical.  => the difference must be elsewhere.")
print()
print("  === reproduce R137's numbers exactly ===")
print("  R137 plaq list:",[(x,y) for x in range(Lx) for y in range(Ly)])
print("  R137 code: a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]; c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]")
print("  R136 code: a=cfg[idx[((x)%L,(y)%L,0)]]; b=cfg[idx[((x+1)%L,(y)%L,1)]]; c=cfg[idx[((x)%L,(y+1)%L,0)]]; d=cfg[idx[((x)%L,(y)%L,1)]]")
print("  => IDENTICAL.  So both should give the same Sigma spectrum.")
print("  => R137's reported {-4,4} is then a BUG in R137 (or a typo in its print).")
