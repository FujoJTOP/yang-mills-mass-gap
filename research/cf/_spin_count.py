import io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
def mult_trivial(k):
    """multiplicity of the trivial rep in (1/2)^{otimes k}"""
    if k%2: return 0
    h=k//2
    return comb(k,h)-(comb(k,h-1) if h-1>=0 else 0)
def count(L):
    Lx,Ly,Lz=L
    n2=Lx*Ly*Lz
    # links: (site_ends_list)  each entry is (site, multiplicity)
    # build plaquettes/links same as simulation
    def sid(x,y,z): return (x*Ly+y)*Lz+z
    def lid(x,y,z,d): return d*n2+sid(x%Lx,y%Ly,z%Lz)
    NL=3*n2
    ends=[{} for _ in range(n2)]     # site -> {link: count}
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                s=sid(x,y,z)
                for d,nb in enumerate(((1,0,0),(0,1,0),(0,0,1))):
                    l=lid(x,y,z,d)
                    s2=sid((x+nb[0])%Lx,(y+nb[1])%Ly,(z+nb[2])%Lz)
                    ends[s][l]=ends[s].get(l,0)+1        # outgoing end
                    ends[s2][l]=ends[s2].get(l,0)+1      # incoming end
    for s in range(n2):
        pass
    tot=0
    for spins in itertools.product((0,1),repeat=NL):
        m=1
        for s in range(n2):
            k=sum(c*spins[l] for l,c in ends[s].items())
            m*=mult_trivial(k)
            if m==0: break
        tot+=m
    return NL,tot,ends
for L in [(2,1,1),(2,2,1)]:
    NL,d,ends=count(L)
    print("L=%-9s  NL=%-2d  gauge-invariant dim = %d"%(str(L),NL,d))
    for s in range(len(ends)):
        print("    site %d: ends = %s"%(s,{k:v for k,v in sorted(ends[s].items())}))
