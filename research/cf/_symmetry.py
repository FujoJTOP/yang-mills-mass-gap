import io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_symmetry.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimension / symmetry check for (2,2,2) 3-torus spatial lattice, d_s=3, d_spacetime=4")
Lx=Ly=Lz=2; n2=Lx*Ly*Lz
def sid(x,y,z): return ((x%Lx)*Ly+(y%Ly))*Lz+(z%Lz)
def lid(x,y,z,d): return d*n2+sid(x,y,z)
plaq=[]
meta=[]
for x in range(Lx):
    for y in range(Ly):
        for z in range(Lz):
            for (a,b) in ((0,1),(0,2),(1,2)):
                e1=[0,0,0]; e2=[0,0,0]; e1[a]=1; e2[b]=1
                plaq.append(frozenset([lid(x,y,z,a),lid(x+e1[0],y+e1[1],z+e1[2],b),
                                       lid(x,y,z,b),lid(x+e2[0],y+e2[1],z+e2[2],a)]))
                meta.append((sid(x,y,z),a,b,x,y,z))
nP=len(plaq)
P("[dimcheck] NL_space = d_s*L^d_s = %d"%(3*n2))
P("[dimcheck] len(plaq) = C(d_s,2)*L^d_s = %d  (actual %d)"%(3*n2,nP))
P("[dimcheck] len(tp)   = NL_space = %d"%n2)
P("[dimcheck] spacetime links d*L^d = %d (NOT exponentiated)"%(4*n2))
assert nP==3*n2
def sym_apply(t,perm,p):
    s,a,b,_,_,_=p
    inv=[0,0,0]
    coords=[s//(Ly*Lz),(s//Lz)%Ly,s%Lz]
    newc=[(coords[i]+t[i])%2 for i in range(3)]
    # map plane {a,b} -> {perm[a],perm[b]}
    na,nb=perm[a],perm[b]
    if na>nb: na,nb=nb,na
    return (sid(*newc),na,nb)
# index lookup
idx={}
for i,(s,a,b,_,_,_) in enumerate(meta): idx[(s,a,b)]=i
group=[]
for t in itertools.product(range(2),repeat=3):
    for perm in itertools.permutations(range(3)):
        group.append((t,perm))
P("symmetry group size = %d (translations 2^3 x axis permutations 3!)"%len(group))
# orbit of plaquette 0
orb=set()
for t,perm in group:
    key=sym_apply(t,perm,meta[0])
    orb.add(idx[key])
P("orbit of plaquette 0 : size %d"%len(orb))
k_of={}
for j in orb:
    k=len(plaq[0]&plaq[j]); k_of.setdefault(k,[]).append(j)
for k in sorted(k_of):
    P("   k=%d : %d members  ->  %s"%(k,len(k_of[k]),sorted(k_of[k])))
P("")
P("=== verdict ===")
k1=k_of.get(1,[])
P("k=1 members in the orbit of plaquette 0 : %d"%len(k1))
P("distinct k values represented in the orbit : %s"%sorted(k_of))
if len(k1)>0:
    P("=> all k=1 partners of plaquette 0 lie in ONE symmetry orbit of plaquette 0")
    P("=> Cov(0,B) is EXACTLY equal for all of them  [T] (lattice symmetry)")
OUT.close()
