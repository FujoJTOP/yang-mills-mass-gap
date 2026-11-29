import numpy as np, time
t0=time.time()
print("EST PEAK: 1.2 GB")
print("="*78)
print("R250: sigma_{3D} DIRECTLY from Wilson loops on 2x2x2 (2^24 configs)")
print("="*78)
print()
L=2; V=L**3
links=[(x,y,z,mu) for x in range(L) for y in range(L) for z in range(L) for mu in (0,1,2)]
n=len(links); N=1<<n
print("  L=2 in all 3 directions: V=%d, links=%d, configs=%d"%(V,n,N))
idx={l:i for i,l in enumerate(links)}
base=np.arange(N,dtype=np.int32)
Sig=np.zeros(N); plaq_masks=[]
for x in range(L):
    for y in range(L):
        for z in range(L):
            for (mu,nu) in [(0,1),(0,2),(1,2)]:
                a=idx[(x,y,z,mu)]
                def nxt(p,dirn):
                    q=list(p); q[dirn]=(q[dirn]+1)%L; return tuple(q)
                b=idx[nxt((x,y,z),mu)+(nu,)]
                c=idx[nxt((x,y,z),nu)+(mu,)]
                d=idx[(x,y,z,nu)]
                m=np.int32((1<<a)|(1<<b)|(1<<c)|(1<<d))
                Sig += (1.0-2.0*(np.bitwise_count(base&m)&1))
                plaq_masks.append(m)
print("  plaquettes: %d (3 planes x %d sites)"%(len(plaq_masks),V))
del base
print()
def loopval(mask,b):
    # reopen
    V0=(1.0-2.0*(np.bitwise_count(np.arange(N,dtype=np.int32)&mask)&1))
    w=np.exp(b*Sig)
    Z=w.sum()
    r=(w*V0).sum()/Z
    del w
    return r
print("  %-8s %-16s %-16s %-16s %-16s"%("beta","<W(1x1)>","<W(2x1)>","<W(2x2)>","-ln<W(2x2)>/4"))
for b in (0.5,1.0):
    if time.time()-t0>200: print("  TIME GUARD"); break
    # 1x1 loop = one plaquette
    w1=loopval(plaq_masks[0],b)
    # 2x1 loop: union of two adjacent plaquettes (same plane mu=0,nu=1, x and x+1)
    a=idx[(0,0,0,0)]; a2=idx[(1,0,0,0)]
    m2=np.int32(0)
    for (x0) in (0,1):
        pass
    # build 2x1 explicitly in the (x,y) plane at z=0, x=0..1
    xs=[0,1]; mask21=0
    for x in xs:
        aa=idx[(x,0,0,0)]; bb=idx[(x,1,0,0)]
        cc=idx[((x+1)%L,0,0,1)]; dd=idx[(x,0,0,1)]
        m22=np.int32((1<<aa)|(1<<bb)|(1<<cc)|(1<<dd))
        mask21=np.int32(np.bitwise_or(np.int32(mask21),m22))
    w21=loopval(mask21,b)
    # 2x2 loop: all 4 plaquettes in the (x,y) plane at z=0 -> union covers x=0,1 and y=0,1
    mask22=np.int32(0)
    for x in xs:
        for y in [0,1]:
            aa=idx[(x,y,0,0)]; bb=idx[(x,(y+1)%L,0,0)]
            cc=idx[((x+1)%L,(y+1)%L,0,1)]; dd=idx[(x,y,0,1)]
            m22=np.int32((1<<aa)|(1<<bb)|(1<<cc)|(1<<dd))
            mask22=np.int32(np.bitwise_or(mask22,m22))
    w22=loopval(mask22,b)
    sg=-np.log(abs(w22))/4.0 if abs(w22)>0 else np.inf
    print("  %-8.2f %-16.8f %-16.8f %-16.8f %-16.8f"%(b,w1,w21,w22,sg))
print()
print("  [T] if -ln<W>/Area is the same for 1x1, 2x1, 2x2 -> area law with that sigma.")
print("  elapsed %.1fs"%(time.time()-t0))
