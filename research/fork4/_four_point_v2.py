import numpy as np
print("EST PEAK: 0.4 GB")
print("="*78)
print("R147 (round 42, v2): flat configs built DIRECTLY (no full 2^n space)")
print("="*78)
print()
def flat_links(Lx,Ly):
    V=Lx*Ly; links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    out=[]
    for gm in range(2**V):
        g=np.array([1 if (gm>>i)&1 else -1 for i in range(V)],dtype=float)
        for z0 in (1,-1):
            for z1 in (1,-1):
                l=np.zeros(len(links))
                for k,(x,y,mu) in enumerate(links):
                    i=x*Ly+y
                    if mu==0: j=((x+1)%Lx)*Ly+y; zz=z0
                    else:      j=x*Ly+((y+1)%Ly); zz=z1
                    l[k]=g[i]*g[j]*zz
                out.append(l)
    A=np.array(out)
    # remove the global g->-g duplicates
    _,keep=np.unique(A,axis=0,return_index=True)
    return A[np.sort(keep)]
def direct_m(Lx,Ly,bt):
    A=flat_links(Lx,Ly)
    K=np.exp(bt*(A@A.T))
    w=np.linalg.eigvalsh(K); w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0]), len(A)
def Emu(V,Lx,Ly):
    E0=np.zeros(2**V); E1=np.zeros(2**V)
    bits=((np.arange(2**V)[:,None]>>np.arange(V)[None,:])&1).astype(np.int8)
    s=(2*bits-1).astype(np.int16); del bits
    for x in range(Lx):
        for y in range(Ly):
            i=x*Ly+y
            E0 += (s[:,i]*s[:,((x+1)%Lx)*Ly+y]).astype(float)
            E1 += (s[:,i]*s[:,x*Ly+((y+1)%Ly)]).astype(float)
    if Lx==2: E0*=0.5
    if Ly==2: E1*=0.5
    return E0,E1
def wht(f,V):
    a=f.astype(np.float64).copy()
    for i in range(V):
        step=1<<i; a=a.reshape(-1,2*step)
        u=a[:,:step].copy(); v=a[:,step:].copy()
        a=np.concatenate([u+v,u-v],axis=1).reshape(-1)
    return a
def wht_m(Lx,Ly,bt):
    V=Lx*Ly; E0,E1=Emu(V,Lx,Ly)
    F=np.zeros(2**(V+2))
    for w0 in (0,1):
        for w1 in (0,1):
            s0=1.0 if w0==0 else -1.0; s1=1.0 if w1==0 else -1.0
            idx=(w1<<(V+1))|(w0<<V)|np.arange(2**V)
            F[idx]=np.exp(bt*(s0*E0+s1*E1))
    c=wht(F,V+2); c=np.sort(np.abs(c))[::-1]
    return -np.log(c[1]/c[0])
print("  %-8s %-6s %-10s %-16s %-16s %-8s"%("torus","V","|flat|","direct","WHT(V+2)","agree"))
agree=0; tot=0
for (Lx,Ly) in [(2,2),(2,3),(2,4),(3,3),(3,4)]:
    for bt in (0.5,1.0,1.5):
        d,nf=direct_m(Lx,Ly,bt); w=wht_m(Lx,Ly,bt)
        ok=abs(d-w)<1e-6; agree+=ok; tot+=1
        print("  %-8s %-6d %-10d %-16.8f %-16.8f %-8s"%("%dx%d"%(Lx,Ly),Lx*Ly,nf,d,w,"YES" if ok else "NO"))
    print()
print("  AGREEMENTS: %d / %d"%(agree,tot))
