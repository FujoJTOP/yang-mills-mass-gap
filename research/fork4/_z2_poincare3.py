import numpy as np, io, sys, time
t0=time.time()
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 2.5 GB")
print("="*78)
print("R204c (round 106): Poincare constant -- pi is NOT flip-invariant, so use the")
print("                  symmetric quadratic form Q_l = <f^2> - <f P_l f>")
print("="*78)
def build(Lx,Ly):
    n2=Lx*Ly; NL=2*n2
    def h(x,y): return x*Ly+y
    def v(x,y): return n2+x*Ly+y
    plaq=[[h(x,y), v((x+1)%Lx,y), h(x,(y+1)%Ly), v(x,y)] for x in range(Lx) for y in range(Ly)]
    return NL,plaq
def data(Lx,Ly,beta):
    NL,plaq=build(Lx,Ly); N=1<<NL
    Sig=np.zeros(N)
    for s in range(N):
        tot=0
        for pl in plaq:
            par=(s>>pl[0]&1)^(s>>pl[1]&1)^(s>>pl[2]&1)^(s>>pl[3]&1)
            tot+=1-2*par
        Sig[s]=tot
    w=np.exp(beta*Sig); w/=w.sum()
    return NL,Sig,w,N
def CP(Lx,Ly,beta):
    NL,Sig,w,N=data(Lx,Ly,beta)
    # A = sum_l Q_l as a matrix:  Q_l(f,f)= sum_s w(s) f(s)^2 - sum_s w(s) f(s) f(flip_l s)
    #   = f^T [diag(w) - 0.5*(W_l + W_l^T)] f   with W_l[s,flip_l(s)] = w(s)
    A=np.zeros((N,N))
    A[np.diag_indices(N)]=w*NL
    for l in range(NL):
        for s in range(N):
            A[s, s^(1<<l)]-=w[s]
    A=0.5*(A+A.T)
    D=np.diag(w)
    # generalized eigenvalues of (D, A); want max of f^T D f / f^T A f over f perp to const
    # use A^{-1/2} D A^{-1/2}; project out the constant vector first
    ev,EV=np.linalg.eigh(A)
    keep=ev>1e-12
    Ah=EV[:,keep]@np.diag(1.0/np.sqrt(ev[keep]))@EV[:,keep].T
    X=Ah@D@Ah
    X=0.5*(X+X.T)
    ee,U=np.linalg.eigh(X)
    # largest eigenvalue, but exclude the constant direction
    c=np.ones(N)/np.sqrt(N)
    v=Ah@c; v/=np.linalg.norm(v)
    vals=[]
    for k in range(len(ee)-1,-1,-1):
        u=U[:,k]
        if abs(u@v)<1e-6: vals.append(ee[k])
        if len(vals)>=2: break
    return NL,max(vals),min(vals)
print("  beta=0 : pi is product Haar -> flip-invariant -> C_P must be 1/4")
for (Lx,Ly) in [(2,2),(2,3)]:
    NL,c1,c2=CP(Lx,Ly,0.0)
    print("    (%d,%d) NL=%d : C_P = %.10f"%(Lx,Ly,NL,c1))
print()
print("  %-8s %-5s %-8s %-16s"%("(Lx,Ly)","NL","beta","C_P"))
out={}
for (Lx,Ly) in [(2,2),(2,3)]:
    out[(Lx,Ly)]=[]
    for beta in (0.0,0.2,0.4,0.6,0.8814,1.2,2.0,3.0):
        NL,c1,c2=CP(Lx,Ly,beta)
        out[(Lx,Ly)].append((beta,c1))
        print("  %-8s %-5d %-8.4f %-16.10f"%(str((Lx,Ly)),NL,beta,c1))
    print()
print("  ratio C_P(2,3)/C_P(2,2):")
for (b1,c1),(b2,c2) in zip(out[(2,2)],out[(2,3)]):
    print("    beta=%-8.4f  %.8f -> %.8f   ratio %.6f"%(b1,c1,c2,c2/c1))
print()
print("  elapsed %.1fs"%(time.time()-t0))
