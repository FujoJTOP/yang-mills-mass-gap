import numpy as np, io, sys, time
t0=time.time()
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 1.0 GB")
def geom(Lx,Ly):
    n2=Lx*Ly; NL=2*n2
    def h(x,y): return x*Ly+y
    def v(x,y): return n2+x*Ly+y
    plaq=[[h(x,y), v((x+1)%Lx,y), h(x,(y+1)%Ly), v(x,y)] for x in range(Lx) for y in range(Ly)]
    return NL,plaq
def gap_dense(Lx,Ly,q,bs,bt):
    NL,plaq=geom(Lx,Ly); N=q**NL
    pw=q**np.arange(NL); idx=np.arange(N)
    digits=np.array([(idx//pw[l])%q for l in range(NL)])
    Sig=np.zeros(N)
    for pl in plaq:
        tot=np.zeros(N,dtype=np.int64)
        for l in pl: tot+=digits[l]
        Sig+=np.cos(2*np.pi*(tot%q)/q)
    Mf=np.exp(bs*Sig)
    kk=np.array([[np.exp(bt*np.cos(2*np.pi*((a-b)%q)/q)) for b in range(q)] for a in range(q)])
    # build K by successive kronecker products (dense)
    K=np.ones((1,1))
    for l in range(NL):
        new=np.zeros((K.shape[0]*q,K.shape[1]*q))
        for a in range(q):
            for b in range(q):
                new[a::q,b::q]=K*kk[a,b]
        K=new
    T=(Mf[:,None]*K)*Mf[None,:]; T=0.5*(T+T.T)
    ev=np.linalg.eigvalsh(T)
    return -np.log(ev[-2]/ev[-1])
print("="*78)
print("R233b (round 5): DENSE re-check of the beta_s>0 slope (q=2 and q=3)")
print("="*78)
print()
for q in (2,3):
    print("  q=%d, (2,2), %d states, DENSE eigvalsh:"%(q,q**8))
    print("    %-8s %-8s %-18s"%("beta_s","beta_t","m"))
    ms=[]
    for bt in (2.0,3.0,4.0,5.0):
        m=gap_dense(2,2,q,0.4,bt); ms.append((bt,m))
        print("    %-8.2f %-8.1f %-18.8e"%(0.4,bt,m))
    bts=np.array([r[0] for r in ms]); mm=np.array([r[1] for r in ms])
    ok=np.all(mm>1e-14)
    if ok:
        sl=np.polyfit(bts,np.log(mm),1)[0]
        print("    => slope = %.6f"%sl)
    else:
        print("    => some m below 1e-14 (precision limit); fit unreliable")
    print()
print("  elapsed %.1fs"%(time.time()-t0))
