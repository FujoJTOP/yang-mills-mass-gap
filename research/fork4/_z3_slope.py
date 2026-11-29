import numpy as np, io, sys, itertools, time
t0=time.time()
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 2.0 GB")
def geom(Lx,Ly):
    n2=Lx*Ly; NL=2*n2
    def h(x,y): return x*Ly+y
    def v(x,y): return n2+x*Ly+y
    plaq=[[h(x,y), v((x+1)%Lx,y), h(x,(y+1)%Ly), v(x,y)] for x in range(Lx) for y in range(Ly)]
    return NL,plaq
def run(Lx,Ly,q,bs,bt):
    NL,plaq=geom(Lx,Ly); N=q**NL
    # enumerate states
    pw=q**np.arange(NL)
    st=np.array([[(s//pw[l])%q for l in range(NL)] for s in range(N)],dtype=np.int64)
    Sig=np.zeros(N)
    for pl in plaq:
        tot=np.zeros(N,dtype=np.int64)
        sgn=1
        for l in pl:
            tot+=st[:,l]
        Sig+=np.cos(2*np.pi*(tot%q)/q)
    Mf=np.exp(bs*Sig)
    # K: product over links of exp(bt*cos(2pi*(a-b)/q))
    def k1(d): return np.exp(bt*np.cos(2*np.pi*(d%q)/q))
    kk=np.array([k1(d) for d in range(q)])
    # build K as a product kernel via repeated application: K = tensor of k
    K=np.ones((1,1))
    for l in range(NL):
        new=np.zeros((K.shape[0]*q,K.shape[1]*q))
        for a in range(q):
            for b in range(q):
                new[a::q,b::q]=K*kk[(a-b)%q]
        K=new
    T=(Mf[:,None]*K)*Mf[None,:]
    T=0.5*(T+T.T)
    ev=np.linalg.eigvalsh(T)
    return -np.log(ev[-2]/ev[-1])
print("="*78)
print("R232 (round 4): Z3 gauge theory -- is the beta_s>0 slope = plaquette count ?")
print("="*78)
print()
print("  Z3 on (2,2): NL=8, 3^8=6561 states")
print("  %-8s %-8s %-16s"%("beta_s","beta_t","m"))
res={}
for bs in (0.0,0.3,0.6):
    res[bs]=[]
    for bt in (2.0,3.0,4.0,5.0):
        m=run(2,2,3,bs,bt); res[bs].append((bt,m))
        print("  %-8.2f %-8.1f %-16.8e"%(bs,bt,m))
    print()
print("  slopes of ln m vs beta_t:")
for bs in res:
    bts=np.array([r[0] for r in res[bs]]); ms=np.array([r[1] for r in res[bs]])
    if np.all(ms>0):
        sl=np.polyfit(bts,np.log(ms),1)[0]
        print("    beta_s=%-4.2f : slope = %.6f"%(bs,sl))
    else:
        print("    beta_s=%-4.2f : (underflow)"%bs)
print()
print("  For reference: Z2 gave slope -4.05 (plaquette count x 2); (I3f) needs -2.6917")
print("  elapsed %.1fs"%(time.time()-t0))
