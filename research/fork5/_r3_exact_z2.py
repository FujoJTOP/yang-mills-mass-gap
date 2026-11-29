import numpy as np, io, sys, itertools, time
t0=time.time()
def guard():
    if time.time()-t0>220: print("TIME GUARD"); raise SystemExit(3)
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 2.0 GB")
Lx,Ly=2,2
n2=Lx*Ly; NL=2*n2
def h(x,y): return x*Ly+y
def v(x,y): return n2+x*Ly+y
plaq=[[h(x,y), v((x+1)%Lx,y), h(x,(y+1)%Ly), v(x,y)] for x in range(Lx) for y in range(Ly)]
star=[[h(x,y), h((x-1)%Lx,y), v(x,y), v(x,(y-1)%Ly)] for x in range(Lx) for y in range(Ly)]
N=1<<NL
idx=np.arange(N)
def plaquette_vals(s):
    out=np.zeros(len(s))
    for pl in plaq:
        p=((s>>pl[0])&1)^((s>>pl[1])&1)^((s>>pl[2])&1)^((s>>pl[3])&1)
        out+= (1-2*p)          # +1 if +1, -1 if -1
    return out
def build_T(beta):
    Sig=plaquette_vals(idx)                 # sum of U_p over 4 plaquettes, in [-4,4]
    Mf=np.exp(-beta/2*(len(plaq)-Sig))
    # K[a,b] = sum_{U0 in {+-1}^8} exp(-beta sum_{x,i}(1 - U0(x)U0(x+i)W(x,i)))
    # W(x,i) = U_i(x,t) * U_i(x+0,t+1)  -> for Z2: (a_bit) (b_bit)
    K=np.zeros((N,N))
    for a in range(N):
        # precompute W(x,i) for this a and all b is expensive; loop over b
        for b in range(N):
            W=np.zeros((Lx,Ly,2))
            for x in range(Lx):
                for y in range(Ly):
                    for i,(dx,dy) in enumerate(((1,0),(0,1))):
                        if i==0: l1=h(x,y); l2=v(x,y)
                        else:    l1=v(x,y); l2=h(x,y)
                        pass
            # simpler: enumerate links and map to (x,i)
            WW={}
            for x in range(Lx):
                for y in range(Ly):
                    WW[(x,y,0)]=((a>>h(x,y))&1)*((b>>h(x,y))&1)      # temporal link on horizontal
                    WW[(x,y,1)]=((a>>v(x,y))&1)*((b>>v(x,y))&1)      # temporal link on vertical
            tot=0.0
            for u0 in range(N):
                e=0
                for x in range(Lx):
                    for y in range(Ly):
                        ux=(u0>>h(x,y))&1
                        for i,(dx,dy) in enumerate(((1,0),(0,1))):
                            # U_i(x) links from (x,y) to (x+dx,y+dy); endpoint site
                            nx,ny=(x+dx)%Lx,(y+dy)%Ly
                            if i==0: end=h(nx,ny)
                            else:    end=v(nx,ny)
                            ux2=(u0>>end)&1
                            prod=ux*ux2*WW[(x,y,i)]
                            # P = (+1) if prod==0 else (-1)
                            e+= 1-(1-2*prod)
                tot+=np.exp(-beta*e)
            K[a,b]=tot
        if a%32==0: guard()
    T=(Mf[:,None]*K)*Mf[None,:]
    T=0.5*(T+T.T)
    return T
print("="*78)
print("FORK5-R3: EXACT Z2 Wilson transfer matrix on (2,2) -- no overlap truncation")
print("="*78)
print("  NL=%d, spatial plaquettes=%d, states=%d"%(NL,len(plaq),N))
print("  T = M_f K M_f ,  M_f = exp(-beta/2 (N_p - sum U_p)) ,  K = sum_{U_0} exp(-beta S_time)")
print()
print("  %-8s %-18s %-18s %-16s"%("beta","lambda_1","lambda_2","m=-ln(lam2/lam1)"))
res=[]
for beta in (0.4,0.6,0.8,1.0):
    T=build_T(beta)
    ev=np.linalg.eigvalsh(T)
    m=-np.log(ev[-2]/ev[-1])
    res.append((beta,m))
    print("  %-8.2f %-18.8e %-18.8e %-16.8e"%(beta,ev[-1],ev[-2],m))
    guard()
print()
bts=np.array([r[0] for r in res]); mm=np.array([r[1] for r in res])
if np.all(mm>0):
    print("  slope of ln m vs beta = %.6f"%np.polyfit(bts,np.log(mm),1)[0])
print("  compare: overlap truncation predicted slope -8")
print()
print("  elapsed %.1fs"%(time.time()-t0))
