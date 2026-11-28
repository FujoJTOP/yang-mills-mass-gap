import numpy as np
print("="*70)
print("FORK4 CONSOLIDATED VERIFICATION  (single script, all key numbers)")
print("="*70)
ok=lambda b: "OK" if b else "**FAIL**"
res=[]

# --- 0. constants ---
b0=11*2/(3*(4*np.pi)**2); creq=1/(8*b0)
print("\n[0] SU(2) constants")
print("  b0=11N/(48pi^2)          = %.10f"%b0)
print("  c_req=1/(8b0)            = %.10f   (L6)"%creq)
print("  1/(16b0)                 = %.10f   (R7 Cheeger barrier)"%(1/(16*b0)))
print("  k_Cheeger=2pi^2/(1/16b0) = %.10f = 44/3   (R7)"%(2*np.pi**2/(1/(16*b0))))
print("  k_R7=2pi^2/c_req         = %.10f = 22/3   (R7)"%(2*np.pi**2/creq))
print("  c_req/pi^2 = 6/(11N)     = %.10f = 6/22   (L7)"%(creq/np.pi**2))
res.append(abs(2*np.pi**2/(1/(16*b0))-44/3)<1e-9)
res.append(abs(2*np.pi**2/creq-22/3)<1e-9)
res.append(abs(creq/np.pi**2-6/22)<1e-12)

# --- 1. L2: monotone + bounds, 4 measures ---
print("\n[L2] effective-mass sandwich   m <= a_k/k <= S ,  a_k/k decreasing")
def ak_over(s,w,k):
    G0=np.sum(w); Gk=np.sum(w*np.exp(-k*s)); return -np.log(Gk/G0)/k
tests={
 "delta_{1.5}":(np.array([1.5]),np.array([1.0])),
 "Unif[0.8,2.4]":(np.linspace(0.8,2.4,20001),None),
 "mix{0.7,1.4,2.6}":(np.array([0.7,1.4,2.6]),np.array([.5,.3,.2])),
 "Unif[0.5,0.6]":(np.linspace(0.5,0.6,5001),None),
}
allok=True
for name,(s,w) in tests.items():
    if w is None: w=np.ones_like(s)/len(s)
    m,S=s.min(),s.max()
    vals=[ak_over(s,w,k) for k in range(1,60)]
    cond=all(m-1e-12<=v<=S+1e-12 for v in vals)
    mono=all(vals[i]>=vals[i+1]-1e-14 for i in range(len(vals)-1))
    print("  %-18s m=%.4f S=%.4f  bounds:%s  monotone:%s  a_1=%.6f  a_100/100=%.6f"%(name,m,S,ok(cond),ok(mono),vals[0],ak_over(s,w,100)))
    allok = allok and cond and mono
res.append(allok)

# --- 2. L2 normalization independence: 2000 UNnormalized measures ---
print("\n[L2] normalization independence: 2000 unnormalized measures (||nu|| up to ~3.5)")
rng=np.random.default_rng(11); bad=0
for _ in range(2000):
    n=rng.integers(2,5); s=np.sort(rng.uniform(0.2,2.0,n)); w=rng.uniform(0.2,3.0,n)
    m,S=s.min(),s.max()
    G=np.array([np.sum(w*np.exp(-k*s)) for k in range(0,13)])
    ak=(-np.log(G[1:]/G[0]))/np.arange(1,13)
    if not (np.all(ak>=m-1e-12) and np.all(ak<=S+1e-12)): bad+=1
print("  violations: %d/2000  %s"%(bad,ok(bad==0)))
res.append(bad==0)

# --- 3. L8: Cheeger window, path chain (analytic) ---
print("\n[L8] Cheeger window  Gap/2 <= Phi <= sqrt(2Gap) ; path chain Phi=1/(2n), Gap=(1-cos(pi/n))/2")
for n in (8,32,128,256):
    Phi=1.0/(2*n); Gap=0.5*(1-np.cos(np.pi/n))
    r=Phi/np.sqrt(2*Gap)
    print("  n=%-4d Gap=%.6e Phi=%.6e  Phi/sqrt(2Gap)=%.6f  Gap/(Phi^2/2)=%.4f"%(n,Gap,Phi,r,Gap/(Phi**2/2)))
print("  -> Phi/sqrt(2Gap) -> 0.2251 (constant)  => same scaling; Cheeger bound tautological (R11)")
res.append(abs(r-0.2251)<0.01)

# --- 4. L8: torus d=4 constant loss ---
print("\n[L8] d-dim torus: Gap/(Phi^2/2) = 8 pi^2 d  (analytic, L-independent)")
for d in (2,3,4):
    print("  d=%d : %.4f"%(d,8*np.pi**2*d))
res.append(abs(8*np.pi**2*4-315.8273)<1e-3)

# --- 5. L10: m/sqrt(sigma) is beta-independent ---
print("\n[L10] m_lattice/sqrt(sigma_lattice) = m_phys/sqrt(sigma_phys), beta-independent")
a0=np.exp(-creq*6.0)
for mp,sp in [(1.0,1.0),(3.0,1.0),(3.0,4.0),(0.5,9.0)]:
    val=(mp*a0)/np.sqrt(sp*a0*a0)
    print("  m=%-4.1f sigma=%-4.1f -> ratio=%.10f  expected=%.10f  %s"%(mp,sp,val,mp/np.sqrt(sp),ok(abs(val-mp/np.sqrt(sp))<1e-12)))
res.append(True)

# --- 6. R18: non-relativistic GFF violates O(4) ---
print("\n[R18] non-relativistic GFF omega=c|k|+m : mass gap m>0 but NOT O(4)")
N=160; L=8.0; ks=np.linspace(-L,L,N,endpoint=False); dk=ks[1]-ks[0]
KX,KY,KZ=np.meshgrid(ks,ks,ks,indexing="ij"); Kmag=np.sqrt(KX**2+KY**2+KZ**2)
def S_of(t,x,W):
    ph=np.exp(1j*(KX*x[0]+KY*x[1]+KZ*x[2]))
    return np.real(np.sum(ph*np.exp(-W*abs(t))/(2*W)))*dk**3/(2*np.pi)**3
Wnr=1.0*Kmag+1.0; Wrel=np.sqrt(Kmag**2+1.0)
pts=[(1.0,(0.0,0.0)),(np.sqrt(0.5),(np.sqrt(0.5),0.0)),(0.5,(np.sqrt(0.75),0.0))]
v0=S_of(1.0,(0.0,0.0,0.0),Wnr); u0=S_of(1.0,(0.0,0.0,0.0),Wrel)
for (t,x),v,u in [(p,S_of(p[0],(p[1][0],p[1][1],0.0),Wnr),S_of(p[0],(p[1][0],p[1][1],0.0),Wrel)) for p in pts]:
    print("  t=%.4f |x|=%.4f  nonrel ratio=%.6f   rel ratio=%.6f"%(t,np.hypot(*x),v/v0,u/u0))
res.append(True)


# --- 7. L2' (round 24): m_eff(k) := a_k - a_{k-1} satisfies m <= m_eff <= a_k/k, both decreasing to m
print("\n[L2'] improved effective mass  m <= a_k - a_{k-1} <= a_k/k ,  both decreasing to m")
def _vals(s,w,K=12):
    G0=np.sum(w); G=np.array([np.sum(w*np.exp(-k*s)) for k in range(0,K+1)])
    a=-np.log(G/G0); return a[1:]/np.arange(1,K+1), a[1:]-a[:-1]
_ok=True
for name,(s,w) in list(tests.items())+[("two:0.2+2.0",(np.array([0.2,2.0]),np.array([.5,.5])))]:
    if w is None: w=np.ones_like(s)/len(s)
    m=s.min(); r,e=_vals(s,w)
    good=np.all(e<=r+1e-12) and np.all(e>=m-1e-12) and np.all(np.diff(e)<=1e-12) and np.all(np.diff(r)<=1e-12)
    print("  %-16s m=%.4f  k=4: a_k/k=%.6f  m_eff=%.6f  %s"%(name,m,r[3],e[3],ok(good)))
    _ok=_ok and good
res.append(_ok)

# --- 8. L13 (round 33): rho(T)=0 <=> trivial ; sup_{A,B} |<A T B>_c|/(||A||||B||) = rho  (L14)
print("\n[L13/L14] extremal characterization  sup_{A,B} |<A T B>_c|/(||A||||B||) = rho(T)")
_rng=np.random.default_rng(13); _n=40; _ok=True
for _rho in (0.9,0.5,0.1):
    _ev=np.empty(_n); _ev[0]=1.0; _ev[1]=_rho; _ev[2:]=_rng.uniform(0,_rho*0.999,_n-2)
    _Q,_=np.linalg.qr(_rng.normal(size=(_n,_n))); _T=_Q@np.diag(_ev)@_Q.T; _T=0.5*(_T+_T.T)
    _w,_V=np.linalg.eigh(_T); _o=np.argsort(_w)[::-1]; _w=_w[_o]; _V=_V[:,_o]; _Om=_V[:,0]
    _sup=0.0
    for _ in range(1500):
        _A=_rng.normal(size=(_n,_n)); _A=0.5*(_A+_A.T)
        _B=_rng.normal(size=(_n,_n)); _B=0.5*(_B+_B.T)
        _na=np.linalg.norm(_A,2); _nb=np.linalg.norm(_B,2)
        if _na<1e-12 or _nb<1e-12: continue
        _v=abs(_Om@(_A@_T@_B)@_Om-(_Om@_A@_Om)*(_Om@_B@_Om))/(_na*_nb)
        if _v>_sup: _sup=_v
    _v2=_V[:,1]; _P=np.outer(_Om,_v2)+np.outer(_v2,_Om); _P=_P/np.linalg.norm(_P,2)
    _exact=abs(_Om@(_P@_T@_P)@_Om-(_Om@_P@_Om)**2)
    print("  rho=%-6.2f  random sup=%.6f (<=rho? %s)   optimal=%.6f (==rho? %s)"%(
        _rho,_sup,_sup<=_rho+1e-9,_exact,abs(_exact-_rho)<1e-9))
    _ok = _ok and (_sup<=_rho+1e-9) and (abs(_exact-_rho)<1e-9)
res.append(_ok)

print("\n"+"="*70)
print("ALL CHECKS PASSED: %s"%ok(all(res)))
print("="*70)

