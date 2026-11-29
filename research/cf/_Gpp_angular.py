import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_Gpp_angular.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
tr=getattr(np,'trapezoid',None) or getattr(np,'trapz')
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  ANGULAR curvature G'' in the p1 direction (reduced size after TIMEOUT-KILL)")
P("  q01 = (cos a cos b + sin a sin b sin p1)/2  =>  S is LINEAR in sin p1")
P("EST PEAK: ~0.3 GB")
import time
t0=time.time()
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def retr(q): return 2*q[...,0]
def Ith(a,b): return (2/np.pi)*0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return 0.5*(np.cos(a)-np.cos(b))
nth=3; nps=2; nph=3
thv=(np.arange(nth)+0.5)*np.pi/nth; eth=np.concatenate([[0],(thv[:-1]+thv[1:])/2,[np.pi]])
psv=(np.arange(nps)+0.5)*np.pi/nps; eps_=np.concatenate([[0],(psv[:-1]+psv[1:])/2,[np.pi]])
phv=(np.arange(nph)+0.5)*2*np.pi/nph
wt=np.array([Ith(eth[j],eth[j+1]) for j in range(nth)])
wp=np.array([Ips(eps_[j],eps_[j+1]) for j in range(nps)])
pts=[]; wts=[]
for i0 in range(nth):
    for i1 in range(nth):
        for i2 in range(nth):
            for p1 in range(nps):
                for p2 in range(nps):
                    for k in range(nph):
                        pts.append((thv[i0],thv[i1],thv[i2],psv[p1],psv[p2],phv[k]))
                        wts.append(wt[i0]*wt[i1]*wt[i2]*wp[p1]*wp[p2]/nph)
pts=np.array(pts); wts=np.array(wts); wts=wts/wts.sum()
NP=len(pts); P("  grid NP=%d"%NP)
def Sfun(p):
    a_,b_,c_,p1,p2,ph=p
    U=np.zeros((3,4))
    U[0]=[np.cos(a_),0,0,np.sin(a_)]
    U[1]=[np.cos(b_),np.sin(b_)*np.sin(p1),0,np.sin(b_)*np.cos(p1)]
    U[2]=[np.cos(c_),np.sin(c_)*np.sin(p2)*np.cos(ph),np.sin(c_)*np.sin(p2)*np.sin(ph),np.sin(c_)*np.cos(p2)]
    s=0.0
    for (i,j) in [(0,1),(0,2),(1,2)]:
        s+=1.0-0.5*retr(qm(U[i],U[j]))
    return s
p1fine=np.linspace(0,np.pi,201); h=1e-3
P("")
P("%-6s %-14s %-14s %-10s %-8s"%("beta","G''_p1 loop","G''_p1 exact-p1","sign","sec"))
for beta in (2.5,):
    Zs=[]
    for shift in (-h,0.0,h):
        tot=0.0; seen=set()
        for k in range(NP):
            p=pts[k]; w=wts[k]
            key=(p[0],p[1],p[2],p[4],p[5])
            if key in seen: continue
            seen.add(key)
            Ss=np.array([Sfun((key[0],key[1],key[2],q+shift,key[3],key[4])) for q in p1fine])
            tot+=w*tr(np.exp(-beta*Ss),p1fine)
            if len(seen)>=250: break
        Zs.append(tot)
    Z0=Zs[1]
    G2=(np.log(Zs[2])-2*np.log(Z0)+np.log(Zs[0]))/(h*h) if Z0>0 else float('nan')
    S=np.array([Sfun(p) for p in pts])
    Zl=[]
    for shift in (-h,0.0,h):
        sh=pts.copy(); sh[:,3]+=shift
        Sv=np.array([Sfun(p) for p in sh])
        Zl.append(np.sum(wts*np.exp(-beta*Sv)))
    G2l=(np.log(Zl[2])-2*np.log(Zl[1])+np.log(Zl[0]))/(h*h)
    P("%-6.1f %-14.6e %-14.6e %-10s %-8.1f"%(beta,G2l,G2,"POS" if G2>0 else "NEG",time.time()-t0))
P("")
P("  exact-p1 integrates p1 to 201 points with the other 5 coords on a 3x2x3 grid.")
