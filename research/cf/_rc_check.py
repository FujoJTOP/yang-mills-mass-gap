import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
def P(*a):
    s=" ".join(str(x) for x in a); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=3, L=1 -> NL=3, plaq=3, tp=3 => TRUE 3+1D")
P("  TEST: is rc(a,b,c) == com (the direct Re tr(U_i U_j)) on the (3,2,3) grid ?")
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def retr(q): return 2*q[...,0]
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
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
NP=len(pts)
U=np.zeros((NP,4))
U2=np.zeros((NP,4))
U3=np.zeros((NP,4))
for idx,(a_,b_,c_,p1,p2,ph) in enumerate(pts):
    U[idx]=[np.cos(a_),0,0,np.sin(a_)]
    U2[idx]=[np.cos(b_),np.sin(b_)*np.sin(p1),0,np.sin(b_)*np.cos(p1)]
    U3[idx]=[np.cos(c_),np.sin(c_)*np.sin(p2)*np.cos(ph),np.sin(c_)*np.sin(p2)*np.sin(ph),np.sin(c_)*np.cos(p2)]
Ul=[U,U2,U3]
maxdiff=0.0
for (i,j) in itertools.combinations(range(3),2):
    a=2*Ul[i][:,0]; b=2*Ul[j][:,0]
    com=retr(qm(Ul[i],Ul[j]))
    c=com
    dif=np.abs(rc(a,b,c)-com)
    maxdiff=max(maxdiff,float(dif.max()))
    P("  pair (%d,%d): max|rc-com| = %.6e ; c range [%.4f, %.4f]"%(i,j,float(dif.max()),c.min(),c.max()))
P("")
P("  MAX over pairs: %.6e"%maxdiff)
# Now also test the actual grid c-values that code uses (c = av+rad*t)
edges=np.linspace(-2,2,nth+1); av=(edges[:-1]+edges[1:])/2; da=4.0/nth
mx=0.0
for ia in range(nth):
    for ib in range(nth):
        a=av[ia]; b=av[ib]
        rad=np.sqrt(max((4-a*a)*(4-b*b),0))/2.0
        for ic in range(nps):
            c=a*b/2.0+rad*(2*(ic+0.5)/nps-1)
            mx=max(mx,abs(rc(a,b,c)-c))
P("  on the (a,b,c) grid points: max|rc(a,b,c)-c| = %.6e"%mx)
P("")
P("  => if mx >> 0, the grid c-values are NOT consistent with rc, so S built with rc differs from S built with com")
