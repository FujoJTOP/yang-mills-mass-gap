import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_21d_wquad_small.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  d_s=1 STRUCTURAL CHECK: N_P = C(d_s,2) L^{d_s} ; d_s=1 => N_P=0 => trivial => d_s>=2 required")
P("  reduced: 684-pt grid x (6,6,8)=288 quad points (the 768-point run timed out)")
P("EST PEAK: ~1.2 GB")
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def Ith(a,b): return 0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return np.cos(a)-np.cos(b)
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
def quad_su2(na,nt,np_):
    ca=(np.arange(na)+0.5)*2.0/na-1.0
    al=np.arccos(ca); th=(np.arange(nt)+0.5)*np.pi/nt; ph=(np.arange(np_)+0.5)*2*np.pi/np_
    A,T,PH=np.meshgrid(al,th,ph,indexing='ij')
    sa=np.sin(A); st=np.sin(T)
    W=np.stack([np.cos(A),sa*st*np.cos(PH),sa*st*np.sin(PH),sa*np.cos(T)],axis=-1).reshape(-1,4)
    return W,np.full(W.shape[0],1.0/W.shape[0])
nt=6; J=10; pw=3
thv=(np.arange(nt)+0.5)*np.pi/nt
eth=np.concatenate([[0.0],(thv[:-1]+thv[1:])/2.0,[np.pi]])
base=[(np.pi/2.0)*((j/J)**pw) for j in range(1,J+1)]
psv=np.array(sorted(set([b for b in base]+[np.pi-b for b in base])))
eps_=np.concatenate([[0.0],(psv[:-1]+psv[1:])/2.0,[np.pi]])
pts=[]; wts=[]
for i0 in range(nt):
    w0=Ith(eth[i0],eth[i0+1])
    for i1 in range(nt):
        w1=Ith(eth[i1],eth[i1+1])
        for ip in range(len(psv)):
            pts.append((thv[i0],thv[i1],psv[ip])); wts.append(w0*w1*Ips(eps_[ip],eps_[ip+1]))
pts=np.array(pts); wts=np.array(wts)*(2/np.pi**2); wts=wts/wts.sum()
NP=len(pts); P("  outer grid %d points"%NP)
U0=np.array([[np.cos(p[0]),0,0,np.sin(p[0])] for p in pts])
U1=np.array([[np.cos(p[1]),np.sin(p[1])*np.sin(p[2]),0,np.sin(p[1])*np.cos(p[2])] for p in pts])
V0c=qc(U0); V1c=qc(U1)
a=2*U0[:,0]; b=2*U1[:,0]; c=retr(qm(U0,U1))
com=rc(a,b,c); S=1.0-com/2.0
sw=np.sqrt(wts)
W,wgt=quad_su2(6,6,8); WI=qc(W); NWq=W.shape[0]
P("  quad points %d"%NWq)
Kf=0.0
K=np.zeros((NP,NP))
beta=1.0
for i in range(NP):
    A0=qm(qm(W,U0[i]),WI); A1=qm(qm(W,U1[i]),WI)
    acc=retr(qm(A0[:,None,:],V0c[None,:,:]))+retr(qm(A1[:,None,:],V1c[None,:,:]))
    K[i,:]=wgt@np.exp(beta*acc)
K=0.5*(K+K.T)
Mf=np.exp(-beta/2.0*S)
At=sw[:,None]*Mf[:,None]*K*Mf[None,:]*sw[None,:]; At=0.5*(At+At.T)
ev=np.linalg.eigvalsh(At)[::-1]
P("")
P("  lambda_0=%.8f lambda_1=%.8f lambda_2=%.8f"%(ev[0],ev[1],ev[2]))
P("  m = %.6f"%(-np.log(ev[1]/ev[0])))
P("  (CF245 MC N_w=200: m=0.589 ; CF299 108-pt quad: m=0.5564-0.5694)")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
