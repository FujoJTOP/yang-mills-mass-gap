import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_sigma1.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  CF305 test: sigma_1=|<0|q_0|1>|^2 and the spectral weight distribution")
P("  is the weight concentrated (sigma_1 close to Var(q_0)) or spread out ?")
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
q0=(1.0-com/2.0)*2.0-1.0   # q_0 = (1/2) Re tr U_P  => Re tr U_P = com ; q0 = com/2
q0=com/2.0
sw=np.sqrt(wts)
W,wgt=quad_su2(6,6,8); WI=qc(W); NWq=W.shape[0]
beta=1.0
K=np.zeros((NP,NP))
for i in range(NP):
    A0=qm(qm(W,U0[i]),WI); A1=qm(qm(W,U1[i]),WI)
    acc=retr(qm(A0[:,None,:],V0c[None,:,:]))+retr(qm(A1[:,None,:],V1c[None,:,:]))
    K[i,:]=wgt@np.exp(beta*acc)
K=0.5*(K+K.T)
Mf=np.exp(-beta/2.0*S)
At=sw[:,None]*Mf[:,None]*K*Mf[None,:]*sw[None,:]; At=0.5*(At+At.T)
ev,V=np.linalg.eigh(At); o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
m=-np.log(ev[1]/ev[0])
P("")
P("  lambda_0=%.8f lambda_1=%.8f m=%.6f"%(ev[0],ev[1],m))
mean=float(wts@q0); var=float(wts@(q0-mean)**2)
P("  <q_0>=%.8f  Var(q_0)=%.8e"%(mean,var))
P("")
P("  spectral weights sigma_n = |<0|q_0|n>|^2   (n=1..12)")
sig=[]
for n in range(1,13):
    amp=float(wts@(q0*V[:,0]*V[:,n]))
    sig.append(amp*amp)
    P("     n=%2d  sigma=%.6e   m_n=%.6f   sigma/Var=%.4f"%(n,sig[n-1],-np.log(ev[n]/ev[0]),sig[n-1]/var))
P("")
P("  sum_{n>=1} sigma_n = %.8e  (= Var, should match)"%np.sum(sig))
P("  sum over ALL n (full): computing ...")
amps=np.array([float(wts@(q0*V[:,0]*V[:,n])) for n in range(1,min(NP,1201))])
s2=amps*amps
P("  sum_{n=1..1200} sigma_n = %.8e  (%.4f of Var)"%(np.sum(s2),np.sum(s2)/var))
P("")
P("  CF305 bound: m_1 >= sigma_1^{1/d_s} = %.6f  (d_s=2)"%(sig[0]**0.5))
P("  actual m_1 = %.6f  => bound is %s"%(-np.log(ev[1]/ev[0]),"satisfied" if m>=sig[0]**0.5-1e-12 else "VIOLATED"))
P("  total %.0fs"%(time.time()-t0))
OUT.close()
