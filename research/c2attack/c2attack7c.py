# C2ATTACK-7c: direct determinant check of V1(theta) on L=2 (k!=0 sector)
import numpy as np, itertools, time

t0=time.time(); print("EST PEAK: < 0.2 GB")
def guard():
    if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)

L=2
def build_K(L, theta):
    Ns=L**4
    Ad=[]
    for th in theta:
        c,s_=np.cos(th),np.sin(th)
        Ad.append(np.array([[c,-s_,0.],[s_,c,0.],[0.,0.,1.]]))
    dim=12*Ns
    d=np.zeros((18*Ns,dim))
    def idx(x,mu,c): return (x*4+mu)*3+c
    pair_list=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    def shift(x,mu,L):
        co=[]; xx=x
        for _ in range(4): co.append(xx%L); xx//=L
        co[mu]=(co[mu]+1)%L
        y=0
        for k in range(3,-1,-1): y=y*L+co[k]
        return y
    for x in range(Ns):
        for mu in range(4):
            for nu in range(mu+1,4):
                for c in range(3):
                    r=(x*6+pair_list.index((mu,nu)))*3+c
                    y=shift(x,mu,L)
                    for cc in range(3): d[r,idx(y,nu,cc)]+=Ad[mu][c,cc]
                    d[r,idx(x,nu,c)]-=1.
                    y2=shift(x,nu,L)
                    for cc in range(3): d[r,idx(y2,mu,cc)]-=Ad[nu][c,cc]
                    d[r,idx(x,mu,c)]+=1.
    return d.T@d/8.0

K=build_K(L,[0.,0.,0.,0.]); dim=K.shape[0]
# orthonormal basis of complement of constant fields (12-dim)
const=[]
for mu in range(4):
    for c in range(3):
        v=np.zeros(dim); 
        for x in range(L**4): v[(x*4+mu)*3+c]=1.0/np.sqrt(L**4)
        const.append(v)
Cst=np.array(const).T   # dim x 12, orthonormal
Qb,_=np.linalg.qr(Cst)
P=np.eye(dim)-Qb@Qb.T
# orthonormal basis of complement
B=np.linalg.svd(P)[0][:,:180]
Kc=B.T@K@B
ev0=np.linalg.eigvalsh(Kc)
nz0=ev0[np.abs(ev0)>1e-9]
print("compressed dim=%d ; nonzero at theta=0: %d (expect 135)"%(Kc.shape[0],len(nz0)))

def predicted_nonzero(L,theta):
    out=[]
    for n in itertools.product(range(L),repeat=4):
        k=2*np.pi*np.array(n)/L
        if np.linalg.norm(k)<1e-12: continue
        for sh in [np.zeros(4), np.array(theta), -np.array(theta)]:
            Q=4*np.sum(np.sin((k+sh)/2)**2)
            out += [Q/8.0]*3
    return np.array(out)

for theta in [np.array([0.37,0.,0.,0.]), np.array([0.21,0.13,0.,0.])]:
    K=build_K(L,theta)
    Bs=np.linalg.svd(P)[0][:,:180]
    ev=np.linalg.eigvalsh(Bs.T@K@Bs)
    nz=np.sort(ev[np.abs(ev)>1e-9])
    pred=np.sort(predicted_nonzero(L,theta))
    print("\ntheta=",theta," nonzero count:",len(nz)," predicted:",len(pred))
    print("  max |spectrum diff| = %.3e"%np.max(np.abs(nz-pred)))
    # direct V1 from spectrum (theta=0 nonzero modes)
    V=0.5*(np.sum(np.log(nz))-np.sum(np.log(nz0)))
    # formula V1 = 3 sum ln[Q(k,theta)/Q(k,0)]
    Vf=0.0
    for n in itertools.product(range(L),repeat=4):
        k=2*np.pi*np.array(n)/L
        if np.linalg.norm(k)<1e-12: continue
        Q=4*np.sum(np.sin((k+theta)/2)**2); Q0=4*np.sum(np.sin(k/2)**2)
        Vf+=3.0*np.log(Q/Q0)
    print("  V1(direct)=%.12f   V1(formula)=%.12f   diff=%.3e"%(V,Vf,abs(V-Vf)))
    guard()

print("elapsed %.1f s"%(time.time()-t0))
