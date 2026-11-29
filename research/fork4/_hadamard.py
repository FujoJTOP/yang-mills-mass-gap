import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R154b (round 50): dK/dbt is a HADAMARD product, not a matrix product")
print("="*78)
print()
def setup(Lx,Ly):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}; n=len(links); N=2**n
    Sig=np.zeros(N); base=np.arange(N,dtype=np.int32)
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]; c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            mask=np.int32((1<<a)|(1<<b)|(1<<c)|(1<<d))
            Sig += (1.0-2.0*(np.bitwise_count(base&mask)&1))
    del base
    cfgs=((np.arange(N)[:,None]>>np.arange(n)[None,:])&1).astype(float)*2-1
    return n,N,Sig,cfgs
n,N,Sig,cfgs=setup(2,2)
bt=0.7; h=1e-5
Kp=np.exp((bt+h)*(cfgs@cfgs.T)); Km=np.exp((bt-h)*(cfgs@cfgs.T)); K=np.exp(bt*(cfgs@cfgs.T))
dK=(Kp-Km)/(2*h)
Cker=cfgs@cfgs.T                                  # the kernel  sum_l l_l l'_l
had=Cker*K                                        # Hadamard product
mat=Cker@K                                        # matrix product
print("  ||dK/dbt - Hadamard(C,K)|| = %.3e"%np.linalg.norm(dK-had))
print("  ||dK/dbt - C@K          || = %.3e"%np.linalg.norm(dK-mat))
print()
print("  => only the HADAMARD product is correct.  the matrix product C^{op}K is WRONG.")
print()
print("  === now test the beta_s identity (which IS a matrix product) ===")
bs=1.0; h=1e-5
def m_and_lams(bs,bt):
    Mf=np.exp(bs*Sig)
    T=Mf[:,None]*K*Mf[None,:]; T=(T+T.T)/2
    w=np.linalg.eigvalsh(T); return np.sort(w)[::-1]
w0=m_and_lams(bs,bt); wp=m_and_lams(bs+h,bt); wm=m_and_lams(bs-h,bt)
num=(np.log(wp[1]/wp[0])-np.log(wm[1]/wm[0]))/(2*h)
# prediction: dm/dbs = 2(<Sigma>_1-<Sigma>_2)
Mf=np.exp(bs*Sig); T=Mf[:,None]*K*Mf[None,:]; T=(T+T.T)/2
w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; V=V[:,o]
e1=V[:,0]@(Sig*V[:,0]); e2=V[:,1]@(Sig*V[:,1])
print("  dm/dbs numeric      = %+.8f"%num)
print("  2(<Sigma>_1-<Sigma>_2) = %+.8f"%(2*(e1-e2)))
print("  <Sigma>_1-<Sigma>_2    = %+.8f"%(e1-e2))
print()
print("  => the beta_s identity is CORRECT (factor 2) ; the beta_t identity is FALSE.")
