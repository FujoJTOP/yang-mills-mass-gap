import numpy as np
from scipy.special import iv
print("EST PEAK: 0.05 GB")
print("="*78)
print("R150 (round 46): where does m(beta,beta) sit inside the squeeze ?")
print("="*78)
print()
print("  theta := (-ln t12 - m) / (-ln t12 - m_inf)   in [0,1]")
print("  theta=0 -> the LOGARITHMIC end (-ln t12) ; theta=1 -> the EXPONENTIAL end (m_inf)")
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
    return n,N,Sig
def full_m(Lx,Ly,bs,bt):
    n,N,Sig=setup(Lx,Ly)
    cfgs=((np.arange(N)[:,None]>>np.arange(n)[None,:])&1).astype(float)*2-1
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T=Mf[:,None]*K*Mf[None,:]; T=(T+T.T)/2
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
def m_inf(Lx,Ly,bt):
    n,N,Sig=setup(Lx,Ly)
    flat=np.where(Sig>=Sig.max()-1e-9)[0]
    cfgs=((np.arange(N)[:,None]>>np.arange(n)[None,:])&1).astype(float)*2-1
    Kf=np.exp(bt*(cfgs[flat]@cfgs[flat].T))
    w=np.linalg.eigvalsh(Kf); w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
def t12(bt):
    # Z_2 analogue of t_{1/2}: tanh(bt)
    return np.tanh(bt)
print("  %-6s %-14s %-14s %-14s %-10s"%("bt","-ln t12","m(bt,bt)","m_inf","theta"))
for bt in (0.3,0.5,0.8,1.0,1.3,1.6):
    up=-np.log(t12(bt)); m=full_m(2,2,bt,bt); mi=m_inf(2,2,bt)
    th=(up-m)/(up-mi)
    print("  %-6.1f %-14.6f %-14.6f %-14.6e %-10.6f"%(bt,up,m,mi,th))
print()
print("  => theta close to 1 means m(beta,beta) is essentially AT the exponential end,")
print("     i.e. the squeeze is TIGHT and the exponent 4d is the TRUE exponent.")
