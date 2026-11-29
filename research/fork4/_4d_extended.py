import numpy as np, time
t0=time.time()
print("EST PEAK: 0.5 GB")
print("="*78)
print("R242: 4D Z2 via the dual 4D Ising -- extended K scan of m/sqrt(tau)")
print("="*78)
print()
L=2; Ns=8
idx=lambda x,y,z: ((x*L+y)*L+z)
states=((np.arange(2**Ns)[:,None]>>np.arange(Ns)[None,:])&1).astype(np.int8)*2-1
SS=states@states.T
def EL(twist):
    e=np.zeros(2**Ns,dtype=np.float64)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                i=idx(x,y,z)
                for j in (idx((x+1)%L,y,z),idx(x,(y+1)%L,z),idx(x,y,(z+1)%L)):
                    sgn=1.0
                    if twist and z==(L-1) and j==idx(x,y,(z+1)%L): sgn=-1.0
                    e+=sgn*states[:,i]*states[:,j]
    return e/2.0
Ep=EL(False); Et=EL(True)
print("  %-8s %-16s %-16s %-16s"%("K","m_Ising","tau","m/sqrt(tau)"))
prev=None
for K in (0.05,0.08,0.10,0.15,0.20,0.25,0.30,0.35,0.40):
    if time.time()-t0>190: print("  TIME GUARD"); break
    Tp=np.exp(K*(Ep[:,None]+Ep[None,:])+K*SS); Tp=(Tp+Tp.T)/2
    Tt=np.exp(K*(Et[:,None]+Et[None,:])+K*SS); Tt=(Tt+Tt.T)/2
    wp=np.linalg.eigvalsh(Tp); wp=np.sort(wp)[::-1]
    wt=np.linalg.eigvalsh(Tt); wt=np.sort(wt)[::-1]
    m=-np.log(wp[1]/wp[0])
    tau=-np.log(abs(wt[0])/abs(wp[0]))
    print("  %-8.2f %-16.8e %-16.8e %-16.6e"%(K,m,tau,m/np.sqrt(tau)))
print()
print("  [T] if m/sqrt(tau) decreases monotonically to 0, 4D Z2 is out of the class.")
print("  elapsed %.1fs"%(time.time()-t0))
