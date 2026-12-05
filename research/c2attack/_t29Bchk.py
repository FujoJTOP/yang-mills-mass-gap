import mpmath as mp
mp.mp.dps=140
PI=mp.pi
_ih={}
def get_ih(beta):
    key=str(beta)
    if key not in _ih:
        NM=int(1.6*float(beta))+90
        e=mp.e**(-mp.mpf(beta))
        _ih[key]=(NM,[mp.besseli(n,mp.mpf(beta))*e for n in range(NM+2)])
    return _ih[key]
def resid(beta,m,t):
    beta=mp.mpf(beta); NM,ih=get_ih(beta); i1=ih[1]
    S=mp.mpf(0)
    for n in range(1,NM+1):
        S+=mp.mpf(n)*(ih[n]/i1)**m*mp.sin(n*t)
    L=mp.log(2)+m*beta+m*mp.log(i1)+mp.log(S)
    c=mp.cos(t/m)
    main=beta*m*c+mp.log(beta)-mp.mpf(m-1)/2*mp.log(beta*c)+mp.log(mp.sin(t/m))
    return beta*(L-main)
def extrap(m,t,t0,betas):
    ds=[resid(b,m,t)-resid(b,m,t0) for b in betas]
    bs=[mp.mpf(b) for b in betas]
    A=mp.matrix(3,3); rhs=mp.matrix(3,1)
    for i in range(3):
        for j in range(3):
            A[i,j]=sum((1/b)**(i+j) for b in bs)
        rhs[i]=sum((1/b)**i*d for b,d in zip(bs,ds))
    return mp.lu_solve(A,rhs)[0]
def Bf(t,m):
    c=mp.cos(t/m); s=mp.sin(t/m)
    return mp.mpf(m-1)*(m-5)/(8*m*c)+mp.mpf(m-1)*(m-2)/(12*m)*s**2/c**3
t0=mp.mpf("0.4")
for m in (2,3,4,5):
    worst=0
    for ts in ("0.8","1.2","1.7","2.2"):
        t=mp.mpf(ts)
        dB=extrap(m,t,t0,[40,80,160])
        pred=Bf(t,m)-Bf(t0,m)
        err=abs(dB-pred)
        worst=max(worst,err)
        print("m=%d t=%s dB=%-16s pred=%-16s err=%s"%(m,ts,mp.nstr(dB,10),mp.nstr(pred,10),mp.nstr(dB-pred,4)))
    print("   -> m=%d worst |err| = %s"%(m,mp.nstr(worst,4)))
