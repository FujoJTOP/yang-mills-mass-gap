import mpmath as mp, time
mp.mp.dps=40
PI=mp.pi
def rho_(beta, nt):
    I1=mp.besseli(1,beta); return [mp.mpf(0)]+[n*mp.besseli(n,beta)/I1 for n in range(1,nt+1)]+[mp.mpf(0)]
def Zs(psi,rho,k):
    st=mp.sin(psi); ct=mp.cos(psi); s=mp.mpf(0)
    for n in range(1,len(rho)-1):
        chi=mp.mpf(n) if abs(st)<mp.mpf('1e-25') and ct>=0 else (mp.mpf(((-1)**(n+1))*n) if abs(st)<mp.mpf('1e-25') else mp.sin(n*psi)/st)
        s+=rho[n]**k*mp.mpf(n)**(1-k)*chi
    return s
def F1(th,beta,m,rho,ng):
    a=mp.cos(th); sa=mp.sin(th); k=m-1; num=mp.mpf(0); den=mp.mpf(0)
    for j in range(1,ng):
        psi=PI*mp.mpf(j)/ng; w=mp.cos(psi); sw=mp.sin(psi); kap=beta*sa*sw
        g=mp.e**(-beta*(1-a*w))*(mp.sinh(kap)/kap if kap>mp.mpf('1e-25') else mp.mpf(1))
        L=(1/mp.tanh(kap)-1/kap) if kap>mp.mpf('1e-25') else kap/3
        wt=Zs(psi,rho,k)*g*mp.sin(psi)**2
        den+=wt; num+=wt*(a*w+sa*sw*L)
    return m*(1-num/den)
for nt in (60,100,144,180,240):
    rho=rho_(10,nt)
    print('nterms=%3d  F_1d(m=9,b=10,th=2.4)=%s' % (nt, mp.nstr(F1(mp.mpf('2.4'),10,9,rho,120),14)))
print('target F_char = 1.51673827841365')
