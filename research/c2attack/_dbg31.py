import numpy as np
N=8; M=2*N
xg=-np.pi+(2*np.arange(M)+1)*np.pi/M
th=(2*np.arange(N)+1)*np.pi/M
K=np.exp(np.cos(xg))
Wpos=np.sin(th)*np.exp(np.cos(th))
WW=np.zeros(M); WW[N:]=Wpos; WW[:N]=-Wpos[::-1]
print("xg",np.round(xg,3))
print("WW",np.round(WW,4))
# direct circular convolution
C=np.array([sum(WW[i]*K[(j-i)%M] for i in range(M)) for j in range(M)])
F=np.fft.irfft(np.fft.rfft(WW)*np.fft.rfft(K),M)
print("direct",np.round(C,4))
print("fft   ",np.round(F,4))
# interior formula
for j in [N,N+2,M-1]:
    t=xg[j]
    val=sum((np.exp(np.cos(t-psi))-np.exp(np.cos(t+psi)))*Wpos[i]*(np.pi/N) for i,psi in enumerate(th))
    print("j",j,"theta",round(t,3),"direct-int",round(C[j]*(np.pi/N),5),"interior",round(val,5))
