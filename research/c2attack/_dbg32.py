import numpy as np
N=8; M=2*N
xg=-np.pi+(2*np.arange(M)+1)*np.pi/M
th=(2*np.arange(N)+1)*np.pi/M
beta=1.0
K=np.exp(beta*np.cos(2*np.pi*np.arange(M)/M))   # shifted kernel
Wpos=np.sin(th)*np.exp(beta*np.cos(th))
WW=np.zeros(M); WW[N:]=Wpos; WW[:N]=-Wpos[::-1]
C=np.fft.irfft(np.fft.rfft(WW)*np.fft.rfft(K),M)*(2*np.pi/M)  # include dx
print("CPOS",np.round(C[N:],4))
for i in [0,2,6]:
    t=th[i]
    val=sum((np.exp(beta*np.cos(t-psi))-np.exp(beta*np.cos(t+psi)))*Wpos[j]*(np.pi/N) for j,psi in enumerate(th))
    print("theta",round(t,3),"circle",round(C[N+i],5),"interior",round(val,5))
