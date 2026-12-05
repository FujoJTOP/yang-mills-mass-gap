import numpy as np
beta=1.0
N=3000
ps=np.linspace(1e-6,np.pi-1e-6,N); w=np.sin(ps)**2
# Z_1
Z1=np.trapezoid(np.exp(beta*np.cos(ps))*w,ps)
def Idens(psi,t):
    lo=abs(psi-t); hi=min(np.pi,psi+t,2*np.pi-psi-t)
    if hi<=lo: return 0.0
    return -(np.exp(beta*np.cos(hi))-np.exp(beta*np.cos(lo)))/beta
def kernel_f2(t):
    K=np.array([np.sin(t)*Idens(p,t)/(2*Z1*np.sin(p)) for p in ps])
    f1=np.exp(beta*np.cos(ps))*w/Z1
    return np.trapezoid(K*f1,ps)
def direct(t):
    mu=np.linspace(-1,1,3000)
    PS,MU=np.meshgrid(ps,mu,indexing='ij')
    ce=np.cos(PS)*np.cos(t)-np.sin(PS)*np.sin(t)*MU
    return np.trapezoid(np.trapezoid(np.exp(beta*(np.cos(PS)+ce)),MU,axis=1)*w,ps)/2/Z1**2
ths=[0.05,0.2,0.5,1.0,1.57,2.2,2.8,3.1]
print(" th    kernel_f2(norm)   direct(norm)")
k0=kernel_f2(ths[0]); d0=direct(ths[0])
for t in ths:
    print("%.3f  %.9f  %.9f"%(t, kernel_f2(t)/k0, direct(t)/d0))
