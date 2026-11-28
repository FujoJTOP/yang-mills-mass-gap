import numpy as np
print("EST PEAK: 0.02 GB")
# minimal debug
d,b,m,lam=1,2,0.7,0.0
nb=b**d; k=nb-1
n=25; L=4.0
ys=np.linspace(-L,L,n); step=ys[1]-ys[0]
Q,_=np.linalg.qr(np.eye(nb)-np.ones((nb,nb))/nb); B=Q[:,1:nb]
print("B shape",B.shape,"B.T@ones =",np.round(B.T@np.ones(nb),12))
Y=np.stack(np.meshgrid(ys,indexing="ij"),axis=-1).reshape(-1,1)
Yv=Y@B.T
print("Yv shape",Yv.shape," max |sum Yv| =",np.max(np.abs(Yv.sum(axis=1))))
for P in (0.0,0.5,1.0):
    x=P/(b**(d/2))
    phi=x+Yv
    F=0.5*m*m*np.sum(phi**2,axis=1)+lam/4.0*np.sum(phi**4,axis=1)
    mx=F.min()
    logI=-mx+np.log(np.exp(-(F-mx)).sum())+k*np.log(step)
    print("P=%.2f  x=%.6f  mx=%.10f  0.5*m^2*P^2=%.10f  logI=%.10f  -logI=%.10f"%(P,x,mx,0.5*m*m*P*P,logI,-logI))
print()
print("=> check whether -logI - (-logI at P=0) equals 0.5*m^2*P^2")
# analytic expectation
for P in (0.5,1.0):
    print("   P=%.2f : expected delta G = %.10f"%(P,0.5*m*m*P*P))
