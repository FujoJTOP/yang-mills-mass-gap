import numpy as np
PI=np.pi
def hmin(th, lam, mu, n=3000):
    x=np.linspace(-PI,PI,n); c=np.cos(th)
    return np.min(c-np.cos(th+x)-0.5*lam*x*x-mu*x)
for th in (0.19,0.30,0.338,0.40,0.45,0.50,0.55,0.60):
    best=0; bmu=0
    for lam in np.arange(0.02,0.5,0.005):
        ok=False
        for mu in np.linspace(-1.5,1.5,601):
            if hmin(th,lam,mu,1500)>=-1e-9: ok=True; break
        if ok: best,bmu=lam,mu
    print("theta=%.3f  lam_pointwise=%.3f  mu=%.3f"%(th,best,bmu))
