import numpy as np
PI=np.pi
def lam_pt(th, n=200000):
    x=np.linspace(-PI,PI,n); x=x[np.abs(x)>1e-9]
    c=np.cos(th); s=np.sin(th)
    A=c-np.cos(th+x)-s*x
    r=A/(x*x)
    return 2*r.min(), x[np.argmin(r)]
print("theta   lambda_pt    x*")
for th in (0.0063,0.0111,0.025,0.05,0.1,0.1901,0.2,0.3,0.3380,0.4,0.5,0.6,0.7604):
    l,x=lam_pt(th)
    print("%.4f  %.5f   %7.3f"%(th,l,x))
