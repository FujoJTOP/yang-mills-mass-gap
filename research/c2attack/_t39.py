import numpy as np, mpmath as mp
mp.mp.dps=25
rng=np.random.default_rng(1)
beta=10.0; Nb=4000000
# sample quaternion U=(q0,q1,q2,q3) with density e^{beta q0}: q0 ~ e^{beta q0} sqrt(1-q0^2) dq0 (since S^3 slice area prop (1-q0^2))
# sample q0 by rejection on [-1,1]
x=rng.uniform(-1,1,Nb); u=rng.uniform(0,1,Nb)
dens=np.exp(beta*x)*np.sqrt(1-x*x); dens/=dens.max()
q0=x[u<dens]
# direction uniform on S^2
z=rng.uniform(-1,1,len(q0)); phi=rng.uniform(0,2*np.pi,len(q0)); s=np.sqrt(1-z*z)
q1,q2,q3=s*np.cos(phi),s*np.sin(phi),z
def mul(a,b):
    # quaternion product
    w1,x1,y1,z1=a; w2,x2,y2,z2=b
    return (w1*w2-x1*x2-y1*y2-z1*z2, w1*x2+x1*w2+y1*z2-z1*y2, w1*y2-x1*z2+y1*w2+z1*x2, w1*z2+x1*y2-y1*x2+z1*w2)
def sample():
    x=rng.uniform(-1,1,1)
    while True:
        xx=rng.uniform(-1,1); uu=rng.uniform(0,1)
        if uu < np.exp(beta*xx)*np.sqrt(1-xx*xx)/(np.exp(beta)*1.0): break
    q0=xx
    z=rng.uniform(-1,1); phi=rng.uniform(0,2*np.pi); s=np.sqrt(1-z*z)
    return (q0,s*np.cos(phi),s*np.sin(phi),z)
N=400000
ps=[sample() for _ in range(N)]
prods=[mul(sample(),p) for p in ps]
th=np.array([np.arccos(np.clip(p[0],-1,1)) for p in prods])
edges=np.linspace(0,np.pi,21); cen=(edges[:-1]+edges[1:])/2
hh,_=np.histogram(th,bins=edges,density=True)
print("beta=",beta)
def g(t):
    y=2*beta*np.cos(t/2); return float(mp.besseli(1,y)/y)
print(" th      hist        closedform(shape)  sin^2*g")
tot=np.sum(hh*np.diff(edges)[0])
for i in range(20):
    print("%.4f  %.6f   %.6f  %.6f"%(cen[i],hh[i]/tot, g(cen[i])/g(cen[0]), np.sin(cen[i])**2*g(cen[i])/(np.sin(cen[0])**2*g(cen[0]))))
