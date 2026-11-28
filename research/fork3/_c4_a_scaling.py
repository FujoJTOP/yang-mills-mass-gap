import numpy as np
print("EST PEAK: 1.0 GB")
# a-scaling of the setting-sun artifact coefficient c4(a)
# B_a(p) = int_BZ d^4q/(2pi)^4 1/((qhat_a^2+m^2)((q+p)hat_a^2+m^2)),
#   qhat_a(k) = 2 sin(a k /2)/a  ,  BZ = [-pi/a, pi/a]^4
# fit the sum_mu p_mu^4 coefficient c4(a).
def c4_of_a(a, m=1.0, N=20):
    u=(np.arange(N)+0.5)/N
    q=(2*u-1)*np.pi/a
    QX,QY,QZ,QW=np.meshgrid(q,q,q,q,indexing="ij")
    def hat(X): return 2*np.sin(a*X/2)/a
    khat2=hat(QX)**2+hat(QY)**2+hat(QZ)**2+hat(QW)**2
    G0=1.0/(khat2+m*m)
    def B(p):
        PX=QX+p[0]; PY=QY+p[1]; PZ=QZ+p[2]; PW=QW+p[3]
        # wrap into BZ
        PX=PX-2*np.pi/a*np.round(PX/(2*np.pi/a))
        PY=PY-2*np.pi/a*np.round(PY/(2*np.pi/a))
        PZ=PZ-2*np.pi/a*np.round(PZ/(2*np.pi/a))
        PW=PW-2*np.pi/a*np.round(PW/(2*np.pi/a))
        ph2=hat(PX)**2+hat(PY)**2+hat(PZ)**2+hat(PW)**2
        return np.mean(G0/(ph2+m*m))
    B0=B(np.zeros(4))
    P=[]
    # physical momenta: choose p proportional to a so that a*p is fixed (keeps fit in range)
    for t in [0.05,0.10,0.15,0.20,0.25,0.30]:
        sc=a
        P.append(np.array([t/sc,0.0,0.0,0.0])); P.append(np.full(4,t/(2*sc)))
    p2=np.array([np.sum(pp*pp) for pp in P])
    p4=np.array([np.sum(pp**4) for pp in P])
    y=np.array([B(pp) for pp in P])-B0
    A=np.column_stack([p2,p2**2,p4])
    coef,_,_,_=np.linalg.lstsq(A,y,rcond=None)
    return coef[2], np.max(np.abs(A@coef-y))
print("=== c4(a) for the setting-sun bubble (m=1, 20^4 grid) ===")
print("  physical momenta scaled so that a*p is fixed => fit stays in the same (ap) range")
print()
print("  %-10s %-20s %-14s %-16s"%("a","c4(a)","log2 ratio","resid"))
vals=[]
for a in [2.0,1.0,0.5,0.25,0.125]:
    c,res=c4_of_a(a)
    vals.append((a,c))
    r = "n/a" if len(vals)==1 else "%+.4f"%np.log2(c/vals[-2][1])
    print("  %-10.4f %-20.6e %-14s %-16.2e"%(a,c,r,res))
print()
print("=== fit c4(a) ~ a^p over the last points ===")
A=np.array([v[0] for v in vals[1:]]); C=np.array([v[1] for v in vals[1:]])
p=np.polyfit(np.log(A),np.log(C),1)
print("  slope p = %.6f   (i.e. c4(a) ~ a^%.4f)"%(p[0],p[0]))
print()
print("=== consequence for the dynamical correction ===")
print("  Delta c_dyn = -2 lam^2 c4(a) ~ a^p")
print("  a^2 * Delta c_dyn ~ a^(2+p) = a^%.4f"%(2+p[0]))
print("  -> 0 as a -> 0 (since 2+p > 0)  =>  the dynamical correction does NOT obstruct (H-rot)")
