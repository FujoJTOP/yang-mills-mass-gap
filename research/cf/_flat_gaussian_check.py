import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_flat_gaussian_check.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) algebra; d_s=2 -> NL=2, plaq=1 ; d_s=3 -> NL=3, plaq=3")
P("EST PEAK: ~0.1 GB")
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def retr(q): return 2*q[...,0]
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
def U_from(t,psi,phi):
    return (np.array([np.cos(t),0,0,np.sin(t)]),
            np.array([np.cos(t),np.sin(t)*np.sin(psi),0,np.sin(t)*np.cos(psi)]))
def S2(t0,t1,psi):
    U0,U1=U_from(t0,psi,0.0)
    a=2*U0[0]; b=2*U1[0]; c=retr(qm(U0,U1))
    return 1.0-rc(a,b,c)/2.0
P("")
P("=== test: S ~ A psi^2 near the flat set (psi=0)  [d_s=2, one plaquette] ===")
P("%-8s %-8s %-14s %-14s %-14s"%("theta0","theta1","S(psi=0.02)/psi^2","S(psi=0.01)/psi^2","ratio (should be 4)"))
for (t0,t1) in [(0.5,0.7),(1.0,1.2),(1.5,0.4),(0.3,2.5),(2.0,2.6)]:
    s1=S2(t0,t1,0.02); s2=S2(t0,t1,0.01)
    P("%-8.3f %-8.3f %-14.8f %-14.8f %-14.4f"%(t0,t1,s1/0.02**2,s2/0.01**2,(s1/0.02**2)/(s2/0.01**2)))
P("")
P("  => ratio ~4 means S is quadratic in psi near the flat set => M_f^2 ~ exp(-beta*A*psi^2).")
P("  the measure has sin(psi) ~ psi, so int exp(-beta A psi^2) psi dpsi ~ 1/(2 A beta): ONE power of 1/beta per psi.")
P("")
P("=== d_s=3: three plaquettes, two independent psi angles ===")
P("  flat set = {psi_01 = psi_02 = 0} ; codimension 3 in the 6-dim orbit space (psi01, psi02, and phi decouples).")
def S3(t0,t1,t2,p1,p2,phi):
    U0=np.array([np.cos(t0),0,0,np.sin(t0)])
    U1=np.array([np.cos(t1),np.sin(t1)*np.sin(p1),0,np.sin(t1)*np.cos(p1)])
    U2=np.array([np.cos(t2),np.sin(t2)*np.sin(p2)*np.cos(phi),np.sin(t2)*np.sin(p2)*np.sin(phi),np.sin(t2)*np.cos(p2)])
    tot=0.0
    for (Ui,Uj) in [(U0,U1),(U0,U2),(U1,U2)]:
        a=2*Ui[0]; b=2*Uj[0]; c=retr(qm(Ui,Uj))
        tot+=1.0-rc(a,b,c)/2.0
    return tot
P("  S(psi,psi) for psi small, at several (theta0,theta1,theta2):")
for (t0,t1,t2) in [(0.5,0.7,0.9),(1.0,1.2,0.8),(1.5,0.4,2.0)]:
    v=[]
    for p in (0.04,0.02,0.01):
        v.append(S3(t0,t1,t2,p,p,0.0)/p**2)
    P("     theta=(%.2f,%.2f,%.2f): S/psi^2 = %.8f, %.8f, %.8f  (drift %.2e)"%(t0,t1,t2,v[0],v[1],v[2],abs(v[0]-v[2])/v[2]))
P("")
P("  => S is quadratic in each psi separately near the flat set => TWO powers of 1/beta for d_s=3.")
P("  general: d_s-1 powers of 1/beta => lambda_0 ~ beta^{-(d_s-1)} x (flat integral).")
OUT.close()
