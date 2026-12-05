# C2ATTACK-15c: 面最小能否在"指定一个角 plaquette"的约束下仍达到 phi_b?
import numpy as np
from scipy.optimize import minimize
src = open('research/c2attack/c2attack15_face.py', encoding='utf-8').read()
exec(src.split("# ---------------- pi functional")[0])
def phi_b(theta,b): return b*b*(1.0-np.cos(theta/(b*b)))
rng = np.random.default_rng(23)

def face_action_with_P00(params, V, b, U0):
    """b=2 only. Free: u00,u10? we use: choose u00 free (u10=V1 u00^{-1}? product u00 u10=V1 => u10=u00^{-1}V1),
       u01,u11 interior horizontal row1; v00 free (v01=v00^{-1}V4), v20 free (v21=v20^{-1}V2), u02 free (u12=u02^{-1}V3).
       P00 equation solved for v10 = u00^{-1} U0 v00 u01.
       Free vars: u00,u01,u11,v00,v20,u02 (6 elements=18 params), plus v11? interior v at (1,1) is free.
       Actually interior v: v[1][0]=v10 (determined), v[1][1]=v11 free. So free: u00,u01,u11,v00,v20,u02,v11 = 7 elements."""
    k=0
    def get():
        nonlocal k
        q=qto(params[3*k:3*k+3]); k+=1; return q
    u00=get(); u01=get(); u11=get(); v00=get(); v20=get(); u02=get(); v11=get()
    u10 = qmul(qinv(u00), V[0])
    u12 = qmul(qinv(u02), V[2])
    v01 = qmul(qinv(v00), V[3])
    v21 = qmul(qinv(v20), V[1])
    v10 = qmul(qmul(qinv(u00), U0), qmul(v00, u01))
    # check P00
    P00 = qmul(qmul(u00,v10), qmul(qinv(u01),qinv(v00)))
    # plaquettes
    P10 = qmul(qmul(u10,v20), qmul(qinv(u11),qinv(v10)))
    P01 = qmul(qmul(u01,v11), qmul(qinv(u02),qinv(v01)))
    P11 = qmul(qmul(u11,v21), qmul(qinv(u12),qinv(v11)))
    S = sum(1.0-0.5*qtr(P) for P in [P00,P10,P01,P11])
    pen = 100.0*(angle(qmul(qinv(U0),P00)))**2
    return S+pen

b=2
print("=== prescribed corner plaquette P00=U0 (b=2) ===")
worst=0; fails=0; tot=0
for trial in range(6):
    V=[haar() for _ in range(4)]
    VP=qmul(qmul(V[0],V[1]),qmul(qinv(V[2]),qinv(V[3])))
    thP=angle(VP)
    target=phi_b(thP,b)
    # prescribed U0 with class angle thP/4, random axis
    ax=rng.normal(size=3); ax/=np.linalg.norm(ax)
    U0=qexp((thP/4)*2*ax)  # class angle = |x|/2 = thP/4
    assert abs(angle(U0)-thP/4)<1e-12, (angle(U0), thP/4)
    best=1e9
    for rep in range(8):
        x0=rng.normal(scale=0.7,size=3*7)
        res=minimize(lambda x: face_action_with_P00(x,V,b,U0),x0,method='L-BFGS-B',
                     options={'maxiter':5000,'ftol':1e-16,'gtol':1e-12})
        best=min(best,res.fun)
    tot+=1
    if best-target>1e-6: fails+=1
    print(" trial %d: theta=%.5f target=%.8f min_with_U0=%.8f gap=%+.2e"%(trial,thP,target,best,best-target))
    worst=max(worst,best-target)
print(" worst gap=%+.3e   fails=%d/%d"%(worst,fails,tot))
