# debug: check face minimizer plaquette angles and tiling product
import numpy as np
from scipy.optimize import minimize, least_squares
import sys
sys.path.insert(0,'research/c2attack')
exec(open('research/c2attack/c2attack15_face.py', encoding='utf-8').read().split("# ---------------- pi functional")[0])

rng = np.random.default_rng(7)
def phi_b(theta,b): return b*b*(1.0-np.cos(theta/(b*b)))

def build(params, V, b):
    nfree = 4*(b-1) + 2*b*(b-1)
    k = 0
    u = [[None]*(b+1) for _ in range(b)]
    v = [[None]*(b) for _ in range(b+1)]
    def get():
        nonlocal k
        q = qto(params[3*k:3*k+3]); k += 1; return q
    for i in range(b-1): u[i][0] = get()
    for i in range(b-1): u[i][b] = get()
    for j in range(b-1): v[0][j] = get()
    for j in range(b-1): v[b][j] = get()
    for j in range(1,b):
        for i in range(b): u[i][j] = get()
    for j in range(b):
        for i in range(1,b): v[i][j] = get()
    w = np.array([1.0,0,0,0])
    for i in range(b-1): w = qmul(w, u[i][0])
    u[b-1][0] = qmul(qinv(w), V[0])
    w = np.array([1.0,0,0,0])
    for i in range(b-1): w = qmul(w, u[i][b])
    u[b-1][b] = qmul(qinv(w), V[2])
    w = np.array([1.0,0,0,0])
    for j in range(b-1): w = qmul(w, v[0][j])
    v[0][b-1] = qmul(qinv(w), V[3])
    w = np.array([1.0,0,0,0])
    for j in range(b-1): w = qmul(w, v[b][j])
    v[b][b-1] = qmul(qinv(w), V[1])
    return u,v

def action(params,V,b):
    u,v = build(params,V,b)
    S=0.0; Ps=[]
    for i in range(b):
        for j in range(b):
            P = qmul(qmul(u[i][j], v[i+1][j]), qmul(qinv(u[i][j+1]), qinv(v[i][j])))
            Ps.append(P); S += 1.0-0.5*qtr(P)
    return S,Ps

b=2
for trial in range(3):
    V=[haar() for _ in range(4)]
    VP=qmul(qmul(V[0],V[1]),qmul(qinv(V[2]),qinv(V[3])))
    thP=angle(VP)
    best=1e9;bx=None
    for rep in range(12):
        x0=rng.normal(scale=0.8,size=3*(4*(b-1)+2*b*(b-1)))
        res=minimize(lambda x: action(x,V,b)[0],x0,method='L-BFGS-B',options={'maxiter':5000,'ftol':1e-16,'gtol':1e-14})
        if res.fun<best: best=res.fun;bx=res.x
    S,Ps=action(bx,V,b)
    eps=[angle(P) for P in Ps]
    # check tiling products in various orders
    prod1 = Ps[0]
    for P in Ps[1:]: prod1=qmul(prod1,P)
    print("theta_P=%.6f phi=%.8f  S=%.10f  eps=%s"%(thP,phi_b(thP,b),S,np.round(eps,6)))
    print("   sum eps=%.6f  angle(prod all)=%.6f  angle(VP)=%.6f  angle(VP^-1 prod)=%.6f"%(
        sum(eps), angle(prod1), thP, angle(qmul(qinv(VP),prod1))))
    # residual of uniform
    U0=qroot(VP,b*b)
    def resid(x):
        _,Ps2=action(x,V,b)
        out=[]
        for P in Ps2:
            out.extend(qlog(qmul(qinv(U0),P)))
        return np.array(out)
    print("   resid at bestx: %.3e   U0 angle=%.6f"%(np.linalg.norm(resid(bx)), angle(U0)))
