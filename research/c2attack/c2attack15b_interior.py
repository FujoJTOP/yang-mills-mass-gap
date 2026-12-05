# C2ATTACK-15b: 给定边界细链（仅固定四条边的乘积），面内自由链能否仍达到 phi_b？
import numpy as np
from scipy.optimize import minimize
import sys
src = open('research/c2attack/c2attack15_face.py', encoding='utf-8').read()
exec(src.split("# ---------------- pi functional")[0])
def phi_b(theta,b): return b*b*(1.0-np.cos(theta/(b*b)))
rng = np.random.default_rng(11)

def build_full(params, V, b):
    """full free boundary + interior (same as face_action)"""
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
    u,v = build_full(params,V,b)
    S=0.0
    for i in range(b):
        for j in range(b):
            P = qmul(qmul(u[i][j], v[i+1][j]), qmul(qinv(u[i][j+1]), qinv(v[i][j])))
            S += 1.0-0.5*qtr(P)
    return S

def build_interior(params, boundary, b):
    """boundary: dict with u[i][0],u[i][b],v[0][j],v[b][j] already fixed; params = interior only"""
    u = [[None]*(b+1) for _ in range(b)]
    v = [[None]*(b) for _ in range(b+1)]
    for i in range(b): u[i][0]=boundary[('u',i,0)]; u[i][b]=boundary[('u',i,b)]
    for j in range(b): v[0][j]=boundary[('v',0,j)]; v[b][j]=boundary[('v',b,j)]
    k=0
    for j in range(1,b):
        for i in range(b):
            u[i][j]=qto(params[3*k:3*k+3]); k+=1
    for j in range(b):
        for i in range(1,b):
            v[i][j]=qto(params[3*k:3*k+3]); k+=1
    return u,v

def action_interior(params,boundary,b):
    u,v = build_interior(params,boundary,b)
    S=0.0
    for i in range(b):
        for j in range(b):
            P = qmul(qmul(u[i][j], v[i+1][j]), qmul(qinv(u[i][j+1]), qinv(v[i][j])))
            S += 1.0-0.5*qtr(P)
    return S

def side_links(V, b_seed):
    """random b links on each side with the given product (returns dict) and build the boundary"""
    V = V
    bl = {}
    for side in range(4):
        # random b-1 links, last determined
        ls = [haar() for _ in range(b_seed-1)]
        w = np.array([1.0,0,0,0])
        for q in ls: w = qmul(w,q)
        ls.append(qmul(qinv(w), V[side]))
        bl[side]=ls
    boundary={}
    for i in range(b_seed):
        boundary[('u',i,0)] = bl[0][i]
        boundary[('u',i,b_seed)] = bl[2][i]
    for j in range(b_seed):
        boundary[('v',0,j)] = bl[3][j]
        boundary[('v',b_seed,j)] = bl[1][j]
    return boundary

print("=== interior-only min given random boundary links (b=2) ===")
b=2
nint = 2*b*(b-1)
worst=0
for trial in range(8):
    V=[haar() for _ in range(4)]
    VP=qmul(qmul(V[0],V[1]),qmul(qinv(V[2]),qinv(V[3])))
    thP=angle(VP)
    bd=side_links(V,b)
    best=1e9
    for rep in range(6):
        x0=rng.normal(scale=0.7,size=3*nint)
        res=minimize(lambda x: action_interior(x,bd,b),x0,method='L-BFGS-B',options={'maxiter':4000,'ftol':1e-16})
        best=min(best,res.fun)
    print(" trial %d: theta=%.5f phi=%.8f interior_min=%.8f gap=%+.2e"%(trial,thP,phi_b(thP,b),best,best-phi_b(thP,b)))
    worst=max(worst,best-phi_b(thP,b))
print(" worst gap = %+.3e"%worst)

print()
print("=== also b=3 ===")
b=3
nint = 2*b*(b-1)
worst=0
for trial in range(5):
    V=[haar() for _ in range(4)]
    VP=qmul(qmul(V[0],V[1]),qmul(qinv(V[2]),qinv(V[3])))
    thP=angle(VP)
    bd=side_links(V,b)
    best=1e9
    for rep in range(4):
        x0=rng.normal(scale=0.7,size=3*nint)
        res=minimize(lambda x: action_interior(x,bd,b),x0,method='L-BFGS-B',options={'maxiter':4000,'ftol':1e-16})
        best=min(best,res.fun)
    print(" trial %d: theta=%.5f phi=%.8f interior_min=%.8f gap=%+.2e"%(trial,thP,phi_b(thP,b),best,best-phi_b(thP,b)))
    worst=max(worst,best-phi_b(thP,b))
print(" worst gap = %+.3e"%worst)
