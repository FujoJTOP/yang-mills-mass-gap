"""Direct Monte Carlo for the 2x2 patch (2D lattice) to validate the character series
   Z_b(V) = sum_n fhat_n^m chi_n(V)/n^{I},  I = #interior links.

Geometry: vertices (i,j), i,j=0,1,2; horizontal links H[i,j] from (i,j)->(i+1,j),
vertical V[i,j] from (i,j)->(i,j+1). Plaquette (i,j) = H[i,j] V[i+1,j] H[i,j+1]^-1 V[i,j]^-1.
Boundary links fixed (identity except one carrying the twist V_theta).
Interior links: H[0,1], H[1,1], V[1,0], V[1,1].
"""
import numpy as np, time
t0 = time.time()
def guard():
    if time.time()-t0 > 200:
        print("TIME GUARD"); raise SystemExit(3)
print("EST PEAK: %.3f GB" % (3e6*4*8*3/1e9))

rng = np.random.default_rng(12345)

def rand_su2(n):
    v = rng.normal(size=(n, 4))
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    return v          # (a,b,c,d) = a I + i (b sigma_x + c sigma_y + d sigma_z)

def mul(p, q):
    a1,b1,c1,d1 = p[...,0],p[...,1],p[...,2],p[...,3]
    a2,b2,c2,d2 = q[...,0],q[...,1],q[...,2],q[...,3]
    return np.stack([
        a1*a2-b1*b2-c1*c2-d1*d2,
        a1*b2+b1*a2+c1*d2-d1*c2,
        a1*c2-b1*d2+c1*a2+d1*b2,
        a1*d2+b1*c2-c1*b2+d1*a2], axis=-1)

def inv(p):
    return np.stack([p[...,0], -p[...,1], -p[...,2], -p[...,3]], axis=-1)

def tr(p):
    return 2*p[...,0]           # Re tr

def run(beta, theta, N=400000, chunk=40000):
    # twist on boundary link H[2,0] (right edge, bottom row)
    ang = theta
    twist = np.array([np.cos(ang/2), 0, 0, np.sin(ang/2)])
    tot = 0.0; totS = 0.0; totS2 = 0.0
    done = 0
    while done < N:
        n = min(chunk, N-done)
        H = {}
        V = {}
        one = np.array([1.0,0,0,0])
        for i in range(3):
            for j in range(3):
                if i < 2:
                    H[(i,j)] = np.broadcast_to(one, (n,4)).copy()
                if j < 2:
                    V[(i,j)] = np.broadcast_to(one, (n,4)).copy()
        # interior links random
        for key in [(0,1),(1,1)]:
            H[key] = rand_su2(n)
        for key in [(1,0),(1,1)]:
            V[key] = rand_su2(n)
        H[(2,0)] = np.broadcast_to(one, (n,4)).copy()
        V[(2,0)] = np.broadcast_to(twist, (n,4)).copy()   # boundary twist (used by plaquette (1,0))
        S = np.zeros(n)
        for i in range(2):
            for j in range(2):
                P = mul(mul(mul(H[(i,j)], V[(i+1,j)]), inv(H[(i,j+1)])), inv(V[(i,j)]))
                c = np.clip(tr(P)/2, -1, 1)
                S += 1 - c
        w = np.exp(-beta*S)
        tot += w.sum(); totS += (w*S).sum(); totS2 += (w*S*S).sum()
        done += n
        guard()
    Z = tot/N; F = totS/tot
    return Z, F

if __name__ == '__main__':
    for beta in [1.0, 2.0, 3.0]:
        for theta in [np.pi/2, np.pi]:
            Z, F = run(beta, theta)
            print(" beta=%4.1f theta=%.3f  Z=%.5e  F=%.5f   phi_b=%.5f  delta=%+.5f"
                  % (beta, theta, Z, F, 4*(1-np.cos(theta/4)), F-4*(1-np.cos(theta/4))))
        guard()
