import time, sys
t0 = time.time()
import numpy as np
print("EST PEAK: 1e-06 GB")
L = 4
rng = np.random.default_rng(7)

def haar(shape):
    q = rng.normal(size=tuple(shape) + (4,))
    q /= np.linalg.norm(q, axis=-1, keepdims=True)
    a, b, c, d = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    U = np.empty(tuple(shape) + (2, 2), dtype=np.complex128)
    U[..., 0, 0] = a + 1j * b
    U[..., 0, 1] = c + 1j * d
    U[..., 1, 0] = -c + 1j * d
    U[..., 1, 1] = a - 1j * b
    return U

def Vtheta(th):
    V = np.zeros((2, 2), dtype=np.complex128)
    V[0, 0] = np.exp(1j * th); V[1, 1] = np.exp(-1j * th)
    return V

z0 = (0, 0, 0, 0); e0 = (1, 0, 0, 0); e1 = (0, 1, 0, 0)

for th in [0.3, np.pi - 0.3]:
    U = haar((4, L, L, L, L))
    D = U[1][z0].copy(); C = U[0][e1].copy(); B = U[1][e0].copy()
    A = Vtheta(th) @ D @ C @ np.conj(B)
    U[0][z0] = A
    V = U[0] @ np.roll(U[1], -1, axis=0) @ np.conj(np.roll(U[0], -1, axis=1)) @ np.conj(U[1])
    val = 0.5 * np.real(V[0, 0, 0, 0, 0, 0] + V[0, 0, 0, 0, 1, 1])
    print("theta=%.6f   0.5*tr(V) = %.12f   cos(theta) = %.12f" % (th, val, np.cos(th)))
    # also check the OTHER plaquettes through link U_0(0): planes (0,2),(0,3) at x, and (0,1),(0,2),(0,3) at x-e_1
    for (mu, nu, site) in [(0, 2, (0,0,0,0)), (0, 3, (0,0,0,0)),
                           (0, 1, (0, 3, 0, 0)), (0, 2, (0, 3, 0, 0)), (0, 3, (0, 3, 0, 0))]:
        Vp = U[mu] @ np.roll(U[nu], -1, axis=mu) @ np.conj(np.roll(U[mu], -1, axis=nu)) @ np.conj(U[nu])
        print("   plaq mu=%d nu=%d site=%s : 0.5tr = %.6f" % (
            mu, nu, site, 0.5 * np.real(Vp[site][0, 0] + Vp[site][1, 1])))
print("done %.1fs" % (time.time() - t0))
