# quick check: face model m=2, is F'(theta) = E[a3(U_1)] ?
import numpy as np

rng = np.random.default_rng(7)


def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2,
                     a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0], axis=-1)


def qconj(a):
    return a*np.array([1., -1., -1., -1.])


def qrand(n):
    x = rng.normal(size=(n, 4))
    return x/np.linalg.norm(x, axis=1, keepdims=True)


def Vth(th):
    return np.array([np.cos(th), np.sin(th), 0., 0.])


def stats(beta, theta, N=2000000):
    U1 = qrand(N)
    U2 = qmul(qconj(U1), Vth(theta))
    q1 = U1[:, 0]
    q2 = U2[:, 0]
    A = (1-q1)+(1-q2)
    w = np.exp(-beta*A)
    Z = w.sum()
    F = (w*A).sum()/Z
    a3_1 = (w*U1[:, 3]).sum()/Z
    a3_2 = (w*U2[:, 3]).sum()/Z
    # finite difference with common random numbers
    h = 1e-4
    U2p = qmul(qconj(U1), Vth(theta+h))
    U2m = qmul(qconj(U1), Vth(theta-h))
    Ap = (1-q1)+(1-U2p[:, 0])
    Am = (1-q1)+(1-U2m[:, 0])
    wp = np.exp(-beta*Ap)
    wm = np.exp(-beta*Am)
    Fp = (wp*Ap).sum()/wp.sum()
    Fm = (wm*Am).sum()/wm.sum()
    dF = (Fp-Fm)/(2*h)
    # covariance term
    cov = (w*(a3_2-A)*A).sum()/Z if False else (w*U2[:, 3]*A).sum()/Z - a3_2*F
    return F, dF, a3_1, a3_2, cov


for beta in [0.5, 1.0, 2.0]:
    for theta in [0.5, np.pi/2, 2.5]:
        F, dF, a1, a2, cov = stats(beta, theta)
        print("beta=%.1f th=%.2f  F=%.5f  F'=%.5f  E[a3(U1)]=%.5f  E[a3(U2)]=%.5f  Cov(a3(U2),A)=%.5f  F'-E[a3]=%.5f" %
              (beta, theta, F, dF, a1, a2, cov, dF - a2))
