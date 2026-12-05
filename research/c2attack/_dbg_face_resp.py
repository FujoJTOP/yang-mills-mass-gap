# check response identity with the correct axis e1 (Vtheta = e^{i theta sigma_1})
import numpy as np

rng = np.random.default_rng(11)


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


def run(beta, theta, N=3000000):
    U1 = qrand(N)
    U1i = qconj(U1)
    U2 = qmul(U1i, Vth(theta))
    q1, q2 = U1[:, 0], U2[:, 0]
    A = (1-q1)+(1-q2)
    w = np.exp(-beta*A)
    Z = w.sum()
    F = (w*A).sum()/Z
    e1 = np.zeros((N, 4))
    e1[:, 1] = 1.0
    nq = qmul(qmul(U1i, e1), U1)
    Aprime = (nq[:, 1:4]*U2[:, 1:4]).sum(axis=1)
    EAp = (w*Aprime).sum()/Z
    cov = (w*(Aprime-EAp)*A).sum()/Z
    h = 1e-4
    U2p = qmul(U1i, Vth(theta+h))
    U2m = qmul(U1i, Vth(theta-h))
    Ap = (1-q1)+(1-U2p[:, 0])
    Am = (1-q1)+(1-U2m[:, 0])
    wp = np.exp(-beta*Ap)
    wm = np.exp(-beta*Am)
    Fp = (wp*Ap).sum()/wp.sum()
    Fm = (wm*Am).sum()/wm.sum()
    dF = (Fp-Fm)/(2*h)
    return F, dF, EAp, cov, EAp-beta*cov, dF-(EAp-beta*cov)


for beta in [0.5, 1.0, 2.0]:
    for theta in [0.5, np.pi/2, 2.5]:
        F, dF, EAp, cov, chk, res = run(beta, theta)
        print("beta=%.1f th=%.2f  F=%.5f Fp=%.5f  E[Ap]=%.5f  Cov=%.5f  E-bCov=%.5f  res=%.2e" %
              (beta, theta, F, dF, EAp, cov, chk, res))
