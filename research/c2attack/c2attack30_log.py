# c2attack30_log.py -- C2ATTACK-30: log-space (stable, positive) kernel iteration for M6
#   W_k(theta)=sin(theta) w_k(theta);   W_{k+1}=(1/(2 beta Z_1)) int bracket(th,ps) W_k(ps) dps
#   bracket(th,ps) = e^{beta cos(ps-th)} - e^{beta cos(ps+th)}
#                  = e^{beta cos(ps-th)} * ( -expm1( beta*(cos(ps+th)-cos(ps-th)) ) )
#   tracked as phi=log W ; theta-independent beta-dependent normalisations dropped (F' unaffected)
import numpy as np
import time

t0 = time.time()


def grid(N):
    th = (2 * np.arange(N) + 1) * np.pi / (2 * N)
    return th


def phi_profile(beta, m, N=1200, cosD=None, cosS=None, dth=None):
    th = grid(N)
    if cosD is None:
        D = th[:, None] - th[None, :]
        S = th[:, None] + th[None, :]
        cosD = np.cos(D)
        cosS = np.cos(S)
        dth = np.pi / N
    phi = np.log(np.sin(th)) + beta * np.cos(th)
    for k in range(2, m + 1):
        E = beta * cosD
        dE = beta * (cosS - cosD)          # <=0
        with np.errstate(divide='ignore', over='ignore'):
            lb = E + np.log(-np.expm1(dE))  # log bracket
        lb = np.where(dE > -700.0, lb, E)   # expm1 underflow -> bracket = exp(E)
        A = lb + phi[None, :]
        mx = A.max(axis=1, keepdims=True)
        phi = mx[:, 0] + np.log(np.exp(A - mx).sum(axis=1)) + np.log(dth)
    return th, phi


def F_of(beta, m, N=1200):
    th = grid(N)
    D = th[:, None] - th[None, :]
    S = th[:, None] + th[None, :]
    cosD = np.cos(D)
    cosS = np.cos(S)
    dth = np.pi / N
    _, pp = phi_profile(beta * (1 + 0.02), m, N, cosD, cosS, dth)
    _, pm = phi_profile(beta * (1 - 0.02), m, N, cosD, cosS, dth)
    F = -(pp - pm) / (2 * beta * 0.02)
    return th, F


def supF(beta, m, N=1200):
    th, F = F_of(beta, m, N)
    F = F - F[2]
    dF = np.gradient(F, th)
    k = int(np.argmax(dF))
    if 0 < k < len(th) - 1:
        x0, x1, x2 = th[k - 1], th[k], th[k + 1]
        y0, y1, y2 = dF[k - 1], dF[k], dF[k + 1]
        den = (x0 - x1) * (x0 - x2) * (x1 - x2)
        a = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / den
        b = (x2 * x2 * (y0 - y1) + x1 * x1 * (y2 - y0) + x0 * x0 * (y1 - y2)) / den
        xs = -b / (2 * a) if a != 0 else x1
        ys = a * xs * xs + b * xs + (y1 - a * x1 * x1 - b * x1)
    else:
        xs, ys = th[k], dF[k]
    return ys, xs, th, dF


if __name__ == "__main__":
    refs = [(4, 0.1, 6.2344e-5), (4, 10, 0.603264), (4, 80, 0.691433),
            (9, 40, 0.310637), (9, 80, 0.324975), (16, 40, 0.165332)]
    for (m, b, ref) in refs:
        for N in [800, 1200]:
            s, x, th, dF = supF(b, m, N)
            print("m=%-2d beta=%-5s N=%-5d  sup=%.9f at th=%.5f  (ref %.7g) %.1fs" % (
                m, b, N, s, x, ref, time.time() - t0))
