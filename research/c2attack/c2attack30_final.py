# c2attack30_final.py -- C2ATTACK-30: exact-beta-derivative log-space kernel iteration
#   W_k = sin(theta) w_k ;  W_{k+1}(th) = (2 beta Z_1)^{-1} int [e^{b cos(ps-th)}-e^{b cos(ps+th)}] W_k(ps) dps
#   phi_k = log W_k ;  psi_k = d_beta phi_k  (propagated exactly)
#   F(theta) = -d_beta log w_m = -psi_m(theta)  (up to a theta-independent constant)
#   return F and F'=dF/dtheta, sup.
import numpy as np
import time

t0 = time.time()


def run(beta, m, N=1200, return_profile=False):
    th = (2 * np.arange(N) + 1) * np.pi / (2 * N)
    dth = np.pi / N
    D = th[:, None] - th[None, :]
    S = th[:, None] + th[None, :]
    cosD = np.cos(D)
    cosS = np.cos(S)
    dd = cosS - cosD               # <=0
    Ex = beta * cosD
    dE = beta * dd
    # log bracket
    with np.errstate(divide='ignore'):
        lb = Ex + np.log(-np.expm1(dE))
    lb = np.where(dE > -700.0, lb, Ex)
    # d_beta log bracket
    with np.errstate(divide='ignore', invalid='ignore'):
        dlb = cosD + dd / (1.0 - np.exp(-dE))
    dlb = np.where(dE > -700.0, dlb, cosD)
    phi = np.log(np.sin(th)) + beta * np.cos(th)
    psi = np.cos(th)               # d_beta phi_1
    for k in range(2, m + 1):
        A = lb + phi[None, :]
        mx = A.max(axis=1)
        An = A - mx[:, None]
        P = np.exp(An)
        Ssum = P.sum(axis=1)
        phi = mx + np.log(Ssum) + np.log(dth)
        # weighted average of (dlb + psi)
        val = (P * (dlb + psi[None, :])).sum(axis=1) / Ssum
        psi = val - 1.0 / beta
    F = -psi
    F = F - F[2]
    dF = np.gradient(F, th)
    return th, F, dF


def supF(beta, m, N=1200):
    th, F, dF = run(beta, m, N)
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
    return ys, xs, th, F, dF


if __name__ == "__main__":
    refs = [(4, 0.1, 6.2344e-5), (4, 10, 0.603264), (4, 80, 0.691433),
            (9, 40, 0.310637), (9, 80, 0.324975), (16, 40, 0.165332), (16, 80, 0.178841)]
    for (m, b, ref) in refs:
        for N in [800, 1200, 1600]:
            s, x, th, F, dF = supF(b, m, N)
            print("m=%-2d beta=%-5s N=%-5d  sup=%.9f at th=%.5f  (ref %.7g) %.1fs" % (
                m, b, N, s, x, ref, time.time() - t0))
