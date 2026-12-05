# c2attack30_kernel.py -- C2ATTACK-30: stable positive-kernel iteration for M6 profiles
#   w_k(theta) = density (w.r.t. Haar) of product of k iid vMF(beta) elements on SU(2)
#   kernel:  w_{k+1}(th) = int K(th,ps) w_k(ps) (2/pi) sin^2 ps dps ,  K = sin th/(2 beta sin ps) * (e^{beta cos(ps-th)} - e^{beta m(ps,th)})
#   normalised as:  w_{k+1}(th) = [1/(2 beta sin th)] int sin(ps) (e^{beta cos(ps-th)} - e^{beta m}) w_k(ps) dps
#   m(ps,th) = -1 (ps+th<=pi) ; = cos(ps+th) (ps+th>pi)
import numpy as np
import time

t0 = time.time()


def profile(beta, m, N=1200, want_derivs=False, hrel=0.04):
    """return th grid, log w (normalised to max 0), F=-dlog w/dbeta (theta-const),
    and optionally F' = d/dtheta F via central differences."""
    th = (np.arange(N) + 0.5) * np.pi / N
    dth = np.pi / N
    sth = np.sin(th)

    def iterate(beta_):
        w = np.exp(beta_ * np.cos(th))          # w_1
        w /= w.max()
        for k in range(2, m + 1):
            v = sth * w                          # sin(psi) w(psi)
            # A_ij = exp(beta cos(th_i - ps_j))
            D = th[:, None] - th[None, :]
            A = np.exp(beta_ * np.cos(D))
            # branch: mval = -1 if ps+th <= pi else cos(ps+th)
            S = th[:, None] + th[None, :]
            mval = np.where(S <= np.pi, -1.0, np.cos(S))
            B = np.exp(beta_ * mval)
            Kern = (A - B) * (v[None, :] * dth) / (2 * beta_ * sth[:, None])
            w = Kern.sum(axis=1)
            w = np.maximum(w, 0.0)
            w /= w.max()
        return np.log(w)

    lw_p = iterate(beta * (1 + hrel))
    lw_m = iterate(beta * (1 - hrel))
    F = -(lw_p - lw_m) / (2 * beta * hrel)
    return th, F


def sup_dF(beta, m, N=1200, hrel=0.04, dth_fd=0.004):
    th, F = profile(beta, m, N, hrel=hrel)
    # derivative of F wrt theta by local quadratic fit at each grid point (3-point)
    dF = np.gradient(F, th)
    k = np.argmax(dF)
    # quadratic refine around k using neighbouring 3 points
    if 0 < k < len(th) - 1:
        x0, x1, x2 = th[k - 1], th[k], th[k + 1]
        y0, y1, y2 = dF[k - 1], dF[k], dF[k + 1]
        denom = (x0 - x1) * (x0 - x2) * (x1 - x2)
        a = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / denom
        b = (x2 * x2 * (y0 - y1) + x1 * x1 * (y2 - y0) + x0 * x0 * (y1 - y2)) / denom
        xs = -b / (2 * a) if a != 0 else x1
        ys = a * xs * xs + b * xs + (y1 - a * x1 * x1 - b * x1)
    else:
        xs, ys = th[k], dF[k]
    return dF, th, xs, ys


if __name__ == "__main__":
    # validation against known values (C2ATTACK-24, dps=80 character series)
    for (m, b, ref) in [(4, 10, 0.603264), (4, 80, 0.691433), (9, 40, 0.310637)]:
        for N in [800, 1200, 1600]:
            for hrel in [0.02, 0.04]:
                dF, th, xs, ys = sup_dF(b, m, N=N, hrel=hrel)
                print("m=%d beta=%-4s N=%-5d hrel=%.2f  sup=%s at th=%s  (ref %s)  %.1fs" % (
                    m, b, N, hrel, "%.9f" % ys, "%.5f" % xs, ref, time.time() - t0))
