# c2attack30_fft.py -- C2ATTACK-30: FFT convolution iteration for the M6 profile
#   W_k(theta)=sin(theta) w_k(theta)  (class-angle density, w.r.t. dtheta)
#   W_{k+1} = (1/(2 beta Z_1)) (K * W_k)_circ ,  K(x)=e^{beta cos x}, W odd on [-pi,pi]
#   Z_1 = int_0^pi e^{beta cos} sin^2 ;  F = -d_beta log w_m  (theta-indep. normalisation drops in F')
import numpy as np
import time

t0 = time.time()


def Wm(beta, m, N=2048):
    M = 2 * N
    th = (2 * np.arange(N) + 1) * np.pi / M
    g = np.linspace(0, np.pi, 40001)
    Z1 = np.trapezoid(np.exp(beta * np.cos(g)) * np.sin(g) ** 2, g)
    # shifted kernel: grid x_j=-pi+(2j+1)pi/M ; x_j-x_i=(j-i)*2pi/M
    K = np.exp(beta * np.cos(2 * np.pi * np.arange(M) / M))
    Wpos = np.sin(th) * np.exp(beta * np.cos(th))
    WW = np.zeros(M)
    WW[N:] = Wpos
    WW[:N] = -Wpos[::-1]
    for k in range(2, m + 1):
        WW = np.fft.irfft(np.fft.rfft(WW) * np.fft.rfft(K), M) * (2 * np.pi / M) / (2 * beta * Z1)
        WW /= np.abs(WW).max()
    return th, WW[N:] / np.sin(th), Z1


def profile(beta, m, N=2048, hrel=0.02):
    th, wp, _ = Wm(beta * (1 + hrel), m, N)
    _, wm, _ = Wm(beta * (1 - hrel), m, N)
    return th, -(np.log(wp) - np.log(wm)) / (2 * beta * hrel)


def supF(beta, m, N=2048, hrel=0.02):
    th, F = profile(beta, m, N, hrel)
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
    for (m, b, ref) in [(2, 1, 1.0), (4, 0.1, 6.2344e-5), (4, 10, 0.603264), (4, 80, 0.691433),
                        (9, 40, 0.310637), (9, 80, 0.324975)]:
        for N in [512, 1024, 2048]:
            for hrel in [0.01, 0.02]:
                s, x, th, dF = supF(b, m, N=N, hrel=hrel)
                print("m=%d beta=%-5s N=%-5d hrel=%.2f  sup=%.9f at th=%.5f  (ref %.6g) %.1fs" % (
                    m, b, N, hrel, s, x, ref, time.time() - t0))
