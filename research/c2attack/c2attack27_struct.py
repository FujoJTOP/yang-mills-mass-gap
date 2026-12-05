# C2ATTACK-27 结构探针: psi_m, Z_m, J_m=psi_m-psi_{m-1}, Phi_m=Z_m/Z_{m-1} 的 theta-形状
import time
import numpy as np
from scipy.special import ive

t0 = time.time()
print("EST PEAK: <0.05 GB")
print("DIMCHECK N/A")


def guard(tag=""):
    if time.time() - t0 > 180:
        print("TIME GUARD", tag, "%.0fs" % (time.time() - t0))
        raise SystemExit(3)


NMAX = 400


def coefs(beta):
    iv = ive(np.arange(0, NMAX + 2, dtype=float), beta)
    base = iv[1]
    u = iv / base
    r = np.zeros(NMAX + 2)
    for n in range(1, NMAX + 1):
        if iv[n] > 0:
            r[n] = 0.5 * (iv[n - 1] + iv[n + 1]) / iv[n]
    return u, r


def psi_and_Z(m, betas, thetas, u, r):
    ns = np.arange(1, NMAX + 1, dtype=float)
    uu = u[1:NMAX + 1]
    rr = r[1:NMAX + 1]
    w0 = ns * (uu ** m)
    out_p = np.zeros_like(thetas)
    out_Z = np.zeros_like(thetas)
    for i, th in enumerate(thetas):
        st = np.sin(th)
        if st < 1e-13:
            chi = ns if th < 1.0 else ((-1.0) ** (ns + 1.0)) * ns
        else:
            chi = np.sin(ns * th) / st
        w = w0 * chi
        Zv = np.sum(w)          # propto Z_m
        out_Z[i] = Zv
        out_p[i] = m + m / betas - m * np.dot(w, rr) / Zv
    return out_p, out_Z


def main():
    thetas = np.linspace(1e-3, np.pi - 1e-3, 240)
    for bs in ["1", "2.3", "10", "40"]:
        beta = float(bs)
        u, r = coefs(beta)
        P = {}
        Z = {}
        for m in range(1, 7):
            P[m], Z[m] = psi_and_Z(m, beta, thetas, u, r)
        print("\n=== beta=%s ===" % bs)
        print("m  | min dpsi/dth  max dpsi/dth | J_m: #(J'>0)  minJ' maxJ' | J_m(pi-s)<=J_m(s)?")
        for m in range(2, 7):
            dP = np.diff(P[m]) / np.diff(thetas)
            J = P[m] - P[m - 1]
            dJ = np.diff(J) / np.diff(thetas)
            # mirror test: theta>pi/2 与 pi-theta 配对
            ok = True
            worst = -1e9
            for th in thetas:
                if th > np.pi / 2:
                    th2 = np.pi - th
                    i1 = np.argmin(np.abs(thetas - th))
                    i2 = np.argmin(np.abs(thetas - th2))
                    v = J[i1] - J[i2]     # 需 <=0
                    worst = max(worst, v)
                    if v > 1e-9:
                        ok = False
            print("%d  | %+11.4e %+11.4e | %3d   %+10.3e %+10.3e | %s (worst=%+.2e)" % (
                m, dP.min(), dP.max(), int(np.sum(dJ > 0)), dJ.min(), dJ.max(), ok, worst))
        # Z 单调性与 log-凹性
        for m in [1, 2, 3, 4]:
            dZ = np.diff(Z[m]) / np.diff(thetas)
            dlZ = np.diff(np.log(Z[m])) / np.diff(thetas)
            ddlZ = np.diff(dlZ) / np.diff(thetas[1:])
            print("   Z_%d: max dZ/dth=%+.3e  max dlogZ/dth=%+.3e  #{(logZ)''>0}=%d" % (
                m, dZ.max(), dlZ.max(), int(np.sum(ddlZ > 0))))
        guard(bs)

    # 具体形状: beta=10 下 J_2, J_3 在若干 theta 的值
    beta = 10.0
    u, r = coefs(beta)
    P = {}
    for m in range(1, 6):
        P[m], _ = psi_and_Z(m, beta, thetas, u, r)
    print("\n=== beta=10: J_m(theta) 抽样 ===")
    idxs = [0, 20, 40, 70, 100, 140, 180, 220, 239]
    print("theta   " + " ".join("%9.4f" % thetas[i] for i in idxs))
    for m in range(2, 6):
        J = P[m] - P[m - 1]
        print("J_%d    " % m + " ".join("%9.4f" % J[i] for i in idxs))
    # Delta_m 形状
    print("\n=== beta=10: Delta_m(s) 抽样 (s<pi/2) ===")
    for m in range(1, 6):
        row = []
        for s in [0.05, 0.3, 0.6, 0.9, 1.2, 1.4, 1.55]:
            i1 = np.argmin(np.abs(thetas - (np.pi - s)))
            i2 = np.argmin(np.abs(thetas - s))
            row.append(P[m][i1] - P[m][i2])
        print("m=%d " % m + " ".join("%9.5f" % v for v in row))
    guard("end")
    print("\ndone %.1fs" % (time.time() - t0))


main()
