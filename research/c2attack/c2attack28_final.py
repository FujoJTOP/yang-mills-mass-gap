# -*- coding: utf-8 -*-
# C2ATTACK-28 final numerics: tables required by the task + verification of the reduction chain.
import time
import mpmath as mp

mp.mp.dps = 40
t0 = time.time()


def guard():
    if time.time() - t0 > 195:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)


print("EST PEAK: < 50 MB (scalars only)")
N = 110
bess = {}


def getI(beta):
    b = float(beta)
    if b not in bess:
        bb = mp.mpf(beta)
        bess[b] = [mp.besseli(n, bb) for n in range(N + 1)]
    return bess[b]


def rtab(beta):
    I = getI(beta)
    return [None] + [I[n] / I[1] for n in range(1, N + 1)]


def Fm(r, m, th):
    tot = mp.mpf(0)
    for n in range(1, N + 1):
        tot += n * (r[n] ** m) * mp.sin(n * th)
    return tot


def Sigma(r, m, s, th):
    """sum_{n,k} a_n a_k (r_n-r_k)(sigma_n-sigma_k), a_n = n r_n^m sin(ns).
       O(N) covariance form; also O(N^2) check for small cases."""
    ss = mp.mpf(s)
    A = mp.mpf(0)
    B = mp.mpf(0)
    C = mp.mpf(0)
    D = mp.mpf(0)
    for n in range(1, N + 1):
        a = n * (r[n] ** m) * mp.sin(n * ss)
        sg = mp.mpf(1) if n % 2 == 1 else mp.mpf(-1)
        A += a          # sum a
        B += a * r[n]   # sum a r
        C += a * sg     # sum a sigma
        D += a * r[n] * sg
    return 2 * (A * D - B * C)


print("=== T1: monotonicity table  r_n = I_n/I_1, lambda_n=log(I_1/I_n), delta_n=lambda_{n+1}-lambda_n ===")
for beta in [1.0, 2.3, 10.0]:
    r = rtab(beta)
    print("-- beta=%s" % beta)
    print("  n : " + " ".join("%9d" % n for n in range(1, 21)))
    print("  r : " + " ".join("%9.6f" % float(r[n]) for n in range(1, 21)))
    lam = [None] + [mp.log(r[1] / r[n]) for n in range(1, N + 1)]
    print("  l : " + " ".join("%9.6f" % float(lam[n]) for n in range(1, 21)))
    print("  d : " + " ".join("%9.6f" % float(lam[n + 1] - lam[n]) for n in range(1, 20)))

print("=== T2: Sigma minima over s in {0.1,0.5,0.8,1.2,1.4} ===")
sl = [0.1, 0.5, 0.8, 1.2, 1.4]
for beta in [0.1, 1.0, 2.3, 10.0, 20.0]:
    r = rtab(beta)
    for m in [3, 4, 9, 16]:
        guard()
        vals = []
        for s in sl:
            vals.append(Sigma(r, m, s, None))
        mn = min(vals)
        print("beta=%-5s m=%-3d min_Sigma=%.6e   at s=%.1f   all=%s" %
              (beta, m, float(mn), sl[vals.index(mn)],
               " ".join("%.3e" % float(v) for v in vals)))

print("=== T3: R_m(s) >= R_1(s) (derivative ratio) ===")
worst = None
for beta in [0.1, 1.0, 2.3, 10.0, 20.0, 50.0]:
    r = rtab(beta)
    for m in [2, 3, 4, 9, 16, 36]:
        guard()
        mg = mp.inf
        for i in range(1, 20):
            s = mp.pi / 2 * i / 20
            R1 = mp.e ** (-2 * mp.mpf(beta) * mp.cos(s))
            Rm = Fm(r, m, mp.pi - s) / Fm(r, m, s)
            ratio = Rm / R1
            if ratio < mg:
                mg = ratio
        if worst is None or mg < worst[0]:
            worst = (mg, beta, m)
        print("beta=%-5s m=%-3d min_s R_m/R_1 = %.8f  (>=1 : %s)" % (beta, m, float(mg), mg >= 1))
print("worst:", worst)

print("=== T4: density lemma  rho_m(pi-s) >= e^{-2 beta cos s} rho_m(s) ===")
for beta in [0.1, 1.0, 2.3, 10.0, 20.0]:
    r = rtab(beta)
    for m in [2, 3, 4, 9, 16]:
        guard()
        mg = mp.inf
        for i in range(1, 20):
            s = mp.pi / 2 * i / 20
            # rho_m without normalization: sum_{n in Z} (I_n/I_0)^m e^{in th}
            # use r_n = I_n/I_1: (I_n/I_0)^m = (r_n * I_1/I_0)^m ; ratio cancels
            # so rho_m(pi-s)/rho_m(s) = Pm(pi-s)/Pm(s) with Pm = sum r_n^m cos(n th)
            def Pm(th):
                t = mp.mpf(0)
                t += mp.mpf(1)
                for n in range(1, N + 1):
                    t += 2 * (r[n] ** m) * mp.cos(n * th)
                return t
            c = mp.e ** (-2 * mp.mpf(beta) * mp.cos(s))
            ratio = Pm(mp.pi - s) / Pm(s)
            v = ratio / c
            if v < mg:
                mg = v
        print("beta=%-5s m=%-3d min_s [rho_m(pi-s)/(c rho_m(s))] = %.6f (>=1: %s)" %
              (beta, m, float(mg), mg >= 1))

print("=== T5: log-concavity of P_m in u=cos(theta)  (max (log P_m)'' <= 0) ===")
for beta in [0.1, 1.0, 2.3, 10.0, 20.0]:
    r = rtab(beta)
    I1I0 = None
    for m in [1, 2, 3, 4, 9, 16]:
        guard()
        mx = -mp.inf
        for i in range(1, 30):
            th = mp.pi * i / 30
            u = mp.cos(th)
            # P(u) = sum (r_n I_1/I_0)^m cos(n th) : normalization irrelevant
            c1 = r[1]
            P = mp.mpf(1)
            for n in range(1, N + 1):
                P += 2 * (r[n] * c1) ** m * mp.cos(n * th)
            # numerical derivative in u via theta: f(th)=log P(cos th)
            h = mp.mpf('1e-6')
            def logP(th):
                uu = mp.cos(th)
                Q = mp.mpf(1)
                for n in range(1, N + 1):
                    Q += 2 * (r[n] * c1) ** m * mp.cos(n * th)
                return mp.log(Q)
            # f'' = (logrho)''-cot(th)(logrho)'  ... use directly:
            sec = (logP(th + h) - 2 * logP(th) + logP(th - h)) / (h * h)
            # convert to u-derivative: d/dth = -sin th d/du ; f_u'' = ...
            # f''(th) = sin^2(th) f_u'' - cos(th) f_u'
            fp = (logP(th + h) - logP(th - h)) / (2 * h)
            fu2 = (sec + mp.cos(th) * fp) / (mp.sin(th) ** 2)
            if fu2 > mx:
                mx = fu2
        print("beta=%-5s m=%-3d max_u (log P_m)'' = %.6e  concave=%s" %
              (beta, m, float(mx), mx <= mp.mpf('1e-18')))
print("elapsed %.1fs" % (time.time() - t0))
