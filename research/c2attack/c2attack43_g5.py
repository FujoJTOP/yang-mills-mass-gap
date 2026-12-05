# C2ATTACK-43e : 收尾数值  (a) m=9,16 的大 beta 峰值 (b) (P) 的贴近度 (c) sup_s Delta_delta
import time
t0 = time.time()
def guard():
    if time.time() - t0 > 210:
        print("TIME GUARD: abort at %.0fs" % (time.time()-t0)); raise SystemExit(3)
print("EST PEAK: 0.05 GB (mpmath dps=50)")
import numpy as np
import mpmath as mp
mp.mp.dps = 50

def tables(m, beta):
    nmax = int(beta + 25*np.sqrt(beta) + 90)
    I = [mp.besseli(n, beta) for n in range(nmax+3)]
    A = [None]*(nmax+1); B = [None]*(nmax+1)
    for n in range(1, nmax+1):
        A[n] = n*I[n]**m
        B[n] = n*I[n]**(m-1)*((I[n-1]+I[n+1])/2)
    return nmax, A, B

def psi_at(th, m, beta, nmax, A, B):
    c = mp.cos(th)
    D = A[1]; N = B[1]
    Um2, Um1 = mp.mpf(1), 2*c
    for n in range(2, nmax+1):
        U = Um1
        D += A[n]*U; N += B[n]*U
        Un = 2*c*Um1 - Um2
        Um2, Um1 = Um1, Un
    return m*(1+1/beta) - m*N/D

xg, wg = np.polynomial.legendre.leggauss(200)
THm = [mp.mpf(float(v)) for v in (0.5*np.pi*(xg+1.0))]
WTm = [mp.mpf(float(v)) for v in (0.5*np.pi*wg)]

def fprime(m, beta):
    nmax, A, B = tables(m, beta)
    R = []
    for t in THm:
        c = mp.cos(t); D = A[1]; N = B[1]; Um2, Um1 = mp.mpf(1), 2*c
        for n in range(2, nmax+1):
            U = Um1; D += A[n]*U; N += B[n]*U
            Un = 2*c*Um1 - Um2; Um2, Um1 = Um1, Un
        R.append(N/D)
    return (8*m/mp.pi)*mp.fsum([r*mp.sin(t)**2*mp.cos(t)*w for r, t, w in zip(R, THm, WTm)])

lim = {9: 0.196232287303, 16: 0.110879599289, 4: 0.429801355592}
print("=== (a) 大 beta 峰值确认: f' - pi(phi_b) ===")
for m, bs in [(9, [30, 40, 50, 60, 100, 160]), (16, [80, 100, 120, 160, 220])]:
    for beta in bs:
        v = fprime(m, float(beta))
        print("  m=%2d beta=%6.1f  f'=%.10f   f'-lim=%+.3e" % (m, beta, v, v-lim[m]))
        guard()

print("=== (b) (P) 的贴近度: Delta_m/(2cos s) , m=4 ===")
print("   s     beta=5     beta=10    beta=20.76  beta=50")
for s in [0.05, 0.2, 0.4, 0.7, 1.0, 1.3, 1.5]:
    row = []
    for beta in [5.0, 10.0, 20.76, 50.0]:
        nmax, A, B = tables(4, beta)
        sm = mp.mpf(s)
        Dl = psi_at(mp.pi-sm, 4, beta, nmax, A, B) - psi_at(sm, 4, beta, nmax, A, B)
        row.append(Dl/(2*mp.cos(sm)))
    print("  %.2f  %s" % (s, "  ".join("%.8f"%float(v) for v in row)))
    guard()

print("=== (c) sup_s Delta_delta (m=4), s-grid 481 ===")
sg = [mp.mpf(float(v)) for v in np.linspace(0, 0.5*np.pi, 481)]
for beta in [2.3, 5.0, 10.0, 15.0, 20.76, 30.0, 50.0, 80.0]:
    nmax, A, B = tables(4, beta)
    best = None; barg = None
    for t in sg:
        Dl = psi_at(mp.pi-t, 4, beta, nmax, A, B) - psi_at(t, 4, beta, nmax, A, B)
        Dph = 4*(mp.cos(t/4) - mp.cos((mp.pi-t)/4))
        val = Dl - Dph
        if best is None or val > best:
            best = val; barg = t
    print("  beta=%6.2f  sup_s Delta_delta = %+.6f  at s=%.3f" % (beta, float(best), float(barg)))
    guard()
print("  预算 (3pi/8)(1-pi(phi_4)) = %.6f" % float((3*mp.pi/8)*(1-lim[4])))
