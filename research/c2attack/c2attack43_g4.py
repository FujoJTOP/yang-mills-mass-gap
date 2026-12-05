# C2ATTACK-43d : 剖面 (Delta, delta, psi')  与 m-单调性 / 两条新归约的数值检验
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

NGRID = 241
sg = np.linspace(0.0, 0.5*np.pi, NGRID)
sgm = [mp.mpf(float(v)) for v in sg]

print("=== 剖面：m=4 ===")
print(" beta    min psi'(th)   max_s Delta_delta   argmax   max_s(Delta-2cos)   pi(delta)")
for beta in [0.3, 1.0, 2.3, 5.0, 10.0, 15.0, 20.76, 50.0]:
    nmax, A, B = tables(4, beta)
    # psi on full (0,pi): use s-grid and mirror
    ps_s = [psi_at(t, 4, beta, nmax, A, B) for t in sgm]
    ps_m = [psi_at(mp.pi - t, 4, beta, nmax, A, B) for t in sgm]
    # psi' via dense grid
    h = mp.pi/1200
    ths = [k*h for k in range(1, 1200)]
    pv = [psi_at(t, 4, beta, nmax, A, B) for t in ths]
    dmin = min((pv[k+1]-pv[k-1])/(2*h) for k in range(1, len(pv)-1))
    # Delta(s)=psi(pi-s)-psi(s);  Delta_delta = Delta - Delta_phi
    Dd = []; Dv = []
    for i in range(NGRID):
        s = sgm[i]
        Dl = ps_m[i] - ps_s[i]
        Dph = 4*(mp.cos(s/4) - mp.cos((mp.pi-s)/4))
        Dd.append(Dl - Dph)
        Dv.append(Dl - 2*mp.cos(s))
    imax = max(range(NGRID), key=lambda i: Dd[i])
    jmax = max(range(NGRID), key=lambda i: Dv[i])
    # pi(delta) = (8/pi) int_0^{pi/2} w Delta_delta ds  (w=sin^2 cos)
    xg, wg = np.polynomial.legendre.leggauss(200)
    tg = [mp.mpf(float(v)) for v in (0.25*np.pi*(xg+1.0))]
    wg2 = [mp.mpf(float(v)) for v in (0.25*np.pi*wg)]
    val = mp.mpf(0)
    for t, w in zip(tg, wg2):
        nm2, A2, B2 = nmax, A, B
        Dl = psi_at(mp.pi-t, 4, beta, nm2, A2, B2) - psi_at(t, 4, beta, nm2, A2, B2)
        Dph = 4*(mp.cos(t/4) - mp.cos((mp.pi-t)/4))
        val += (Dl - Dph)*mp.sin(t)**2*mp.cos(t)*w
    print(" %6.2f  %+.3e   %+.6f  s=%.3f   %+.6f  s=%.3f   %+.3e"
          % (beta, dmin, Dd[imax], float(sgm[imax]), Dv[jmax], float(sgm[jmax]), (8/mp.pi)*val))
    guard()

print("=== m-单调性: Delta_m(s) at beta=10 (应随 m 递减) ===")
print("   s      m=1         m=2         m=4         m=9         m=16")
for s in [0.0, 0.3, 0.6, 0.9, 1.2, 1.5708]:
    row = []
    for m in [1, 2, 4, 9, 16]:
        beta = 10.0
        nmax, A, B = tables(m, beta)
        sm = mp.mpf(float(s))
        p1 = psi_at(sm, m, beta, nmax, A, B)
        p2 = psi_at(mp.pi-sm, m, beta, nmax, A, B)
        row.append(p2-p1)
    print("  %.3f  %s" % (s, "  ".join("%.8f"%float(v) for v in row)))
    guard()
print("  (m=1 应 = 2cos s: %.8f %.8f ...)" % (2*np.cos(0.0), 2*np.cos(0.3)))
