# C2ATTACK-43b : 高精度（mpmath）计算 (G) 的结构
#   psi_m(th) = m(1+1/beta) - m*N/D ,  N=sum n I_n^{m-1}(I_{n-1}+I_{n+1})/2 chi_n , D=sum n I_n^m chi_n
#   f'(beta) = pi(psi_beta) = (8m/pi) int_0^pi (N/D) sin^2 cos   [ (G) <=> f' <= 1 ]
#   pi(phi_b) = (8/3pi) int sin(th/m) sin^3        (beta=infty 极限)
#   pi(delta) = f' - pi(phi_b) ,  delta = psi - phi_b >= 0
import time
t0 = time.time()
def guard():
    if time.time() - t0 > 210:
        print("TIME GUARD: abort at %.0fs" % (time.time()-t0)); raise SystemExit(3)
print("EST PEAK: 0.05 GB  (mpmath, nmax<=600, 100 nodes)")
import numpy as np
import mpmath as mp
mp.mp.dps = 55

xgl, wgl = np.polynomial.legendre.leggauss(120)
TH = 0.5*np.pi*(xgl+1.0); WT = 0.5*np.pi*wgl
THm = [mp.mpf(t) for t in TH]; WTm = [mp.mpf(w) for w in WT]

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
    U0 = mp.mpf(1); U1 = 2*c
    D = A[1]*U0; N = B[1]*U0
    Um2, Um1 = U0, U1
    for n in range(2, nmax+1):
        U = 2*c*Um1 - Um2
        D += A[n]*U; N += B[n]*U
        Um2, Um1 = Um1, U
    return m*(1+1/beta) - m*N/D, N/D

def run(m, beta):
    nmax, A, B = tables(m, beta)
    ps = []; Rs = []
    for th in THm:
        p, R = psi_at(th, m, beta, nmax, A, B)
        ps.append(p); Rs.append(R)
    fint = (8*m/mp.pi)*mp.fsum([R*mp.sin(t)**2*mp.cos(t)*w for R, t, w in zip(Rs, THm, WTm)])
    psi = ps
    # delta = psi - phi_b ,  phi_b = m(1-cos(th/m))
    dmax = max(psi[i] - m*(1-mp.cos(THm[i]/m)) for i in range(len(THm)))
    dmax_hi = max([psi[i] - m*(1-mp.cos(THm[i]/m)) for i in range(len(THm)) if THm[i] > mp.pi/2] or [mp.mpf(0)])
    dmin = min(psi[i] - m*(1-mp.cos(THm[i]/m)) for i in range(len(THm)))
    # psi' sign: finite difference in theta on the same nodes is uneven; use central diff on uniform subgrid
    Ng = 200
    h = mp.pi/(Ng+1)
    ths = [ (j+1)*h for j in range(Ng) ]
    pp = [ psi_at(t, m, beta, nmax, A, B)[0] for t in ths ]
    dmin_slope = min((pp[j+1]-pp[j-1])/(2*h) for j in range(1, Ng-1))
    return fint, psi, dmax, dmax_hi, dmin, dmin_slope

# pi(phi_b)
def piphi(m):
    return (8/(3*mp.pi))*mp.quad(lambda t: mp.sin(t/m)*mp.sin(t)**3, [0, mp.pi])

print("=== pi(phi_b) (beta=infty 极限) ===")
for m in [2,4,9,16]:
    v = piphi(m)
    print("  m=%2d  pi(phi_b)=%.12f   1-pi=%.10f   phi_b(pi)=%.10f" %
          (m, v, 1-v, m*(1-mp.cos(mp.pi/m))))
print("  3pi/8 = %.12f" % (3*mp.pi/8))

print("=== 主表: f'(beta) ,  pi(delta)=f'-pi(phi_b) ,  Delta(0)=psi(pi)-psi(0) ,  max_{th>pi/2}delta , min psi' ===")
M = {4, 9, 16}
for m in [4, 9, 16]:
    print("--- m=%d (b=%d) ---" % (m, int(round(m**0.5))))
    for beta in [0.3, 1, 2.3, 5, 10, 15, 20.76, 30, 60]:
        fint, psi, dmax, dmax_hi, dmin, dslope = run(m, float(beta))
        nmax, A, B = tables(m, float(beta))
        psi0 = psi_at(mp.mpf(1e-8), m, mp.mpf(beta), nmax, A, B)[0]
        psipi = psi_at(mp.pi - mp.mpf(1e-8), m, mp.mpf(beta), nmax, A, B)[0]
        print("  b=%6.2f f'=%.10f  1-f'=%.8f  pi(delta)=%+.3e  D0=%.8f  maxd(hi)=%.6f  dmin=%.5f  min psi'=%+.3e"
              % (beta, fint, 1-fint, fint-piphi(m), psipi-psi0, dmax_hi, dmin, dslope))
        guard()
