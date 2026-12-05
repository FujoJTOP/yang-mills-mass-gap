# C2ATTACK-43c : (G) 结构（修正 U 递推 off-by-one）
#   psi_m(th) = m(1+1/beta) - m*N/D
#   f'(beta) = pi(psi_beta) = (8m/pi) int_0^pi (N/D) sin^2 cos      [(G) <=> f'<=1]
#   pi(phi_b) = (8/3pi) int sin(th/m) sin^3 ;  delta = psi - phi_b >= 0
import time
t0 = time.time()
def guard():
    if time.time() - t0 > 210:
        print("TIME GUARD: abort at %.0fs" % (time.time()-t0)); raise SystemExit(3)
print("EST PEAK: 0.05 GB  (mpmath dps=55)")
import numpy as np
import mpmath as mp
mp.mp.dps = 55

xgl, wgl = np.polynomial.legendre.leggauss(160)
THm = [mp.mpf(t) for t in (0.5*np.pi*(xgl+1.0))]
WTm = [mp.mpf(w) for w in (0.5*np.pi*wgl)]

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
        U = Um1                      # chi_n = U_{n-1}
        D += A[n]*U; N += B[n]*U
        Un = 2*c*Um1 - Um2
        Um2, Um1 = Um1, Un
    return m*(1+1/beta) - m*N/D, N/D

def piphi(m):
    return (8/(3*mp.pi))*mp.quad(lambda t: mp.sin(t/m)*mp.sin(t)**3, [0, mp.pi])

print("=== V: 与库内已知值对照 (m=4) ===")
for beta, want in [(1.0, 0.0491643501), (2.3, 0.2130044299), (10.0, 0.3391424402), (20.0, 0.3944040872)]:
    nmax, A, B = tables(4, beta)
    R = [psi_at(t, 4, beta, nmax, A, B)[1] for t in THm]
    fint = (8*4/mp.pi)*mp.fsum([r*mp.sin(t)**2*mp.cos(t)*w for r, t, w in zip(R, THm, WTm)])
    print("  beta=%5.2f  f'=%.10f   (C2ATTACK-18 表 V2 的 f'=%.10f)" % (beta, fint, want))
print("  (注: C2ATTACK-18 V2 的四个数是 2D 模型的 f'(1..4); 下面 M6 的峰值应 0.42984212 @ 20.76)")
nmax, A, B = tables(4, 20.76)
R = [psi_at(t, 4, 20.76, nmax, A, B)[1] for t in THm]
f2076 = (8*4/mp.pi)*mp.fsum([r*mp.sin(t)**2*mp.cos(t)*w for r, t, w in zip(R, THm, WTm)])
print("  beta=20.76 f'=%.10f   (C2ATTACK-16: 0.42984212)" % f2076)

print("=== 主表 ===")
print("  m   beta      f'(beta)      1-f'        pi(delta)     Delta(0)    max_{th>pi/2}delta  delta(0)")
for m in [4, 9, 16]:
    for beta in [0.3, 1, 2.3, 5, 10, 15, 20.76, 30, 50, 80]:
        nmax, A, B = tables(m, float(beta))
        R = [psi_at(t, m, beta, nmax, A, B)[1] for t in THm]
        fint = (8*m/mp.pi)*mp.fsum([r*mp.sin(t)**2*mp.cos(t)*w for r, t, w in zip(R, THm, WTm)])
        psi = [psi_at(t, m, beta, nmax, A, B)[0] for t in THm]
        d = [psi[i] - m*(1-mp.cos(THm[i]/m)) for i in range(len(THm))]
        hi = [d[i] for i in range(len(THm)) if THm[i] > mp.pi/2]
        psi0 = psi_at(mp.mpf('1e-10'), m, beta, nmax, A, B)[0]
        psipi = psi_at(mp.pi - mp.mpf('1e-10'), m, beta, nmax, A, B)[0]
        print("  %2d %6.2f  %12.9f  %10.7f  %+.3e  %10.7f  %10.6f  %10.6f"
              % (m, beta, fint, 1-fint, fint-piphi(m), psipi-psi0, max(hi), psi0))
        guard()
