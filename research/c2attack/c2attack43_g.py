# C2ATTACK-43 : (G) 的数值结构  f'(beta) = pi(psi_beta) = (8m/pi) * int (N/D) sin^2 cos
# 产品块模型: Z_m(th) = e^{-bm}(2/b)^m sum_n n I_n^m chi_n(th),  chi_n = sin(n th)/sin th
# psi = m(1+1/b) - m (N/D),  N = sum n I_n^{m-1} I_n' chi_n,  D = sum n I_n^m chi_n
# (G)  <=>  f'(beta) <= 1 .
import time, sys
t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time()-t0)); raise SystemExit(3)
print("EST PEAK: 0.10 GB  (grids 400 x nmax<=3000, float64)")
import numpy as np
from scipy.special import ive

def data(m, beta, nmax=None, Ngl=600):
    if nmax is None:
        nmax = int(beta + 25*np.sqrt(beta) + 80)
    i0 = ive(0, beta)
    c = ive(np.arange(nmax+2), beta)/i0           # c[n]=I_n/I_0
    x, w = np.polynomial.legendre.leggauss(Ngl)
    th = 0.5*np.pi*(x+1.0); wt = 0.5*np.pi*w
    co = np.cos(th); sth = np.sin(th)
    U = np.empty((nmax, Ngl))
    U[0] = 1.0
    if nmax > 1: U[1] = 2.0*co
    for k in range(2, nmax):
        U[k] = 2.0*co*U[k-1] - U[k-2]
    n = np.arange(1, nmax+1, dtype=float)[:, None]
    cm = c[1:nmax+1][:, None]**m
    D = np.sum(n*cm*U, axis=0)
    Ipd = 0.5*(c[0:nmax][:, None] + c[2:nmax+2][:, None])
    N = np.sum(n*(c[1:nmax+1][:, None]**(m-1))*Ipd*U, axis=0)
    R = N/D
    fint = (8.0*m/np.pi)*np.sum(R*sth**2*co*wt)
    # psi profile on same nodes: psi = m(1+1/beta) - m R
    psi = m*(1.0+1.0/beta) - m*R
    return th, psi, fint, R

def delta_profile(m, beta, N=4001):
    """Delta(s)=psi(pi-s)-psi(s) on a uniform s-grid via psi formula."""
    nmax = int(beta + 25*np.sqrt(beta) + 80)
    i0 = ive(0, beta)
    c = ive(np.arange(nmax+2), beta)/i0
    s = np.linspace(0.0, 0.5*np.pi, N)
    def psi_of(th):
        co = np.cos(th); sth = np.sin(th)
        U = np.empty((nmax, th.size)); U[0]=1.0
        if nmax>1: U[1]=2*co
        for k in range(2, nmax): U[k]=2*co*U[k-1]-U[k-2]
        n = np.arange(1, nmax+1, dtype=float)[:, None]
        cm = c[1:nmax+1][:, None]**m
        D = np.sum(n*cm*U, axis=0)
        Ipd = 0.5*(c[0:nmax][:, None]+c[2:nmax+2][:, None])
        N = np.sum(n*(c[1:nmax+1][:, None]**(m-1))*Ipd*U, axis=0)
        return m*(1.0+1.0/beta) - m*(N/D)
    return s, psi_of(np.pi-s) - psi_of(s)

print("=== V0  sanity: m=1 must give f'=1 exactly (any beta) ===")
for beta in [0.1, 1.0, 10.0]:
    th, psi, f, R = data(1, beta)
    print("  m=1 beta=%6.2f  f'=%.15f  max|psi-(1-cos)|=%.2e" %
          (beta, f, np.max(np.abs(psi-(1-np.cos(th))))))

print("=== V1  reproduce M6 known: m=4 f' peak 0.42984212 @ beta~20.76 ; limit pi(phi_b)=0.42980136 ===")
for beta in [10.0, 15.0, 20.0, 20.76, 21.0, 25.0, 40.0, 80.0, 320.0, 2000.0, 20000.0]:
    th, psi, f, R = data(4, beta)
    print("  m=4  beta=%8.2f  f'=%.10f   1-f'=%.8f" % (beta, f, 1.0-f))
print("  pi(phi_4) = (8/3pi) int sin(th/4) sin^3 = 0.42980136 (target)")
# direct pi(phi_b) check
for m in [4,9,16]:
    b2 = m
    x,w = np.polynomial.legendre.leggauss(400); th=0.5*np.pi*(x+1); wt=0.5*np.pi*w
    val = (8/(3*np.pi))*np.sum(np.sin(th/m)*np.sin(th)**3*wt)
    print("  pi(phi_%d)=%.10f   margin 1-pi=%.8f" % (m, val, 1-val))

print("=== MAIN TABLE: f'(beta) and margin 1-f' ===")
betas = [0.05,0.1,0.3,1.0,2.3,5.0,10.0,20.0,20.76,50.0,100.0,320.0,1000.0,10000.0]
print("  beta      m=2          m=4          m=9          m=16")
for beta in betas:
    row=[]
    for m in [2,4,9,16]:
        th,psi,f,R = data(m,beta)
        row.append(f)
    print("  %8.3f  %s" % (beta, "  ".join("%.8f"%v for v in row)))
    guard()
