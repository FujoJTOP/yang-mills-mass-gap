# c2attack13_deriv.py -- (C_deriv) attack: single-plaquette projections, M6 curve, Wilson-closed curve
# AGENTS.md 7.1: EST PEAK printed.  Memory: (JMAX x N) doubles.
import numpy as np
from scipy.special import ive
from scipy.optimize import brentq

N = 200001
JMAX = 160
th = np.linspace(0.0, np.pi, N)
dU = (2.0/np.pi)*np.sin(th)**2
chi_half = 2.0*np.cos(th)
sinth = np.sin(th)

print("EST PEAK: %.3f GB" % ((JMAX+2)*N*8.0/1e9))

def pi_single(f):
    """pi(f) = -2 * int f chi_{1/2} dU  (single plaquette, Haar normalized)."""
    return -2.0*np.trapezoid(f*chi_half*dU, th)

print("=== 1. single-plaquette pi ===")
print("pi(1-cos)      = %.12f   (exact 1)" % pi_single(1-np.cos(th)))
print("pi(th^2/2)     = %.12f   (exact 16/9 = %.12f)" % (pi_single(th**2/2), 16/9))
print("pi((1-cos)^2)  = %.12f   (exact 2)" % pi_single((1-np.cos(th))**2))
print("pi(1)          = %.3e   (must be 0)" % pi_single(np.ones_like(th)))

def pi_varphi(b):
    """closed form of pi(b^2 (1-cos(th/b^2)))"""
    s = 1.0/b**2
    return (16.0/np.pi)*np.sin(np.pi*s)/((1-s**2)*(9-s**2))
print("--- varphi_b = b^2(1-cos(th/b^2)) : closed form vs quadrature ---")
for b in (2,3,4,5):
    q = pi_single(b*b*(1-np.cos(th/b**2)))
    print("b=%d  closed=%.10f  quad=%.10f  (16/(9b^2)=%.6f)" % (b, pi_varphi(b), q, 16.0/(9*b*b)))

# ---------- 2. M6 model ----------
# w(eps)=e^{-beta(1-cos eps)}; nuhat_n = e^{-beta} 2 n I_n(beta)/beta  (n=2j+1)
# normalized blocked weight: w_b(theta) = sum_{n>=1} n rho_n^{b^2} sin(n th)/sin th,
#   rho_n = n I_n(beta)/I_1(beta) = nuhat_{(n-1)/2}/nuhat_0
# S_b = -log w_b (per plaquette);  f = pi(S_b) = (8/pi) int log w_b cos th sin^2 th dth
_n = np.arange(1, JMAX+2, dtype=float)
_Sin = np.sin(np.outer(_n, th))

def f_M6(beta, b):
    # nuhat_n = n I_n(beta)/I_1(beta)  (n = 2j+1),  rho_n = nuhat_n/nuhat_0
    rho = _n*ive(_n, beta)/ive(1.0, beta)
    # w_b^{norm} = sum_n rho_n^{b^2} n^{1-b^2} chi_n(theta)
    coef = rho**(b*b)*_n**(1.0-b*b)
    w = (coef @ _Sin)/sinth
    # endpoint limits (zero quadrature weight, but avoid inf/nan)
    w[0] = coef @ _n
    w[-1] = coef @ (-_n*np.cos(np.pi*_n))
    w = np.maximum(w, 1e-300)
    return (8.0/np.pi)*np.trapezoid(np.log(w)*np.cos(th)*np.sin(th)**2, th)

print("=== 2. M6 (plaquette-factorized) curve: f, f' ; beta->inf limit 16/(9b^2) ===")
for b in (2,3,4):
    print(" b=%d : 16/(9b^2)=%.6f ; f'(beta):" % (b, 16.0/(9*b*b)))
    for beta in (0.02,0.05,0.1,0.3,1.0,2.0,3.0,5.0,8.0,12.0,20.0,35.0,50.0):
        h = 2e-4*beta
        fp = (f_M6(beta+h,b)-f_M6(beta-h,b))/(2*h)
        print("   beta=%6.3f  f=%12.6f  f'=%10.6f  f/beta=%10.6f" % (beta, f_M6(beta,b), fp, f_M6(beta,b)/beta))
    # max of f' on a grid
    betas = np.exp(np.linspace(np.log(0.02), np.log(50.0), 60))
    fpr = []
    for x in betas:
        h = 2e-4*x
        fpr.append((f_M6(x+h,b)-f_M6(x-h,b))/(2*h))
    fpr = np.array(fpr)
    i = int(np.argmax(fpr))
    print("   MAX f' on grid = %.6f at beta=%.4f" % (fpr[i], betas[i]))

# ---------- 3. Wilson-closed (Migdal-form) model ----------
def c1h(x):
    return ive(2.0, x)/ive(1.0, x)

def beta_prime(beta, b):
    target = c1h(beta)**(b*b)
    lt = np.log(target)
    hi = 1.0
    while np.log(c1h(hi)) < lt:
        hi *= 2.0
        if hi > 1e6: break
    lo = 1e-300
    return brentq(lambda x: np.log(c1h(x))-lt, lo, hi, xtol=1e-310, rtol=8.9e-16, maxiter=500)

print("=== 3. Wilson-closed model f=beta'(beta), c(beta')=c(beta)^{b^2}; limit 1/b^2 ===")
for b in (2,3,4):
    print(" b=%d : 1/b^2=%.6f" % (b, 1.0/b**2))
    for beta in (0.1,0.3,0.6,1.0,1.5,2.0,3.0,5.0,8.0,12.0,20.0):
        h = 2e-4*beta
        fp = (beta_prime(beta+h,b)-beta_prime(beta-h,b))/(2*h)
        print("   beta=%6.3f  f=%12.8f  f'=%10.6f  f/beta=%10.6f" % (beta, beta_prime(beta,b), fp, beta_prime(beta,b)/beta))
    betas = np.exp(np.linspace(np.log(0.1), np.log(30.0), 50))
    fpr = []
    for x in betas:
        h = 2e-4*x
        fpr.append((beta_prime(x+h,b)-beta_prime(x-h,b))/(2*h))
    fpr = np.array(fpr)
    i = int(np.argmax(fpr))
    print("   MAX f' on grid = %.6f at beta=%.4f" % (fpr[i], betas[i]))

# ---------- 4. strong-coupling (4D, product blocking) numbers from NTA-14 ----------
print("=== 4. 4D strong-coupling first term  C_b beta^{b^2}, C_b=2^{-3b^2+2b+1} ===")
for b in (2,3,4):
    C = 2.0**(-3*b*b+2*b+1)
    for beta0 in (0.01, 0.0424410):
        fp = b*b*C*beta0**(b*b-1)
        print("b=%d C=%.6e  beta=%.6g : f'(~)= %.3e" % (b, C, beta0, fp))
