# Leading small-beta behaviour of Delta(s) = psi(pi-s) - psi(s), 4D SU(2) Wilson lattice.
#  psi_beta(th) = -d/dbeta log Z_beta(th) = kappa1(th) - beta*kappa2(th) + O(beta^2)
#  Delta(beta) = Delta(0) - beta*(Var_pi - Var_s) + O(beta^2)
#  (P): Delta <= 2 cos s  for all beta.
#  Sampling is EXACT Haar on M_theta (one link solved for); common random numbers for both theta.
import time, sys
t0 = time.time()
def guard():
    if time.time() - t0 > 190:
        print("TIME GUARD at %.0fs" % (time.time() - t0)); raise SystemExit(3)

import numpy as np
L = 4
N = 4000
BLK = 500
peak_bytes = 4 * L**4 * 4 * 16 * 6
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2e GB" % (peak_bytes / 1e9))
print("L=%d N=%d" % (L, N))
rng = np.random.default_rng(20261201)

def dag(X):
    return np.conj(np.swapaxes(X, -1, -2))

def haar(shape):
    q = rng.normal(size=tuple(shape) + (4,))
    q /= np.linalg.norm(q, axis=-1, keepdims=True)
    a, b, c, d = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    U = np.empty(tuple(shape) + (2, 2), dtype=np.complex128)
    U[..., 0, 0] = a + 1j * b
    U[..., 0, 1] = c + 1j * d
    U[..., 1, 0] = -c + 1j * d
    U[..., 1, 1] = a - 1j * b
    return U

def plaq(U, mu, nu):
    return U[mu] @ np.roll(U[nu], -1, axis=mu) @ dag(np.roll(U[mu], -1, axis=nu)) @ dag(U[nu])

def total_S(U):
    S = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            V = plaq(U, mu, nu)
            S += np.sum(1.0 - 0.5 * np.real(V[..., 0, 0] + V[..., 1, 1]))
    return S

def Vtheta(th):
    V = np.zeros((2, 2), dtype=np.complex128)
    V[0, 0] = np.exp(1j * th); V[1, 1] = np.exp(-1j * th)
    return V

z0 = (0, 0, 0, 0); e0 = (1, 0, 0, 0); e1 = (0, 1, 0, 0)

def blocked(th_s, th_p, nb):
    Ss = np.empty(nb); Sp = np.empty(nb)
    Vs_ = Vtheta(th_s); Vp_ = Vtheta(th_p)
    for i in range(nb):
        U = haar((4, L, L, L, L))
        fD = U[1][z0].copy(); fC = U[0][e1].copy(); fB = U[1][e0].copy()
        base = fD @ fC @ dag(fB)          # A = V_theta @ base
        U[0][z0] = Vs_ @ base; Ss[i] = total_S(U)
        U[0][z0] = Vp_ @ base; Sp[i] = total_S(U)
        guard()
    return Ss, Sp

# ---- self-test: the constrained plaquette must read exactly cos(theta) ----
print()
U = haar((4, L, L, L, L))
fD = U[1][z0].copy(); fC = U[0][e1].copy(); fB = U[1][e0].copy()
base = fD @ fC @ dag(fB)
for th in [0.3, np.pi - 0.3]:
    U[0][z0] = Vtheta(th) @ base
    V = plaq(U, 0, 1)
    print("self-test theta=%.6f  0.5tr = %.12f  cos = %.12f" % (
        th, 0.5 * np.real(V[z0][0, 0] + V[z0][1, 1]), np.cos(th)))

s_list = [0.30, 0.70, 1.20]
print()
print("%-6s %-13s %-13s %-16s %-13s %-13s" % ("s", "E[S|s]", "E[S|pi-s]", "meandiff=Delta(0)", "Var_s", "Var_pi"))
res = []
for s in s_list:
    th_s, th_p = s, np.pi - s
    Ss = []; Sp = []; done = 0
    while done < N:
        nb = min(BLK, N - done)
        a, b = blocked(th_s, th_p, nb); Ss.append(a); Sp.append(b); done += nb
    Ss = np.concatenate(Ss); Sp = np.concatenate(Sp)
    ms, mp = Ss.mean(), Sp.mean()
    Vs, Vp = Ss.var(ddof=0), Sp.var(ddof=0)
    d = Sp - Ss
    D = np.mean(d * (Sp + Ss)) - (mp * mp - ms * ms)   # = Var_pi - Var_s, paired
    seD = np.std(d * (Sp + Ss)) / np.sqrt(len(d))
    se_md = np.std(d) / np.sqrt(len(d))
    res.append((s, mp - ms, se_md, Vs, Vp, D, seD))
    print("%-6.2f %-13.6f %-13.6f %-16.8f %-13.4f %-13.4f" % (s, ms, mp, mp - ms, Vs, Vp))
    print("        D = Var_pi - Var_s = %+.6f +- %.6f   (Delta'(0) = -D = %+.6f)" % (D, seD, -D))
print()
print("Delta(beta) = Delta(0) - beta*D + O(beta^2);   (P) at small beta: Delta(0) - beta*D <= 2 cos s")
for (s, md, semd, Vs, Vp, D, seD) in res:
    bmax = (2*np.cos(s) - md)/D if D < 0 else float('inf')
    print("  s=%.2f : Delta(0)=%.5f, -D=%+.5f,  2cos s=%.5f,  small-beta window beta < %.3f"
          % (s, md, -D, 2*np.cos(s), bmax))
print("Elapsed %.1fs" % (time.time() - t0))
