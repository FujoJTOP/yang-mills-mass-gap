# 4D SU(2):  D(s) = Var_0(S|pi-s) - Var_0(S|s)  at the Haar (beta=0) point,
# using the EXACT locality of the theta-dependence: only the 6 plaquettes through
# the constrained link A depend on theta; Cov(c_p,c_q)=0 unless p,q share a link.
#  D = [Var_p(Y)-Var_s(Y)] + 2[Cov_p(Y,Z)-Cov_s(Y,Z)],  Y=sum over P_A, Z=sum over R\P_A.
#  Delta(beta) = 2cos s - beta*D + O(beta^2)   => (P) at small beta  <=>  D >= 0 (or a window).
import time, sys
t0 = time.time()
def guard():
    if time.time() - t0 > 190:
        print("TIME GUARD at %.0fs" % (time.time() - t0)); raise SystemExit(3)
import numpy as np
L = 4; N = int(sys.argv[1]) if len(sys.argv) > 1 else 6000
print("EST PEAK: %.2e GB" % (1e-6))
rng = np.random.default_rng(424242)

def dag(X): return np.conj(np.swapaxes(X, -1, -2))

def haar(shape):
    q = rng.normal(size=tuple(shape) + (4,))
    q /= np.linalg.norm(q, axis=-1, keepdims=True)
    a, b, c, d = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    U = np.empty(tuple(shape) + (2, 2), dtype=np.complex128)
    U[..., 0, 0] = a + 1j * b; U[..., 0, 1] = c + 1j * d
    U[..., 1, 0] = -c + 1j * d; U[..., 1, 1] = a - 1j * b
    return U

def add(x, ax, L):
    y = list(x); y[ax] = (y[ax] + 1) % L; return tuple(y)
def sub(x, ax, L):
    y = list(x); y[ax] = (y[ax] - 1) % L; return tuple(y)

def plaq_val(U, x, mu, nu):
    A = U[mu][x]
    B = U[nu][add(x, mu, L)]
    C = dag(U[mu][add(x, nu, L)])
    D = dag(U[nu][x])
    V = A @ B @ C @ D
    return 1.0 - 0.5 * np.real(V[0, 0] + V[1, 1])

ALL_PLAQ = []
for mu in range(4):
    for nu in range(mu + 1, 4):
        for x0 in range(L):
            for x1 in range(L):
                for x2 in range(L):
                    for x3 in range(L):
                        ALL_PLAQ.append(((x0, x1, x2, x3), mu, nu))
def links_of(x, mu, nu):
    return [(mu, x), (nu, add(x, mu, L)), (mu, add(x, nu, L)), (nu, x)]
linkA = (0, (0, 0, 0, 0))
linksets = [set(links_of(*p)) for p in ALL_PLAQ]
P_A = [i for i, s in enumerate(linksets) if linkA in s]
rel = set()
for i in P_A: rel |= linksets[i]
R = [i for i, s in enumerate(linksets) if s & rel]
Zidx = [i for i in R if i not in set(P_A)]
print("P_A = %d plaquettes, relevant links = %d, R = %d, Z = %d" % (len(P_A), len(rel), len(R), len(Zidx)))

def Vtheta(th):
    V = np.zeros((2, 2), dtype=np.complex128)
    V[0, 0] = np.exp(1j * th); V[1, 1] = np.exp(-1j * th); return V

def cvals(th, P):
    U = haar((4, L, L, L, L))
    fD = U[1][(0, 0, 0, 0)].copy(); fC = U[0][(0, 1, 0, 0)].copy(); fB = U[1][(1, 0, 0, 0)].copy()
    U[0][(0, 0, 0, 0)] = Vtheta(th) @ fD @ fC @ dag(fB)
    return np.array([plaq_val(U, ALL_PLAQ[i][0], ALL_PLAQ[i][1], ALL_PLAQ[i][2]) for i in P])

s_list = [0.30, 0.70, 1.20]
print()
print("%-6s %-13s %-13s %-13s %-13s %-13s" % ("s", "Delta(0)", "D=Var_p-Var_s", "se(D)", "2cos s", "small-beta ok?"))
for s in s_list:
    ths, thp = s, np.pi - s
    Ys = []; Yp = []; Zs = []; Zp = []
    for _ in range(N):
        a = cvals(ths, P_A + Zidx); b = cvals(thp, P_A + Zidx)
        nA = len(P_A)
        Ys.append(a[:nA].sum()); Yp.append(b[:nA].sum())
        Zs.append(a[nA:].sum()); Zp.append(b[nA:].sum())
        guard()
    Ys = np.array(Ys); Yp = np.array(Yp); Zs = np.array(Zs); Zp = np.array(Zp)
    d0 = (Yp.mean() - Ys.mean())
    DY = Yp.var() - Ys.var()
    DZ = (np.mean((Yp - Yp.mean()) * (Zp - Zp.mean())) - np.mean((Ys - Ys.mean()) * (Zs - Zs.mean())))
    D = DY + 2 * DZ
    # bootstrap-ish se for D via per-sample influence
    infl = ((Yp - Yp.mean())**2 - (Ys - Ys.mean())**2) + 2 * ((Yp - Yp.mean()) * (Zp - Zp.mean()) - (Ys - Ys.mean()) * (Zs - Zs.mean()))
    se = infl.std() / np.sqrt(N)
    ok = "yes" if (d0 - 0.0 <= 2 * np.cos(s) and (D >= 0 or (2*np.cos(s)-d0)/max(D,1e-12) > 0.05)) else "needs check"
    print("%-6.2f %-13.6f %-13.6f %-13.6f %-13.6f %-13s" % (s, d0, D, se, 2*np.cos(s), ok))
    print("        Var(Y)_s=%.5f Var(Y)_pi=%.5f  Cov(Y,Z)_s=%.5f Cov(Y,Z)_pi=%.5f" % (
        Ys.var(), Yp.var(), np.mean((Ys-Ys.mean())*(Zs-Zs.mean())), np.mean((Yp-Yp.mean())*(Zp-Zp.mean()))))
print("Elapsed %.1fs" % (time.time() - t0))
