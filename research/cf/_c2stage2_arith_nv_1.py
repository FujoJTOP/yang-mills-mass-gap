# -*- coding: utf-8 -*-
"""
Stage-2 independent re-run (辅助证明bot1) :
  PART A -- all key arithmetic of this round:
     A_+ three candidates (NTA-22 §3), c_s = 0.989199 c_0 (C2BLK-3 §3/§4),
     9(beta_b + eps) = 1.0801404e-2, radius-wall five scalars (C2BLK-4 §3),
     c_5^(P) = 280175 and the doc identity c_n^(P) = n T_n/6.
  PART B -- (NV) point-measurement feasibility: dimension / memory / time table.
  PART C -- MEASURED cost of the only viable point (Z2 test model, d_s=2, L=3,
             N=2^18): F-kernel build + WHT + ground state.  No w_* value is
             claimed here (see PART B caveat on the Omega / centering choice).

Conventions copied from research/cf/_C2_mbeta_scan.py (F-kernel version,
T = M_f K M_f, K(u,u') = F(u xor u')).
"""
import sys, math, time
import numpy as np
from math import comb

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0)); raise SystemExit(3)

sys.path.insert(0, "research/cf")
from _dimcheck import dimcheck   # noqa: E402

# ================= PART C model setup + dimension gate (printed FIRST) ======
ds = 2          # space dimension of the only feasible (NV) point: 2+1 D test model
Lz = 3          # L=3 needed: a 2x2 loop must be contractible (b^K = 2 <= L-1)
n2 = Lz ** ds
NL = ds * n2
N = 2 ** NL

def sid(x, y): return x * Lz + y
def lid(x, y, d): return d * n2 + sid(x % Lz, y % Lz)

plaq, tp = [], []
for x in range(Lz):
    for y in range(Lz):
        e1, e2 = (1, 0), (0, 1)
        plaq.append([lid(x, y, 0), lid(x + e1[0], y + e1[1], 1),
                     lid(x, y, 1), lid(x + e2[0], y + e2[1], 0)])
        for d, dd in enumerate(((1, 0), (0, 1))):
            tp.append((sid(x, y), sid((x + dd[0]) % Lz, (y + dd[1]) % Lz), lid(x, y, d)))

dimcheck((Lz, Lz), plaq, tp, d_s=ds, spacetime_d=ds + 1)

peak_bytes = (3 + 20) * 8 * N          # F, Fh, Mf, phi + eigsh ncv=20 workspace
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.3f GB  (N=2^%d=%d, ncv=20)" % (peak_bytes / 1e9, NL, N))

def wht(a):
    n = a.size; h = 1
    while h < n:
        v = a.reshape(-1, 2, h); t = v[:, 0, :] - v[:, 1, :]
        v[:, 0, :] += v[:, 1, :]; v[:, 1, :] = t; h *= 2
    return a

beta = 1.0
# ---- F kernel: F = sum over mid-slice configs of prod_l (e^{beta d_l}+e^{-beta d_l})
tF = time.time()
F = np.zeros(N, dtype=np.float64)
for u0 in range(2 ** n2):
    guard()
    u0d = [(u0 >> s) & 1 for s in range(n2)]
    d = np.zeros(NL)
    for (s1, s2, ll) in tp:
        d[ll] += 1.0 if u0d[s1] == u0d[s2] else -1.0
    arr = np.ones(1)
    for ll in range(NL):
        nn = arr.size; a = math.exp(beta * d[ll]); b = math.exp(-beta * d[ll])
        new = np.empty(2 * nn); new[:nn] = arr * a; new[nn:] = arr * b; arr = new
    F += arr
tF = time.time() - tF
# ---- WHT
tw = time.time(); Fh = wht(F); del F; tw = time.time() - tw
# ---- M_f
tm = time.time()
Mf = np.ones(N, dtype=np.float64)
ii = np.arange(N, dtype=np.int64)
for pl in plaq:
    tt = np.zeros(N, dtype=np.int64)
    for l in pl:
        tt ^= ((ii >> l) & 1)
    qq = 1.0 - 2.0 * tt.astype(np.float64)
    Mf *= np.exp(-beta / 2.0 * (1.0 - qq))
    del qq, tt
del ii
tm = time.time() - tm

# ---- one matvec timing + ground state (largest eigenvalue of T, PF vacuum)
def Tmat(v):
    z = wht(Mf * v); z *= Fh; z = wht(z); z *= (1.0 / N)
    return Mf * z

tmv = time.time(); _ = Tmat(np.ones(N)); tmv = time.time() - tmv

from scipy.sparse.linalg import LinearOperator, eigsh
T = LinearOperator((N, N), matvec=Tmat, dtype=np.float64)
te = time.time(); ok = True; lam0 = float('nan')
try:
    vals, vecs = eigsh(T, k=1, which='LA', ncv=20, tol=1e-6, maxiter=60)
    lam0 = float(vals[0])
except Exception as ex:                      # noqa: BLE001
    ok = False
    print("EIGSH NOTE: %s" % ex)
te = time.time() - te

print("\n--- PART C: measured cost at the only viable (NV) point ---")
print("model d_s=%d L=%d  N=2^%d=%d  beta=%.1f" % (ds, Lz, NL, N, beta))
print("F-kernel build      : %.2f s" % tF)
print("WHT                 : %.2f s" % tw)
print("M_f build           : %.2f s" % tm)
print("one matvec          : %.3f s" % tmv)
print("eigsh k=1 (ncv=20,maxiter=60): %.2f s  %s  lambda_max=%.12f"
      % (te, "converged" if ok else "NOT CONVERGED", lam0))
print("TOTAL measured      : %.2f s" % (time.time() - t0))

# ================= PART A: scalar re-runs =================================
print("\n=== PART A: key arithmetic (50-digit Decimal where transcendental) ===")
from decimal import Decimal, getcontext
getcontext().prec = 50
D = Decimal

b0 = D(11) / (24 * D(math.pi) ** 2)          # only for display; exact form below
gamstar = D(3) * D(math.pi) ** 2 / D(11)     # 3 pi^2 / 11
q = D(51) / D(121)
print("gamma* = 3pi^2/11 = %s" % (+gamstar))
print("q = 51/121        = %s" % (+q))
print("q/gamma*          = %s   (doc: 0.156587)" % (+(q / gamstar)))

def a(betaD):
    return (-gamstar * betaD).exp() * betaD ** q

a_max = a(q / gamstar)
print("\n(a) a_max = a(q/gamma*) = %s   (doc 0.300296)" % (+a_max))
cands = [("(a) a_max", a_max, "0.300296", "1.665"),
         ("(b) a(1e-5)", a(D("1e-5")), "7.8122e-3", "64.00"),
         ("(c) a(1e-4)", a(D("1e-4")), "2.06031e-2", "24.268"),
         ("(d) a(theta)", a(D("0.000000006948724")), "3.643041e-4", "1372.48")]
print("%-14s %-24s %-12s %-10s %-10s %s"
      % ("cand", "A_+ (Lambda^-1 C)", "doc", "ratio", "doc", "1/(2A_+)"))
for nm, val, docv, docm in cands:
    ratio = a_max / val
    m = D(1) / (2 * val)
    print("%-14s %-24s %-12s %-10.3f %-10s %s"
          % (nm, (+val), docv, float(ratio), docm, (+m)))
print("doc margins: 38.44 / 14.575 / 824.30 ; doc 1/(2A_+): 1.665 / 64.00 / 24.268 / 1372.48")

# ---- 9(beta_b + eps) and c_s
betab, B = D("1e-4"), D("1.2e-8")            # NTA-14 prop 2.3: B(beta)<=1.2e-8
eps = 12 * betab + 12 * B
lhs = 9 * (13 * B + 12 * betab)              # == 9(beta_b + eps) with beta_b<=B
print("\n9(13*B + 12*beta) = %s   (doc 1.0801404e-2)" % (+lhs))
cs = 1 - lhs
print("c_s/c_0 = 1 - 9(...) = %s   (doc 0.989199)" % (+cs))
print("margin 1/9(...)      = %s   (doc ~92.6)" % (+(1 / lhs)))
print("eps = 12*beta + 12*B = %s" % (+eps))

# ---- radius wall five scalars (C2BLK-4 §3)
x = D(280175) ** (D(1) / D(5))
y = D("-0.5") * (1 - 1 / x).ln()
z = 1 - (D(-2) / D(9)).exp()
w = x * z
v = 1 / z
print("\nradius wall (doc: 12.2881322 / 0.0424410 / 0.1992626 / 2.4485651 / 5.0185033)")
print(" x=280175^(1/5) = %s" % (+x))
print(" y=-0.5ln(1-1/x) = %s" % (+y))
print(" z=1-exp(-2/9)   = %s" % (+z))
print(" w=x*z           = %s" % (+w))
print(" v=1/z           = %s" % (+v))

# ---- c_5^(P) verbatim
cP = [1, 20, 458, 11132, 280175, 7218768]
Tn = [6, 60, 916, 16698, 336210, 7218768]
print("\nc_n^(P) vs n*T_n/6 :", [(n + 1, cP[n] - (n + 1) * Tn[n] // 6) for n in range(6)],
      " (all residual 0 => identity holds; c_5^(P)=%d)" % cP[4])

# ================= PART B: (NV) feasibility table ==========================
print("\n=== PART B: (NV) point-measurement feasibility ===")
print("need: a b^K x b^K loop contractible  <=>  b^K <= L-1 (b=2, torus L)")
print("Hilbert dim N = 2^(d_s * L^d_s); mem ~ (3+ncv)*8*N; build ~ 3*2^(L^d_s)*N ops")
rows = [(2, 3), (2, 4), (2, 5), (3, 2), (3, 3)]
print("%-4s %-4s %-6s %-14s %-9s %-12s %s"
      % ("d_s", "L", "K_max", "N", "mem(ncv=20)", "build ops", "verdict"))
for dsx, Lx in rows:
    nx = Lx ** dsx
    Nx = 2 ** (dsx * nx)
    Kmax = int(math.floor(math.log(Lx - 1, 2))) if Lx > 2 else 0
    mem = (3 + 20) * 8.0 * Nx
    ops = 3.0 * (2 ** nx) * Nx
    verdict = "OK" if (mem < 3e9 and ops < 2e11) else "REFUSE"
    print("%-4d %-4d %-6d %-14.6e %-9.2f GB %-12.2e %s"
          % (dsx, Lx, Kmax, Nx, mem / 1e9, ops, verdict))
print("=> only (d_s=2, L=3) is executable; it covers K=1 ONLY.")
print("=> d_s=3 needs L>=3 for K=1 => N=2^81=%.2e (REFUSE); K>=2 needs L>=5." % (2.0 ** 81))
print("=> gauge-orbit reduction (d_s=2): dim 2^(L^2+2) => L=4: 2^18 (OK), L=5: 2^27 (1e8, borderline).")
print("\nCAVEAT (must freeze before any w_* number):")
print(" NTA-21 1.1: w_*^(K) = |<G|A_K|Omega>|^2, A_K = sum_x(1/2 tr W - <..>).")
print(" If Omega = phi_0 (PF ground vector) then <phi_0|A_K|phi_0> = 0 identically")
print(" (A_K is centred) => w_* would read 0 for EVERY K, which is an artifact, not (NV) failing.")
print(" => the measurement MUST use Omega = 1/sqrt(N) (uniform / KL cyclic vector), and")
print("    the centring constant <..> must be the Gibbs expectation in the SAME measure.")
print("\nELAPSED total: %.2f s" % (time.time() - t0))
