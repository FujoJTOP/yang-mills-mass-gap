# -*- coding: utf-8 -*-
"""(G1)-unif probe: 4-link block conditional measure vs boundary field.

Block B = the 4 links of one plaquette P0.  Given the external configuration,
  V(U) = -beta[ (1/2)Re tr(U1U2U3U4) + sum_{i=1..4} sum_{k=1..5} (1/2)Re tr(U_i S_{i,k}) ]
where S_{i,k} are the 5 external "staples" through link i (each a product of the
other 3 links of one of the 5 neighbouring plaquettes).  M_i = sum_k S_{i,k}.

Probe (numbers only):
  * global minimum of V by multi-start BFGS (detects several wells),
  * 12x12 Hessian at the minimum, lambda_min,
  * BE certificate rho_BE = 2 + beta*lambda_min  (Ric=2 per direction, product metric),
  * exact free-block gap from GAP-VAR-10 for reference (fields M_i = 0 case).
"""
import numpy as np
import scipy.optimize as so
import io, sys, time
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_dgbe_4.out", "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.write(s + "\n"); OUT.flush(); print(s)
t0 = time.time()

sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
PAULI = [sx, sy, sz]
I2 = np.eye(2, dtype=complex)

def Umat(th):
    th = np.asarray(th, float)
    r = np.linalg.norm(th)
    if r < 1e-15:
        return I2.copy()
    n = th / r
    Z = sum(n[k] * PAULI[k] for k in range(3))
    return np.cos(r / 2) * I2 + 1j * np.sin(r / 2) * Z

def rand_su2(rng):
    q = rng.normal(size=4); q /= np.linalg.norm(q)
    return q[0] * I2 + 1j * (q[1] * sx + q[2] * sy + q[3] * sz)

P("BLOCK GATE: block = 4 links of one plaquette (12 params); each link has 5 external staples")
P("  V(U) = -beta[(1/2)Re tr(plaquette) + sum_{i,k}(1/2)Re tr(U_i S_ik)] ; Ric=2 per direction")
P("EST PEAK: 0.002 GB")
P("")

def energy(th, S, beta):
    Us = [Umat(th[3 * i:3 * i + 3]) for i in range(4)]
    pl = Us[0] @ Us[1] @ Us[2] @ Us[3]
    e = 0.5 * np.real(np.trace(pl))
    for i in range(4):
        for k in range(5):
            e += 0.5 * np.real(np.trace(Us[i] @ S[i][k]))
    return -beta * e

def hess(th, S, beta, h=1e-5):
    n = 12; H = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            ei = np.zeros(n); ei[i] = h
            ej = np.zeros(n); ej[j] = h
            fpp = energy(th + ei + ej, S, beta)
            fpm = energy(th + ei - ej, S, beta)
            fmp = energy(th - ei + ej, S, beta)
            fmm = energy(th - ei - ej, S, beta)
            H[i, j] = (fpp - fpm - fmp + fmm) / (4 * h * h)
    return 0.5 * (H + H.T)

def scan(S, beta, rng, nstart=40):
    best = None; energies = []
    for _ in range(nstart):
        x0 = rng.normal(scale=1.5, size=12)
        r = so.minimize(energy, x0, args=(S, beta), method="BFGS",
                        options={"gtol": 1e-10, "maxiter": 400})
        energies.append(r.fun)
        if best is None or r.fun < best.fun:
            best = r
    energies = np.array(energies)
    nwell = int(np.sum(energies < energies.min() + 1e-6))
    H = hess(best.x, S, beta)
    lam = float(np.linalg.eigvalsh(H)[0])
    return best.fun, lam, nwell, energies

rng = np.random.default_rng(2024)

def boundary(kind):
    S = [[None] * 5 for _ in range(4)]
    for i in range(4):
        for k in range(5):
            if kind == "vacuum":
                S[i][k] = I2.copy()
            elif kind == "anti":
                S[i][k] = -I2.copy()
            elif kind == "random":
                S[i][k] = rand_su2(rng)
    return S

P("%-10s %-6s %-14s %-14s %-14s %-10s" %
  ("boundary", "beta", "E_min", "lam_min(Hess)", "rho_BE=2+b*lam", "#wells"))
rows = []
for kind in ("vacuum", "anti", "random"):
    for rep in range(6 if kind == "random" else 1):
        S = boundary(kind)
        for beta in (0.5, 1.0, 2.0, 3.0):
            e, lam, nw, en = scan(S, beta, rng)
            rb = 2 + beta * lam
            rows.append((kind, beta, rb, lam, nw))
            if kind != "random" or rep == 0:
                P("%-10s %-6.1f %-14.8f %-14.8f %-14.8f %-10d"
                  % (kind + ("" if kind != "random" else "/r0"), beta, e, lam, rb, nw))
P("")
P("SUMMARY over all scanned boundaries:")
P("%-6s %-18s %-18s %-10s" % ("beta", "min rho_BE", "max rho_BE", "min #wells"))
for beta in (0.5, 1.0, 2.0, 3.0):
    sub = [r for r in rows if r[1] == beta]
    P("%-6.1f %-18.8f %-18.8f %-10d" %
      (beta, min(r[2] for r in sub), max(r[2] for r in sub), min(r[4] for r in sub)))
P("")
P("REFERENCE (free block, M_i=0, GAP-VAR-10): rho_BE = 2-beta ; exact gap ="
  " 3.18/3.39/3.88/4.48 at beta=0.5/1/2/3")
P("")
P("MULTI-WELL / degeneracy check (vacuum & anti):")
for kind in ("vacuum", "anti"):
    S = boundary(kind)
    for beta in (1.0, 3.0):
        e, lam, nw, en = scan(S, beta, rng, nstart=60)
        P("  %-8s beta=%.1f : E_min=%.10f  #wells=%d  spread(E)=%.2e"
          % (kind, beta, e, nw, en.max() - en.min()))
P("TOTAL %.1f s" % (time.time() - t0))
OUT.close()
