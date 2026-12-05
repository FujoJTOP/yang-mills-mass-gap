# -*- coding: utf-8 -*-
"""(G1)-unif falsifier: R(beta,M) = Dir(phi)/Var(phi) on the constrained defect block.

Measure (lattice-derived, Gibbs weight e^{-beta(1-q_P)}):
  dmu ∝ e^{-beta(1-q_P)} e^{beta sum_i (1/2)Re tr(U_i M_i)} dHaar^4(U) 1_{q_P<0}
  M_i = sum of the 5 external staples through link i ; |M| <= 5.
phi = (1/2)(theta1.e + theta2.e - theta3.e - theta4.e), e = z-axis,
U_i = exp(theta_i.T), |T|=1 ; unit-S^3 metric (|T|=1/2) => |grad phi|^2 = 4.
R = Dir/Var >= rho_1  (Rayleigh quotient is an UPPER bound for the LSI constant).
Sampling: Metropolis in 12 dims with the Haar Jacobian prod (sin(r/2)/(r/2))^2.
"""
import numpy as np
import io, sys, time
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_dgbe_6.out", "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.write(s + "\n"); OUT.flush(); print(s)
t0 = time.time()
rng = np.random.default_rng(11)

sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
PA = [sx, sy, sz]; I2 = np.eye(2, dtype=complex)

def Umat(th):
    r = np.sqrt(th[0] ** 2 + th[1] ** 2 + th[2] ** 2)
    if r < 1e-14: return I2.copy()
    n = th / r
    return np.cos(r / 2) * I2 + 1j * np.sin(r / 2) * sum(n[k] * PA[k] for k in range(3))

def jac(th):
    r = np.sqrt(th[0] ** 2 + th[1] ** 2 + th[2] ** 2)
    if r < 1e-12: return 1.0
    return (np.sin(r / 2) / (r / 2)) ** 2

def energy_q(th, M, beta):
    Us = [Umat(th[3 * i:3 * i + 3]) for i in range(4)]
    W = Us[0] @ Us[1] @ Us[2] @ Us[3]
    q = 0.5 * np.real(np.trace(W))
    e = q
    for i in range(4):
        e += 0.5 * np.real(np.trace(Us[i] @ M[i]))
    return -beta * e, q

def logdens(th, M, beta):
    V, q = energy_q(th, M, beta)
    j = 1.0
    for i in range(4):
        j *= jac(th[3 * i:3 * i + 3])
    return -V + np.log(max(j, 1e-300)), q

def phi_of(th):
    return 0.5 * (th[2] + th[5] - th[8] - th[11])

def sample(M, beta, nsteps=40000, sigma=0.25):
    th = np.array([0., 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2 * np.pi])
    ld, q = logdens(th, M, beta)
    if q >= 0:
        raise RuntimeError("init not in q<0")
    phis = []
    acc = 0
    for s in range(nsteps):
        thp = th + sigma * rng.normal(size=12)
        ldp, qp = logdens(thp, M, beta)
        if qp < 0 and np.log(rng.random()) < ldp - ld:
            th, ld, q = thp, ldp, qp; acc += 1
        if s > nsteps // 4 and s % 10 == 0:
            phis.append(phi_of(th))
    phis = np.array(phis)
    return phis, acc / nsteps

P("BLOCK GATE: 4 links (12 params), constrained q_P<0 ; phi=(th1+th2-th3-th4)/2 on z-axis")
P("  metric unit S^3 (|T|=1/2) => |grad phi|^2 = 4 ; R = 4/Var >= rho_1 (upper bound)")
P("EST PEAK: 0.002 GB")
P("")

def rand_su2(rng):
    q = rng.normal(size=4); q /= np.linalg.norm(q)
    return q[0] * I2 + 1j * (q[1] * sx + q[2] * sy + q[3] * sz)

def field(kind):
    if kind == "0":    return [np.zeros((2, 2), dtype=complex)] * 4
    if kind == "+5":   return [5 * I2] * 4
    if kind == "-5":   return [-5 * I2] * 4
    return [sum(rand_su2(rng) for _ in range(5)) for _ in range(4)]

P("%-8s %-6s %-14s %-14s %-14s %-10s" % ("M", "beta", "Var(phi)", "R=4/Var", "acc", "N"))
rows = []
for kind in ("0", "+5", "-5", "rand1", "rand2"):
    M = field(kind) if kind.startswith("rand") else field(kind)
    for beta in (1.0, 2.0, 5.0, 10.0):
        ph, acc = sample(M, beta)
        var = float(np.var(ph))
        R = 4.0 / var
        rows.append((kind, beta, var, R))
        P("%-8s %-6.1f %-14.6e %-14.6e %-14.3f %-10d" % (kind, beta, var, R, acc, len(ph)))
P("")
P("SUMMARY: R vs beta (should be O(1) if no small-gap direction)")
for kind in ("0", "+5", "-5", "rand1", "rand2"):
    sub = [r for r in rows if r[0] == kind]
    P("  %-8s R = %s" % (kind, " ".join("%.3e" % r[3] for r in sub)))
P("")
P("COMPACTNESS BOUND: phi in [-2pi,2pi] => Var <= (4pi)^2/12 = 13.16 => R >= 4/13.16 = 0.304")
P("  (so R ~ c/beta^2 < 0.3 is IMPOSSIBLE for this normalised phi on the compact block)")
P("TOTAL %.1f s" % (time.time() - t0))
OUT.close()
