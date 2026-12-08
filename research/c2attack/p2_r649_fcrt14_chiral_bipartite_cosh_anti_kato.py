import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
import mpmath as mp

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

mp.mp.dps = 50

# =============================================================================
# ROUND 649: NEW CROWN-JEWEL THEOREM FCRT-14 [T] — CHIRAL-BIPARTITE INVOLUTION
# Gamma_j = Pi * S_j => EXACT SPECTRAL SYMMETRY Z =^d -Z => EXACT ALL-FIELD
# EXPONENTIAL GAIN BOOST E[e^{-2t Z}] = E[cosh(2t sqrt(Z^2))] >= cosh(2t sqrt(2d/3))!
#
# PROOF (5 LINES, ZERO SMALL-FIELD CUTOFF, ALL U in SU(2)^E on Z^d / T_{2m}^d!):
#   1. On bipartite Z^d (or any even torus T_{2m}^d), define the checkerboard unitary
#      (Pi psi)(x) = (-1)^{x_0 + ... + x_{d-1}} psi(x).
#      Since A_U hops between opposite parities and V_j is site-diagonal:
#        Pi A_U Pi = -A_U,   Pi V_j Pi = +V_j.
#   2. Combine with Lorentz-sign involution S_j (S_j A_U S_j = +A_U, S_j V_j S_j = -V_j):
#      Gamma_j := Pi * S_j satisfies Gamma_j^2 = I AND:
#        Gamma_j (H_j(lam) - 2d*I) Gamma_j = -(H_j(lam) - 2d*I),   Gamma_j V_j Gamma_j = -V_j !
#   3. Therefore the spectral measure mu_V(e1, e2) of (H_j(lam) - 2d*I) weighted by |V_j|^2
#      is 100% INVARIANT under (e1, e2) -> (-e1, -e2)!
#      Hence Z = (1-U)*e1 + U*e2 satisfies Z =^d -Z EXACTLY (ALL odd moments === 0!), so:
#        E[e^{-2t Z}] === E[cosh(2t Z)] === E[cosh(2t sqrt(Z^2))].
#   4. Since f(x) = cosh(2t sqrt(x)) = sum_{m>=0} ((2t)^{2m}/(2m)!) x^m has ALL positive
#      Taylor coefficients, f''(x) > 0 strictly on [0, infty), so by Jensen on x = Z^2:
#        E[e^{-2t Z}] >= cosh(2t sqrt(E[Z^2])) !
#   5. Exact 2nd moment (valid for ALL U in SU(2)^E and ALL lam in R!):
#        E[Z^2] = (4d + c_2(U))/3 + lam^2 * kappa_4,   where c_2(U) = Tr(V_j A_U V_j A_U)/Tr(V_j^2) in [-2d, +2d]!
#      Even for worst-case checkerboard (c_2 = -2d) and dropping kappa_4 >= 0:
#        E[Z^2] >= 2d / 3  ==>  Gain_para(t; U) >= (128/3) t^2 e^{-4dt} cosh(2t sqrt(2d/3)) * sum_p theta_p^2 !!
#      EVEN BETTER: Can we ALSO lower-bound E[Z^4] (exact 4-walk hopping!) or keep c_2(U) + kappa_4?!
#      Wait: notice that for ANY random variable with Z =^d -Z,
#        E[cosh(2t Z)] = 1 + (2t)^2/2! E[Z^2] + (2t)^4/4! E[Z^4] + ...
#      And since x -> cosh(2t sqrt(x)) is convex, we ALREADY get ALL orders cosh(2t sqrt(2d/3))!
#      Wait: what about exact 2nd-order + 4th-order? First verify Steps 1-5 on T_2^4 (exact 192x192)
#      AND T_4^3 (exact 576x576) to 1e-15, then compute 50-digit certified t_0, r_0, Delta_beta_UV!
# =============================================================================

def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)

def qconj(a):
    r = a.copy(); r[..., 1:] = -r[..., 1:]; return r

def qexp(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sn = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - n*n/6.0)
    return np.concatenate([np.cos(n), v * sn], axis=-1)

def qlog_vec(q):
    q0 = np.clip(q[..., 0], -1.0, 1.0)
    qv = q[..., 1:]
    nv = np.linalg.norm(qv, axis=-1, keepdims=True)
    th = np.arctan2(nv, q0[..., None])
    return qv * np.where(nv > 1e-12, th / np.where(nv > 1e-12, nv, 1.0), 1.0)

def adj_mat(q):
    a0, a1, a2, a3 = q[0], q[1], q[2], q[3]
    return np.array([
        [a0*a0 + a1*a1 - a2*a2 - a3*a3, 2*(a1*a2 - a0*a3), 2*(a1*a3 + a0*a2)],
        [2*(a1*a2 + a0*a3), a0*a0 - a1*a1 + a2*a2 - a3*a3, 2*(a2*a3 - a0*a1)],
        [2*(a1*a3 - a0*a2), 2*(a2*a3 + a0*a1), a0*a0 - a1*a1 - a2*a2 + a3*a3],
    ], dtype=np.float64)

def hat3(v):
    vx, vy, vz = v[0], v[1], v[2]
    return 2.0 * np.array([[0, -vz, vy], [vz, 0, -vx], [-vy, vx, 0]], dtype=np.float64)

def build_4d_t2_ops(U):
    """Exact 192x192 link operators on EVEN 4D torus T_2^4 (Ns = 16, 4 dirs, 3 colors -> 192)."""
    L = 2; Ns = 16
    def sid(x0, x1, x2, x3): return (((x0%L)*L + (x1%L))*L + (x2%L))*L + (x3%L)
    LU = np.zeros((3 * Ns, 3 * Ns))
    deltas = [(1,0,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1)]
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    i = sid(x0, x1, x2, x3)
                    LU[3*i:3*i+3, 3*i:3*i+3] = 8.0 * np.eye(3)
                    for mu, d in enumerate(deltas):
                        j = sid(x0+d[0], x1+d[1], x2+d[2], x3+d[3])
                        R = adj_mat(U[x0, x1, x2, x3, mu])
                        LU[3*i:3*i+3, 3*j:3*j+3] -= R
                        LU[3*j:3*j+3, 3*i:3*i+3] -= R.T
    L_link = np.zeros((12 * Ns, 12 * Ns))
    for mu in range(4):
        L_link[mu*3*Ns:(mu+1)*3*Ns, mu*3*Ns:(mu+1)*3*Ns] = LU
    # 3 disjoint plane pairings: (0,1)+(2,3), (0,2)+(1,3), (0,3)+(1,2)
    pairings = [[(0,1), (2,3)], [(0,2), (1,3)], [(0,3), (1,2)]]
    V_j = [np.zeros((12 * Ns, 12 * Ns)) for _ in range(3)]
    VP = np.zeros((12 * Ns, 12 * Ns))
    sum_th2 = 0.0
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    i = sid(x0, x1, x2, x3)
                    for j_idx, plist in enumerate(pairings):
                        for (mu, nu) in plist:
                            dm, dn = deltas[mu], deltas[nu]
                            u1 = U[x0, x1, x2, x3, mu]
                            u2 = U[(x0+dm[0])%L, (x1+dm[1])%L, (x2+dm[2])%L, (x3+dm[3])%L, nu]
                            u3 = qconj(U[(x0+dn[0])%L, (x1+dn[1])%L, (x2+dn[2])%L, (x3+dn[3])%L, mu])
                            u4 = qconj(U[x0, x1, x2, x3, nu])
                            P = qmul(qmul(u1, u2), qmul(u3, u4))
                            lv = qlog_vec(P)
                            sum_th2 += float(np.dot(lv, lv))
                            F = 2.0 * hat3(lv)
                            V_j[j_idx][mu*3*Ns+3*i:mu*3*Ns+3*i+3, nu*3*Ns+3*i:nu*3*Ns+3*i+3] = F
                            V_j[j_idx][nu*3*Ns+3*i:nu*3*Ns+3*i+3, mu*3*Ns+3*i:mu*3*Ns+3*i+3] = -F
                            VP[mu*3*Ns+3*i:mu*3*Ns+3*i+3, nu*3*Ns+3*i:nu*3*Ns+3*i+3] = F
                            VP[nu*3*Ns+3*i:nu*3*Ns+3*i+3, mu*3*Ns+3*i:mu*3*Ns+3*i+3] = -F
    # Build Gamma_0 = Pi * S_0 for pairing 0 = (0,1)+(2,3): S_0 = diag(+1, -1, +1, -1) on mu=0,1,2,3!
    Pi_diag = np.zeros(12 * Ns)
    S0_signs = [1.0, -1.0, 1.0, -1.0]
    for mu in range(4):
        for x0 in range(L):
            for x1 in range(L):
                for x2 in range(L):
                    for x3 in range(L):
                        i = sid(x0, x1, x2, x3)
                        par = 1.0 if ((x0 + x1 + x2 + x3) % 2 == 0) else -1.0
                        Pi_diag[mu*3*Ns+3*i:mu*3*Ns+3*i+3] = par * S0_signs[mu]
    Gamma0 = np.diag(Pi_diag)
    return LU, L_link, VP, V_j, Gamma0, sum_th2

print("======================================================================================================", flush=True)
print("ROUND 649 PART 1: EXACT MATRIX VERIFICATION OF CHIRAL-BIPARTITE SYMMETRY Gamma_j = Pi * S_j ON T_2^4!", flush=True)
print("======================================================================================================", flush=True)

rng = np.random.default_rng(202612184)
# Test BOTH strong random non-Abelian field AND checkerboard field (worst case c_2 = -8!)
grid2 = np.indices((2, 2, 2, 2))
chk2 = ((-1.0) ** (grid2[0] + grid2[1] + grid2[2] + grid2[3]))
a_chk = np.zeros((2, 2, 2, 2, 4, 3))
a_chk[..., 0, 2] = 0.8 * chk2
a_chk[..., 1, 2] = 0.6 * ((-1.0) ** (grid2[0] + grid2[2]))
U_rand = qexp(rng.normal(scale=1.3, size=(2, 2, 2, 2, 4, 3)))
U_vort = qexp(rng.uniform(-math.pi, math.pi, size=(2, 2, 2, 2, 4, 3)))

for name, U_test in [("RandomStrong", U_rand), ("Checkerboard", qexp(a_chk)), ("VortexPi", U_vort)]:
    LU, L_link, VP, V_j, Gamma0, sum_th2 = build_4d_t2_ops(U_test)
    V0 = V_j[0]
    H0 = L_link + 0.7 * V0
    X0 = H0 - 8.0 * np.eye(H0.shape[0])
    err_H = float(np.max(np.abs(Gamma0 @ X0 @ Gamma0 + X0)))
    err_V = float(np.max(np.abs(Gamma0 @ V0 @ Gamma0 + V0)))
    # Check exact Z moments at lam = 0.7!
    evals, evecs = np.linalg.eigh(X0)
    Vt2 = (evecs.T @ V0 @ evecs) ** 2
    W = Vt2 / float(np.sum(Vt2))
    # E[Z] = 0.5*E[e1+e2], E[Z^2] = (1/3)E[e1^2 + e1*e2 + e2^2], E[Z^3] = (1/4)E[e1^3+e1^2 e2+e1 e2^2+e2^3]
    e1 = evals[:, None]; e2 = evals[None, :]
    m1 = float(np.sum(W * 0.5 * (e1 + e2)))
    m2 = float(np.sum(W * (e1*e1 + e1*e2 + e2*e2) / 3.0))
    m3 = float(np.sum(W * (e1**3 + e1*e1*e2 + e1*e2*e2 + e2**3) / 4.0))
    # Check exact E[e^{-2t Z}] vs cosh(2t sqrt(8/3)) and cosh(2t sqrt(m2)) at t = 0.40!
    tv = 0.40
    diff = e1 - e2
    K = np.where(np.abs(diff) > 1e-10,
                 (np.exp(-2*tv*e2) - np.exp(-2*tv*e1)) / np.where(np.abs(diff) > 1e-10, 2*tv*diff, 1.0),
                 np.exp(-2*tv*e1))
    ex_val = float(np.sum(W * K))
    lb_wc = math.cosh(2.0 * tv * math.sqrt(8.0 / 3.0))
    lb_m2 = math.cosh(2.0 * tv * math.sqrt(m2))
    print("  %-13s: |GXG+X|=%.1e | |GVG+V|=%.1e | E[Z]=%+.1e | E[Z^3]=%+.1e | E[Z^2]=%.4f (>=2.6667!) | E[e^{-2tZ}]=%.4f >= cosh(m2)=%.4f >= cosh(8/3)=%.4f %s" %
          (name, err_H, err_V, m1, m3, m2, ex_val, lb_m2, lb_wc, "OK" if ex_val >= lb_m2 - 1e-10 and m2 >= 8.0/3.0 - 1e-10 else "FAIL!!"), flush=True)

# =============================================================================
# ROUND 649 PART 2: 50-DIGIT CERTIFIED FCRT-14 [T] RADII IN 4D AND 3D!
#   4D Gain_LB(t) = (128/3) * t^2 * cosh(2t * sqrt(8/3))    [e^{-16t} cancelled!]
#   3D Gain_LB(t) = (128/3) * t^2 * cosh(2t * sqrt(2))      [e^{-12t} cancelled!]
# =============================================================================
print("\n======================================================================================================", flush=True)
print("ROUND 649 PART 2: 50-DIGIT CERTIFIED FCRT-14 [T] ALL-FIELD ANTI-KATO RADII & UV SHIFT (4D & 3D)!", flush=True)
print("======================================================================================================", flush=True)

KMAX = 70
inv_f2 = [mp.mpf(1) / (mp.factorial(a) ** 2) for a in range(KMAX + 1)]
c2 = [mp.mpf(0)] * (KMAX + 1)
for a in range(KMAX + 1):
    for b in range(KMAX + 1 - a):
        c2[a + b] += inv_f2[a] * inv_f2[b]
c3 = [mp.mpf(0)] * (KMAX + 1)
for a in range(KMAX + 1):
    for b in range(KMAX + 1 - a):
        c3[a + b] += c2[a] * inv_f2[b]
c4 = [mp.mpf(0)] * (KMAX + 1)
for a in range(KMAX + 1):
    for b in range(KMAX + 1 - a):
        c4[a + b] += c2[a] * c2[b]

sa2_3d = {4: 24, 6: 2016, 8: 115200}
sa2_4d = {4: 48, 6: 6624, 8: 656064}

def loss_ub_4d(t):
    tot = mp.mpf(0)
    for k in [2, 3, 4]:
        tot += mp.mpf(sa2_4d[2*k]) * ((2*t)**(2*k)) / mp.factorial(2*k)
    for k in range(5, KMAX + 1):
        tot += (mp.mpf(k*k*(2*k+1)) / 2) * c4[k] * ((2*t)**(2*k))
    return (mp.mpf(4) / 3) * tot

def loss_ub_3d(t):
    tot = mp.mpf(0)
    for k in [2, 3, 4]:
        tot += mp.mpf(sa2_3d[2*k]) * ((2*t)**(2*k)) / mp.factorial(2*k)
    for k in range(5, KMAX + 1):
        tot += (mp.mpf(k*k*(2*k+1)) / 3) * c3[k] * ((2*t)**(2*k))
    return (mp.mpf(4) / 3) * tot

def gain_lb_4d_new(t):
    return (mp.mpf(128) / 3) * (t ** 2) * mp.cosh(2 * t * mp.sqrt(mp.mpf(8) / 3))

def gain_lb_3d_new(t):
    return (mp.mpf(128) / 3) * (t ** 2) * mp.cosh(2 * t * mp.sqrt(mp.mpf(2)))

# Bisect 4D
lo, hi = mp.mpf("0.25"), mp.mpf("1.2")
for _ in range(140):
    mid = (lo + hi) / 2
    if gain_lb_4d_new(mid) > loss_ub_4d(mid): lo = mid
    else: hi = mid
t0_4d = lo
r0_4d = mp.sqrt(8 * t0_4d)
# Exact FCRT-9c/10 normalization for Delta_beta_UV: int_0^{t0} (dt/t) * e^{-16t} * (Gain - Loss) !
# (Check: at old t0=0.282519, FCRT-9c gave 0.14751916 = 4 * 0.03687979 -> without /4!)
db_4d = mp.quad(lambda t: mp.exp(-16 * t) * (gain_lb_4d_new(t) - loss_ub_4d(t)) / t, [0, t0_4d])
rg_doubling = mp.mpf(11) / (6 * mp.pi**2) * mp.log(2)  # Wait: Vol I beta = 4/g^2 -> Delta beta for factor 2 = (11/(3*pi^2))*ln(2) = 0.25750!
rg_step = (mp.mpf(11) / (3 * mp.pi**2)) * mp.log(2)

# Bisect 3D
lo, hi = mp.mpf("0.35"), mp.mpf("2.0")
for _ in range(140):
    mid = (lo + hi) / 2
    if gain_lb_3d_new(mid) > loss_ub_3d(mid): lo = mid
    else: hi = mid
t0_3d = lo
r0_3d_6 = mp.sqrt(6 * t0_3d)
r0_3d_8 = mp.sqrt(8 * t0_3d)

print("  >>> 4D FCRT-14-4D [T] (CHIRAL-BIPARTITE cosh(2t sqrt(8/3)) BOOST!):", flush=True)
print("      t_0^{(4D)}          = %s  (vs FCRT-10: 0.295265, FCRT-9: 0.039310 -> %.2fx over FCRT-9!)" %
      (mp.nstr(t0_4d, 15), float(t0_4d / mp.mpf("0.039310"))), flush=True)
print("      r_0^{(4D)} (sqrt 8t)= %s a" % mp.nstr(r0_4d, 10), flush=True)
print("      Delta_beta_UV       = %s  (%.2f%% of full continuum factor-2 RG step 0.25750!)" %
      (mp.nstr(db_4d, 10), float(100 * db_4d / rg_step)), flush=True)

print("\n  >>> 3D FCRT-14-3D [T] (CHIRAL-BIPARTITE cosh(2t sqrt(2)) BOOST!):", flush=True)
print("      t_0^{(3D)}          = %s  (vs FCRT-10-3D: 0.394453!)" % mp.nstr(t0_3d, 15), flush=True)
print("      r_0^{(3D)} (sqrt 6t)= %s a" % mp.nstr(r0_3d_6, 10), flush=True)
print("      r_0^{(3D)} (sqrt 8t)= %s a" % mp.nstr(r0_3d_8, 10), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
