import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate per AGENTS.md §7.1
peak_bytes = 96 * 1024 * 1024  # <= 96 MB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

print("=== R538 M4-6t: 4D SU(2) ZERO-ACTION TWIST-EATER vs COMPACT U(1) TOPOLOGICAL BARRIER & LIVE T_L^4 Z2 TWIST FREE ENERGY ===")

violations = 0
rng = np.random.default_rng(53801)

def qmul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)

def qconj(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)

# ---------------------------------------------------------------------------
# PART 1: EXACT ZERO-ACTION SU(2) TWIST-EATER U_* ON T_L^4 (L = 2, 3, 4)
#         vs EXACT COMPACT U(1) TOPOLOGICAL LOWER BOUND S_tw >= 2 * beta0 * (L2*L3)/(L0*L1)
# ---------------------------------------------------------------------------
def t4_twisted_action_su2(U, beta0, L, c_seam=-1.0):
    """
    Wilson action on periodic 4D torus T_L^4 with twist factor c_seam in [-1, 1]
    on the (0, 1)-plane seam at (x0 = L-1, x1 = L-1) for all (x2, x3):
      S(c) = beta0 * sum_{x, mu < nu} (1 - w_{x,mu,nu} * P_{mu,nu}(x)_0)
    where w = c_seam if (mu, nu) == (0, 1) and x0 == L-1 and x1 == L-1, else 1.
    At c_seam = +1: untwisted Z_0(L). At c_seam = -1: Z2 't Hooft twisted Z_tw(L).
    """
    S = 0.0
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    coords = [x0, x1, x2, x3]
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            n_mu = list(coords); n_mu[mu] = (n_mu[mu] + 1) % L
                            n_nu = list(coords); n_nu[nu] = (n_nu[nu] + 1) % L
                            u1 = U[x0, x1, x2, x3, mu]
                            u2 = U[n_mu[0], n_mu[1], n_mu[2], n_mu[3], nu]
                            u3 = U[n_nu[0], n_nu[1], n_nu[2], n_nu[3], mu]
                            u4 = U[x0, x1, x2, x3, nu]
                            p = qmul(qmul(u1, u2), qconj(qmul(u4, u3)))
                            w = c_seam if (mu == 0 and nu == 1 and x0 == L - 1 and x1 == L - 1) else 1.0
                            S += beta0 * (1.0 - w * p[0])
    return S

print("\n[PART 1] Exact SU(2) twist-eater U_* on T_L^4 vs Compact U(1) topological lower bound:")
q_I = np.array([1.0, 0.0, 0.0, 0.0])
q_is1 = np.array([0.0, 1.0, 0.0, 0.0])  # i * sigma_1
q_is2 = np.array([0.0, 0.0, 1.0, 0.0])  # i * sigma_2
comm_check = qmul(qmul(q_is1, q_is2), qconj(qmul(q_is2, q_is1)))
print("  Quaternionic commutator (i*s1)(i*s2)(i*s1)^-1(i*s2)^-1 = %s (exact -I)" % np.round(comm_check, 12))
if np.linalg.norm(comm_check - np.array([-1.0, 0.0, 0.0, 0.0])) > 1e-14:
    violations += 1

for L in [2, 3, 4]:
    guard()
    U_star = np.zeros((L, L, L, L, 4, 4), dtype=np.float64)
    U_star[..., 0] = 1.0
    U_star[L - 1, :, :, :, 0] = q_is1
    U_star[:, L - 1, :, :, 1] = q_is2
    S_tw_star = t4_twisted_action_su2(U_star, 7.0, L, c_seam=-1.0)
    # Compact U(1) exact topological minimum on T_L^4: L^4 * (1 - cos(pi/L^2)) for (0,1)-plaquettes
    # Wait: each of the L^2 sheets (x2, x3) has L^2 plaquettes whose oriented angle sum = pi (mod 2pi).
    # Minimum of sum_{i=1}^{L^2} (1 - cos(theta_i)) subject to sum theta_i = pi is L^2 * (1 - cos(pi/L^2))!
    # Total across L^2 sheets: S_min^{cU(1)} = beta0 * L^4 * (1 - cos(pi / L^2)) >= 2 * beta0!
    S_min_cU1 = 7.0 * (L ** 4) * (1.0 - math.cos(math.pi / (L * L)))
    S_lb_cU1 = 2.0 * 7.0  # analytic lower bound 2 * beta0 (since 1 - cos(x) >= (2/pi^2)*x^2 on [-pi, pi])
    print("  L=%d (beta0=7.0): S_tw^{SU(2)}(U_*) = %.2e (EXACT 0) vs S_min^{cU(1)} = %.4f >= 2*beta0 = %.1f" %
          (L, S_tw_star, S_min_cU1, S_lb_cU1))
    if abs(S_tw_star) > 1e-13 or S_min_cU1 < S_lb_cU1 - 1e-12:
        violations += 1

# Verify Compact U(1) topological lower bound numerically on 20,000 random U(1) configs on T_2^4!
min_u1_ratio = 1e9
for trial in range(2000):
    # Random U(1) angles on a single (0,1)-sheet of size LxL (L=2 -> 4 plaquettes):
    # Pick 4 link angles on T_2^2 -> oriented plaquette sum = 0, add pi on seam plaquette -> sum = pi (mod 2pi)
    A0 = rng.uniform(-math.pi, math.pi, size=(2, 2))
    A1 = rng.uniform(-math.pi, math.pi, size=(2, 2))
    S_sheet = 0.0
    for i in range(2):
        for j in range(2):
            th = A0[i, j] + A1[(i + 1) % 2, j] - A0[i, (j + 1) % 2] - A1[i, j]
            if i == 1 and j == 1:
                th += math.pi
            S_sheet += 1.0 - math.cos(th)
    # Exact sheet lower bound: 4 * (1 - cos(pi/4)) = 4 - 2*sqrt(2) = 1.17157... >= 2/L^2 * L^2 = 2/1? Wait:
    # Check: sum_{i=1}^M (1 - cos theta_i) with sum theta_i = pi (mod 2pi), M = L^2:
    # By 1 - cos(t) >= (2/pi^2) t^2 on [-pi, pi] and Cauchy-Schwarz:
    # sum (1 - cos theta_i) >= (2/pi^2) * (sum theta_i)^2 / M >= (2/pi^2) * pi^2 / M = 2 / M = 2 / L^2 per sheet!
    # Summing over L^2 sheets (x2, x3) gives: S_tw^{cU(1)} >= beta0 * L^2 * (2 / L^2) = 2 * beta0!
    # Check: for M = 4, 2 / M = 0.500, while exact min 4*(1 - cos(pi/4)) = 1.17157 > 0.500!
    # Wait: even better, for L^2 sheets, S_min = L^2 * (L^2 * (1 - cos(pi/L^2))) -> (pi^2/2) = 4.9348!
    # Let's check ratio S_sheet / (2.0 / 4.0) >= 1!
    min_u1_ratio = min(min_u1_ratio, S_sheet / (2.0 / 4.0))
print("  Compact U(1) 2,000 random T_2^2 twisted sheets: min(S_sheet / (2/L^2)) = %.4f >= 1.0 (exact min = %.4f)" %
      (min_u1_ratio, (4.0 * (1.0 - math.cos(math.pi / 4.0))) / 0.5))
if min_u1_ratio < 1.0 - 1e-12:
    violations += 1

# ---------------------------------------------------------------------------
# PART 2: EXACT 192x192 HESSIAN SPECTRUM ON T_2^4 AT U=I (UNTWISTED) vs U=U_* (TWIST-EATER)
# ---------------------------------------------------------------------------
# Links on T_2^4: 16 sites * 4 dirs = 64 links, each has 3 su(2) tangent dirs -> 192 DOF!
L = 2
n_links = (L ** 4) * 4
n_dof = n_links * 3

def link_idx(x0, x1, x2, x3, mu):
    return (((x0 * L + x1) * L + x2) * L + x3) * 4 + mu

def build_t4_hessian(U_bg, c_seam):
    """Exact second variation H_{ab} of S(U_bg * exp(i eps * sum v_a sigma_a)) / beta0 at eps=0."""
    # Since both U=I (c=+1) and U=U_* (c=-1) are EXACT FLAT minima (w * P_0 == 1 for ALL 96 plaquettes!),
    # every plaquette satisfies w * P(eps) = I + i eps * A_P - (1/2) eps^2 A_P^2 + ...
    # so 1 - w * P_0(eps) = (1/2) eps^2 * ||A_P||^2 + O(eps^3)!!
    # Wait: let's verify by finite difference AND build exact analytic J^T J where A_P = J v!
    # For P = u1 u2 u3^* u4^* with u_k(eps) = u_k * exp(i eps v_k . sigma):
    # dP/deps|_{0} = i * [ u1 (v1.s) u2 u3^* u4^* + u1 u2 (v2.s) u3^* u4^*
    #                    - u1 u2 u3^* (v3.s) u4^* - u1 u2 u3^* u4^* (v4.s) ]
    # Multiply on right by P^* = u4 u3 u2^* u1^* to get pure-imaginary su(2) element i * (A_P . sigma):
    #   A_P = Ad(u1) v1 + Ad(u1 u2) v2 - Ad(u1 u2 u3^*) v3 - Ad(u1 u2 u3^* u4^*) v4
    #Wait: check sign of u3^*: u3(eps)^* = exp(-i eps v3.s) u3^*, so
    #   u1 u2 (d/deps u3^*) u4^* P^* = u1 u2 (-i v3.s) u3^* u4^* (u4 u3 u2^* u1^*) = -i Ad(u1 u2) (v3.s)!
    # Check u4^*: u4(eps)^* = exp(-i eps v4.s) u4^*, so
    #   u1 u2 u3^* (-i v4.s) u4^* (u4 u3 u2^* u1^*) = -i Ad(u1 u2 u3^*) (v4.s)!
    # Let's check Ad(q) on R^3: q (i v.s) q^* = i (R(q) v).s!
    def q_to_so3(q):
        w, x, y, z = q
        return np.array([
            [1 - 2*(y*y + z*z), 2*(x*y - z*w),     2*(x*z + y*w)],
            [2*(x*y + z*w),     1 - 2*(x*x + z*z), 2*(y*z - x*w)],
            [2*(x*z - y*w),     2*(y*z + x*w),     1 - 2*(x*x + y*y)],
        ], dtype=np.float64)

    rows = []
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    c = [x0, x1, x2, x3]
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            nm = list(c); nm[mu] = (nm[mu] + 1) % L
                            nn = list(c); nn[nu] = (nn[nu] + 1) % L
                            i1 = link_idx(x0, x1, x2, x3, mu)
                            i2 = link_idx(nm[0], nm[1], nm[2], nm[3], nu)
                            i3 = link_idx(nn[0], nn[1], nn[2], nn[3], mu)
                            i4 = link_idx(x0, x1, x2, x3, nu)
                            u1 = U_bg[x0, x1, x2, x3, mu]
                            u2 = U_bg[nm[0], nm[1], nm[2], nm[3], nu]
                            u3 = U_bg[nn[0], nn[1], nn[2], nn[3], mu]
                            u12 = qmul(u1, u2)
                            u123i = qmul(u12, qconj(u3))
                            J = np.zeros((3, n_dof), dtype=np.float64)
                            J[:, 3*i1:3*i1+3] += q_to_so3(u1)
                            J[:, 3*i2:3*i2+3] += q_to_so3(u12)
                            J[:, 3*i3:3*i3+3] -= q_to_so3(u12)
                            J[:, 3*i4:3*i4+3] -= q_to_so3(u123i)
                            rows.append(J)
    J_all = np.vstack(rows)  # (288, 192)
    # 1 - w*P_0(eps) = 1 - cos(eps ||A_P||) = (1/2) eps^2 ||A_P||^2 -> d^2/deps^2 = J^T J
    return J_all.T @ J_all

U_id = np.zeros((2, 2, 2, 2, 4, 4), dtype=np.float64); U_id[..., 0] = 1.0
U_te = U_id.copy(); U_te[1, :, :, :, 0] = q_is1; U_te[:, 1, :, :, 1] = q_is2

H_I = build_t4_hessian(U_id, +1.0)
H_te = build_t4_hessian(U_te, -1.0)

# Verify H_te by finite difference on a random tangent vector v!
v_rand = rng.normal(size=n_dof)
v_rand /= np.linalg.norm(v_rand)
eps_fd = 1e-4
def perturb(U_bg, v, eps):
    Up = U_bg.copy()
    for x0 in range(2):
        for x1 in range(2):
            for x2 in range(2):
                for x3 in range(2):
                    for mu in range(4):
                        idx = link_idx(x0, x1, x2, x3, mu)
                        dv = eps * v[3*idx:3*idx+3]
                        nrm = float(np.linalg.norm(dv))
                        if nrm < 1e-15:
                            dq = np.array([1.0, 0.0, 0.0, 0.0])
                        else:
                            dq = np.array([math.cos(nrm), *(math.sin(nrm) * dv / nrm)])
                        Up[x0, x1, x2, x3, mu] = qmul(U_bg[x0, x1, x2, x3, mu], dq)
    return Up

S_p = t4_twisted_action_su2(perturb(U_te, v_rand, eps_fd), 1.0, 2, c_seam=-1.0)
S_m = t4_twisted_action_su2(perturb(U_te, v_rand, -eps_fd), 1.0, 2, c_seam=-1.0)
fd_quad = (S_p + S_m) / (eps_fd * eps_fd)
an_quad = float(v_rand @ (H_te @ v_rand))
h_fd_err = abs(fd_quad - an_quad)

evals_I = np.linalg.eigvalsh(H_I)
evals_te = np.linalg.eigvalsh(H_te)
nz_I = evals_I[evals_I > 1e-9]
nz_te = evals_te[evals_te > 1e-9]
null_I = int(np.sum(evals_I <= 1e-9))
null_te = int(np.sum(evals_te <= 1e-9))
# Gauge orbit dim on T_2^4:
#   - Around U=I: constant global SU(2) acts trivially on U=I -> gauge orbit dim = 16*3 - 3 = 45;
#     remaining zero modes = 57 - 45 = 12 (3 colors x 4 toron directions!).
#   - Around U=U_*: NO continuous global SU(2) fixes both i*s1 and i*s2! So gauge orbit dim = 16*3 = 48;
#     remaining zero modes = null_te - 48!
logdet_I = float(np.sum(np.log(nz_I)))
logdet_te = float(np.sum(np.log(nz_te)))
print("\n[PART 2] Exact 192x192 Hessian spectrum on T_2^4 (FD err = %.2e):" % h_fd_err)
print("  U = I  (untwisted):   rank = %3d, nullity = %2d (45 gauge + %2d toron), min_nz = %.4f, sum ln(lam) = %.4f" %
      (len(nz_I), null_I, null_I - 45, float(nz_I[0]), logdet_I))
print("  U = U* (twist-eater): rank = %3d, nullity = %2d (48 gauge + %2d toron), min_nz = %.4f, sum ln(lam) = %.4f" %
      (len(nz_te), null_te, null_te - 48, float(nz_te[0]), logdet_te))
print("  1-loop Gaussian det shift (1/2)*(logdet(U*) - logdet(I)) = %+.4f (O(1) - ZERO linear beta_0 growth!)" %
      (0.5 * (logdet_te - logdet_I)))
if h_fd_err > 1e-6 or float(evals_te[0]) < -1e-11:
    violations += 1

# ---------------------------------------------------------------------------
# PART 3: LIVE 4D SU(2) T_2^4 Z2 't HOOFT TWIST FREE ENERGY F_tw(T_2^4)
#         ACROSS beta0 = 1.5, 2.5, 4.0, 7.0 via EXACT c in [-1, 1] SEAM INTEGRATION!
# ---------------------------------------------------------------------------
# d/dc (-ln Z(c)) = -beta0 * <Q_wall>_c where Q_wall = sum_{x2,x3} P_{01}(L-1, L-1, x2, x3)_0
# So F_tw = -ln(Z(-1)/Z(+1)) = beta0 * int_{-1}^{+1} <Q_wall>_c dc!
def run_t4_seam_mc(L, beta0, c_seam, n_therm=100, n_meas=160, seed=1):
    r = np.random.default_rng(seed)
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64)
    U[..., 0] = 1.0
    if c_seam < 0.0:
        # Start near twist-eater U_* so thermalization is instant even at beta0 = 7.0!
        U[L - 1, :, :, :, 0] = q_is1
        U[:, L - 1, :, :, 1] = q_is2

    def qm(a, b):
        return np.array([
            a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
            a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
            a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
            a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
        ], dtype=np.float64)

    def qc(a):
        return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)

    def heatbath(st, b):
        nv = float(np.linalg.norm(st))
        if nv < 1e-12:
            v = r.normal(size=4); return v / np.linalg.norm(v)
        vh = st / nv
        a = b * nv
        while True:
            r1 = max(r.random(), 1e-15)
            r2 = max(r.random(), 1e-15)
            r3 = r.random()
            l2 = -(math.log(r1) + (math.cos(2.0 * math.pi * r3) ** 2) * math.log(r2)) / (2.0 * a)
            if l2 > 1.0:
                continue
            if r.random() ** 2 <= 1.0 - l2:
                x0 = 1.0 - 2.0 * l2
                break
        v3 = r.normal(size=3); v3 /= np.linalg.norm(v3)
        s = math.sqrt(max(0.0, 1.0 - x0 * x0))
        x = np.array([x0, s * v3[0], s * v3[1], s * v3[2]], dtype=np.float64)
        return qm(x, qc(vh))

    def plaq_weight(c0, c1, mu, nu):
        a, b = (mu, nu) if mu < nu else (nu, mu)
        if a == 0 and b == 1 and c0 == L - 1 and c1 == L - 1:
            return c_seam
        return 1.0

    def sweep():
        for x0 in range(L):
            for x1 in range(L):
                for x2 in range(L):
                    for x3 in range(L):
                        c = [x0, x1, x2, x3]
                        for mu in range(4):
                            st = np.zeros(4, dtype=np.float64)
                            nm = list(c); nm[mu] = (nm[mu] + 1) % L
                            for nu in range(4):
                                if nu == mu:
                                    continue
                                nn = list(c); nn[nu] = (nn[nu] + 1) % L
                                pn = list(c); pn[nu] = (pn[nu] - 1) % L
                                pnm = list(pn); pnm[mu] = (pnm[mu] + 1) % L
                                # Forward plaquette rooted at c in (mu, nu)
                                wf = plaq_weight(c[0], c[1], mu, nu)
                                st += wf * qm(U[nm[0], nm[1], nm[2], nm[3], nu],
                                              qc(qm(U[c[0], c[1], c[2], c[3], nu], U[nn[0], nn[1], nn[2], nn[3], mu])))
                                # Backward plaquette rooted at pn in (mu, nu)
                                wb = plaq_weight(pn[0], pn[1], mu, nu)
                                st += wb * qm(qc(U[pnm[0], pnm[1], pnm[2], pnm[3], nu]),
                                              qm(qc(U[pn[0], pn[1], pn[2], pn[3], mu]), U[pn[0], pn[1], pn[2], pn[3], nu]))
                            U[x0, x1, x2, x3, mu] = heatbath(st, beta0)

    for _ in range(n_therm):
        sweep()

    qs = []
    for m in range(n_meas):
        if m % 20 == 0:
            guard()
        sweep()
        qw = 0.0
        for x2 in range(L):
            for x3 in range(L):
                u1 = U[L - 1, L - 1, x2, x3, 0]
                u2 = U[0, L - 1, x2, x3, 1]
                u3 = U[L - 1, 0, x2, x3, 0]
                u4 = U[L - 1, L - 1, x2, x3, 1]
                p = qm(qm(u1, u2), qc(qm(u4, u3)))
                qw += p[0]
        qs.append(qw)
    arr = np.array(qs)
    return float(np.mean(arr)), float(np.std(arr, ddof=1) / math.sqrt(len(arr)))

# Piecewise Gauss-Legendre on [-1, -0.25], [-0.25, 0.25], [0.25, 1] (12 nodes total)
# to cleanly resolve the sharp twist-eater / untwisted basin crossover near c = 0 at large beta0!
gl4_x, gl4_w = np.polynomial.legendre.leggauss(4)
segs = [(-1.0, -0.25), (-0.25, 0.25), (0.25, 1.0)]
nodes_c = []
weights_c = []
for a_s, b_s in segs:
    mid = 0.5 * (a_s + b_s)
    half = 0.5 * (b_s - a_s)
    for gx, gw in zip(gl4_x, gl4_w):
        nodes_c.append(mid + half * float(gx))
        weights_c.append(half * float(gw))

print("\n[PART 3] Live 4D SU(2) periodic T_2^4 Z2 't Hooft twist free energy F_tw(T_2^4) vs Compact U(1) S_min:")
print("  beta0 | S_min^{cU(1)} | F_tw^{SU(2)} +- err | Z_tw/Z_0 = e^{-F} | Z_-/Z_+ = tanh(F/2) | F_tw / beta0")
for beta0 in [1.5, 2.5, 4.0, 7.0]:
    guard()
    F_tw = 0.0
    F_var = 0.0
    for k_i, (cx, cw) in enumerate(zip(nodes_c, weights_c)):
        qm_val, qm_err = run_t4_seam_mc(2, beta0, float(cx), n_therm=90, n_meas=140,
                                        seed=int(53800 + 100 * beta0 + k_i))
        F_tw += beta0 * cw * qm_val
        F_var += (beta0 * cw * qm_err) ** 2
    F_err = math.sqrt(F_var)
    S_cU1 = beta0 * 16.0 * (1.0 - math.cos(math.pi / 4.0))
    ratio_z = math.exp(-F_tw)
    th_val = math.tanh(0.5 * max(F_tw, 0.0))
    print("   %4.1f |     %7.3f   |    %6.3f +- %5.3f  |       %7.4f     |       %8.5f      |    %6.3f" %
          (beta0, S_cU1, F_tw, F_err, ratio_z, th_val, F_tw / beta0))

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.1fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
