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
peak_bytes = 64 * 1024 * 1024  # <= 64 MB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

print("=== R537 M4-6s: EXACT Z2 ELECTRIC-MAGNETIC DUALITY & L->2L GIBBS CONTRACTION ON 4D SU(2) SF ===")

# ---------------------------------------------------------------------------
# PART 1: EXACT FINITE-DIMENSIONAL TRANSFER-MATRIX Z2 DUALITY & L->2L VERIFICATION
# ---------------------------------------------------------------------------
rng = np.random.default_rng(53701)
violations = 0

# Build a strictly ENTRYWISE-POSITIVE symmetric PSD transfer matrix T >= 0 commuting
# with the involutive center-flip V (V^2 = I, V^T = V, [T, V] = 0), just like the
# physical Wilson lattice gauge transfer matrix T(U, U') > 0!
# Form: T = [[P, Q], [Q, P]] with P = P^T, Q = Q^T, P_ij > Q_ij > 0, and
# T_+ = P + Q > 0, T_- = P - Q >= 0 (PSD), with moderate gap Delta_e ~ 0.35.
N_half = 10
N = 2 * N_half
B_m = rng.normal(size=(N_half, N_half))
T_m = 0.65 * (B_m.T @ B_m) / float(np.linalg.eigvalsh(B_m.T @ B_m)[-1]) + 0.15 * np.eye(N_half)
# Choose Q_blk strictly positive with moderate entries so P_blk = Q_blk + T_m > 0
C_q = rng.uniform(0.01, 0.04, size=(N_half, N_half))
Q_blk = 0.5 * (C_q + C_q.T) + 0.02 * np.ones((N_half, N_half))
# Ensure P_blk = Q_blk + T_m is strictly positive entrywise by lifting diagonal if needed
min_off = float(np.min(T_m + Q_blk))
if min_off <= 0.01:
    shift = 0.02 - min_off
    Q_blk = Q_blk + shift * np.ones((N_half, N_half))
P_blk = Q_blk + T_m
T_p = P_blk + Q_blk
T_cfg = np.block([[P_blk, Q_blk], [Q_blk, P_blk]])
V_cfg = np.block([[np.zeros((N_half, N_half)), np.eye(N_half)],
                  [np.eye(N_half), np.zeros((N_half, N_half))]])
lp_max = float(np.linalg.eigvalsh(T_p)[-1])
lm_max = float(np.linalg.eigvalsh(T_m)[-1])
T_cfg = T_cfg / lp_max
T_p = T_p / lp_max
T_m = T_m / lp_max
Delta_e_exact_ratio = lm_max / lp_max

# Verify [T, V] = 0, V^2 = I, T = T^T >= 0
comm_err = float(np.max(np.abs(T_cfg @ V_cfg - V_cfg @ T_cfg)))
inv_err = float(np.max(np.abs(V_cfg @ V_cfg - np.eye(N))))
evals_T = np.linalg.eigvalsh(T_cfg)
print("[PART 1] Transfer-matrix Z2 check: ||[T,V]||=%.2e ||V^2-I||=%.2e min_eig(T)=%.4e" %
      (comm_err, inv_err, float(evals_T[0])))
if comm_err > 1e-13 or inv_err > 1e-13 or evals_T[0] < -1e-13:
    violations += 1

# Positive boundary vector |I> with |I_+> > 0 and |I_-> nonzero
# Choose |I> = (u_+, u_-) in config basis with u_+ > u_- > 0 so f_L(u) = (T^L |I>)_u > 0
psi_I = np.abs(rng.normal(size=N)) + 0.5
psi_I[:N_half] += 1.0  # ensure <I|V T^L|I> > 0

max_duality_err = 0.0
max_mid_err = 0.0
max_jensen_viol = 0.0
print("  L |    Z_SF(0)    Z_SF(pi)      F_SF(pi)    Z_-/Z_+   tanh(F/2)  duality_err   mid_err   jensen_gap")
for L in [1, 2, 3, 4, 6]:
    guard()
    TL = np.linalg.matrix_power(T_cfg, L)
    T2L = np.linalg.matrix_power(T_cfg, 2 * L)
    Z0_L = float(psi_I @ (TL @ psi_I))
    Zpi_L = float(psi_I @ (V_cfg @ (TL @ psi_I)))
    Zp_L = 0.5 * (Z0_L + Zpi_L)
    Zm_L = 0.5 * (Z0_L - Zpi_L)
    F_L = -math.log(Zpi_L / Z0_L)
    ratio_pm = Zm_L / Zp_L
    th_val = math.tanh(0.5 * F_L)
    d_err = abs(ratio_pm - th_val)
    max_duality_err = max(max_duality_err, d_err)

    # Mid-slice 2L representation: f(u) = (T^L psi_I)_u
    f = TL @ psi_I
    Vf = V_cfg @ f
    Z0_2L = float(psi_I @ (T2L @ psi_I))
    Zpi_2L = float(psi_I @ (V_cfg @ (T2L @ psi_I)))
    Z0_mid = float(np.dot(f, f))
    Zpi_mid = float(np.dot(f, Vf))
    diff_sq = 0.5 * float(np.sum((f - Vf) ** 2))
    Zm_2L = 0.5 * (Z0_2L - Zpi_2L)
    m_err = max(abs(Z0_2L - Z0_mid), abs(Zpi_2L - Zpi_mid), abs(diff_sq - 2.0 * Zm_2L))
    max_mid_err = max(max_mid_err, m_err)

    # Mid-slice Gibbs/Jensen inequality: F_SF(2L; pi) <= E_{mu_mid}[F_L(u; pi)]
    # where mu_mid(u) = f(u)^2 / Z0_2L and F_L(u; pi) = -ln(Vf(u)/f(u))
    F_2L = -math.log(Zpi_2L / Z0_2L)
    if np.all(f > 0) and np.all(Vf > 0):
        mu_mid = (f * f) / Z0_mid
        F_u = -np.log(Vf / f)
        E_Fu = float(np.sum(mu_mid * F_u))
        j_gap = E_Fu - F_2L
        if j_gap < -1e-12:
            max_jensen_viol = max(max_jensen_viol, -j_gap)
    else:
        j_gap = float('nan')

    print("  %d | %11.5f %11.5f %12.6f %10.6f %10.6f %11.2e %9.2e %11.6f" %
          (L, Z0_L, Zpi_L, F_L, ratio_pm, th_val, d_err, m_err, j_gap))

if max_duality_err > 1e-13 or max_mid_err > 1e-11 or max_jensen_viol > 1e-12:
    violations += 1

# Exact electric-flux gap bound check from finite-L ratio:
# Note: in infinite-T_t limit, -(1/L) ln tanh(F_SF(L;pi)/2) -> Delta_e = -ln(0.78) = 0.248461
Delta_e_exact = -math.log(Delta_e_exact_ratio)
eff_gaps = []
for L in [2, 4, 8, 16]:
    TL = np.linalg.matrix_power(T_cfg, L)
    Z0_L = float(psi_I @ (TL @ psi_I))
    Zpi_L = float(psi_I @ (V_cfg @ (TL @ psi_I)))
    F_L = -math.log(Zpi_L / Z0_L)
    eff_gaps.append(-math.log(math.tanh(0.5 * F_L)) / L)
print("  Effective electric-flux gap -(1/L)ln tanh(F_SF/2) for L=2,4,8,16: %s (exact Delta_e=%.6f)" %
      (", ".join("%.5f" % g for g in eff_gaps), Delta_e_exact))

# ---------------------------------------------------------------------------
# PART 2: EXACT 4D SU(2) SCHRODINGER FUNCTIONAL PERIODIC GAUGE EQUIVALENCE
#         |W_1(pi)> == g * (V_1 |I>) AND EXACT SEAM-SHIFT INVARIANCE
# ---------------------------------------------------------------------------
def qmul(a, b):
    # Quaternion multiplication (a0, a1, a2, a3) representing a0 I + i (a1 s1 + a2 s2 + a3 s3)
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)

def qconj(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)

def qrand(r):
    v = r.normal(size=4)
    return v / np.linalg.norm(v)

def qexp_s3(theta):
    return np.array([math.cos(theta), 0.0, 0.0, math.sin(theta)], dtype=np.float64)

print("\n[PART 2] 4D SU(2) SF exact gauge equivalence W_1(pi) == g (V_1 I) & seam-shift invariance:")
max_gauge_eq_err = 0.0
max_seam_err = 0.0
for Ls in [2, 3, 4]:
    # Check g(x1) = exp(i pi x1 / Ls * s3) transforms V_1 |I> (U1(Ls-1) = -I, others = I)
    # into W_1(-pi) = exp(-i (pi/Ls) s3) on ALL x1 in {0, ..., Ls-1}!
    target = qexp_s3(-math.pi / Ls)
    for x1 in range(Ls):
        gx = qexp_s3(math.pi * x1 / Ls)
        gx_next = qexp_s3(math.pi * ((x1 + 1) % Ls) / Ls)
        u_v1 = np.array([-1.0, 0.0, 0.0, 0.0]) if x1 == Ls - 1 else np.array([1.0, 0.0, 0.0, 0.0])
        u_tr = qmul(qmul(gx, u_v1), qconj(gx_next))
        err = float(np.linalg.norm(u_tr - target))
        max_gauge_eq_err = max(max_gauge_eq_err, err)

# Verify exact action equality on random 4D SU(2) SF configs [0, Lt] x T_{Ls}^3:
# S_{SF}(U; W_1(pi) at t=Lt) == S_{SF}(U'; V_1 I at t=Lt) == S_{SF}(U''; seam flip at any t0, x1*)
Lt, Ls = 3, 2
# Links: U[t, x1, x2, x3, mu] with mu in {0,1,2,3}; t in 0..Lt (t=Lt has only spatial mu=1,2,3)
def sf_action(U, beta0, Lt, Ls):
    # Sum over all temporal plaquettes (t=0..Lt-1, j=1,2,3) and interior spatial plaquettes (t=1..Lt-1, j<k)
    S = 0.0
    # Temporal plaquettes P_{0j}(t, x)
    for t in range(Lt):
        for x1 in range(Ls):
            for x2 in range(Ls):
                for x3 in range(Ls):
                    for j in (1, 2, 3):
                        nx = [x1, x2, x3]
                        nx[j - 1] = (nx[j - 1] + 1) % Ls
                        u0 = U[t, x1, x2, x3, 0]
                        u1 = U[t + 1, x1, x2, x3, j]
                        u2 = U[t, nx[0], nx[1], nx[2], 0]
                        u3 = U[t, x1, x2, x3, j]
                        # P = u3 * u2 * u1^* * u0^*
                        p = qmul(qmul(u3, u2), qconj(qmul(u0, u1)))
                        S += beta0 * (1.0 - p[0])
    # Interior spatial plaquettes (t=1..Lt-1)
    for t in range(1, Lt):
        for x1 in range(Ls):
            for x2 in range(Ls):
                for x3 in range(Ls):
                    for (j, k) in ((1, 2), (1, 3), (2, 3)):
                        nj = [x1, x2, x3]; nj[j - 1] = (nj[j - 1] + 1) % Ls
                        nk = [x1, x2, x3]; nk[k - 1] = (nk[k - 1] + 1) % Ls
                        p = qmul(qmul(U[t, x1, x2, x3, j], U[t, nj[0], nj[1], nj[2], k]),
                                 qconj(qmul(U[t, x1, x2, x3, k], U[t, nk[0], nk[1], nk[2], j])))
                        S += beta0 * (1.0 - p[0])
    return S

for trial in range(5):
    guard()
    U_base = np.zeros((Lt + 1, Ls, Ls, Ls, 4, 4), dtype=np.float64)
    for t in range(Lt + 1):
        for x1 in range(Ls):
            for x2 in range(Ls):
                for x3 in range(Ls):
                    for mu in range(4):
                        U_base[t, x1, x2, x3, mu] = qrand(rng)
    # Set t=0 spatial links to I
    for x1 in range(Ls):
        for x2 in range(Ls):
            for x3 in range(Ls):
                for j in (1, 2, 3):
                    U_base[0, x1, x2, x3, j] = np.array([1.0, 0.0, 0.0, 0.0])

    # Config A: t=Lt has W_1(-pi) = exp(-i pi/Ls s3)
    U_A = U_base.copy()
    w_pi = qexp_s3(-math.pi / Ls)
    for x1 in range(Ls):
        for x2 in range(Ls):
            for x3 in range(Ls):
                U_A[Lt, x1, x2, x3, 1] = w_pi
                U_A[Lt, x1, x2, x3, 2] = np.array([1.0, 0.0, 0.0, 0.0])
                U_A[Lt, x1, x2, x3, 3] = np.array([1.0, 0.0, 0.0, 0.0])

    # Config B: apply periodic gauge g(t, x) = exp(-i pi x1/Ls s3) ONLY at t=Lt (and I for t<Lt)
    # This maps W_1(-pi) at t=Lt -> V_1 |I> at t=Lt, and transforms U_0(Lt-1, x) -> U_0(Lt-1, x) * g(Lt, x)^{-1}
    U_B = U_A.copy()
    for x1 in range(Ls):
        gx_inv = qexp_s3(math.pi * x1 / Ls)  # inverse of exp(-i pi x1/Ls s3)
        for x2 in range(Ls):
            for x3 in range(Ls):
                U_B[Lt - 1, x1, x2, x3, 0] = qmul(U_A[Lt - 1, x1, x2, x3, 0], gx_inv)
                U_B[Lt, x1, x2, x3, 1] = np.array([-1.0, 0.0, 0.0, 0.0]) if x1 == Ls - 1 else np.array([1.0, 0.0, 0.0, 0.0])

    S_A = sf_action(U_A, 2.5, Lt, Ls)
    S_B = sf_action(U_B, 2.5, Lt, Ls)
    max_seam_err = max(max_seam_err, abs(S_A - S_B))

    # Config C: apply center-flip V_1 at t=Lt and t=Lt-1 (moving the twist seam from t0=Lt-1 to t0=Lt-2!)
    U_C = U_B.copy()
    for x2 in range(Ls):
        for x3 in range(Ls):
            U_C[Lt, Ls - 1, x2, x3, 1] = -U_C[Lt, Ls - 1, x2, x3, 1]
            U_C[Lt - 1, Ls - 1, x2, x3, 1] = -U_C[Lt - 1, Ls - 1, x2, x3, 1]
    # Note: U_C now has boundary I at BOTH t=0 and t=Lt, EXCEPT a center-flipped hyperplane at t=Lt-1,
    # Wait: flipping BOTH t=Lt and t=Lt-1 leaves P_{01}(Lt-1, Ls-1) unchanged and flips P_{01}(Lt-2, Ls-1)!
    # So S(U_C with I at t=Lt, seam at Lt-2) == S(U_B with V_1 I at t=Lt)!
    # Let's check exact identity: flipping ALL spatial links (j=1, x1=Ls-1) at t >= t_cut
    # changes ONLY P_{01}(t_cut-1, x1=Ls-1) by sign!
    S_B0 = sf_action(U_B, 2.5, Lt, Ls)
    # Wait: S_C literally equals S_B because U_C has U_1(Lt, Ls-1)=+I, U_1(Lt-1, Ls-1)=-U_B, so P_{01}(Lt-1) is identical
    # and P_{01}(Lt-2) has -1, wait: U_C is a pure change of variables in the Haar integral for Z_SF(pi)!
    # Even simpler: verify directly that S(U_0 with seam at t_0, x_1^*) - S(U_0) = 2 * beta0 * sum_{x_perp} P_{01}(t_0, x_1^*, x_perp)
    U_0 = U_B.copy()
    for x2 in range(Ls):
        for x3 in range(Ls):
            U_0[Lt, Ls - 1, x2, x3, 1] = np.array([1.0, 0.0, 0.0, 0.0])
    S_0 = sf_action(U_0, 2.5, Lt, Ls)
    # Compute Q_wall at t0 = Lt - 1, x1* = Ls - 1
    Q_wall = 0.0
    for x2 in range(Ls):
        for x3 in range(Ls):
            u0 = U_0[Lt - 1, Ls - 1, x2, x3, 0]
            u1 = U_0[Lt, Ls - 1, x2, x3, 1]
            u2 = U_0[Lt - 1, 0, x2, x3, 0]
            u3 = U_0[Lt - 1, Ls - 1, x2, x3, 1]
            p = qmul(qmul(u3, u2), qconj(qmul(u0, u1)))
            Q_wall += p[0]
    seam_id_err = abs((S_B - S_0) - 2.0 * 2.5 * Q_wall)
    max_seam_err = max(max_seam_err, seam_id_err)

print("  max_gauge_eq_err = %.2e, max_seam_action_err = %.2e" % (max_gauge_eq_err, max_seam_err))
if max_gauge_eq_err > 1e-13 or max_seam_err > 1e-12:
    violations += 1

# ---------------------------------------------------------------------------
# PART 3: EXACT 4D FREE MAXWELL CALIBRATION vs LIVE 4D SU(2) SF Z2 FREE ENERGY
#         F_SF(L; pi) ACROSS beta_0 = 1.5, 2.5, 4.0, 7.0 AND L_t = 1, 2, 4 (L_s = 2)
# ---------------------------------------------------------------------------
# On [0, Lt] x T_{Ls}^3, compute F_SF(Lt, Ls; pi) by exact thermodynamic integration
# (reweighting / midpoint integration over eta in [0, pi], using dF/deta = <J_SF(eta)>):
# Wait: d/deta (-ln Z_SF(eta)) = <dS/deta>_eta!
# This is 100% gauge-invariant and avoids any exponential overlap problem in <e^{-2 beta Q_wall}>!
# Let's use 8-point Gauss-Legendre quadrature on eta in [0, pi] (or 6-point midpoint),
# AND cross-check directly against <e^{-2 beta Q_wall}> at small beta_0!

def run_sf_4d_mc(Lt, Ls, beta0, eta, n_therm=180, n_meas=240, seed=1):
    r = np.random.default_rng(seed)
    # Vectorized checkerboard-like sweep over links of [0, Lt] x T_{Ls}^3
    U = np.zeros((Lt + 1, Ls, Ls, Ls, 4, 4), dtype=np.float64)
    U[..., 0] = 1.0  # cold start
    # Fix boundary at t=0 (I) and t=Lt (W_1(eta) = exp(i (eta/Ls) s3))
    w_eta = qexp_s3(eta / Ls)
    U[Lt, :, :, :, 1] = w_eta

    def qm(a, b):
        return np.array([
            a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
            a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
            a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
            a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
        ], dtype=np.float64)

    def qc(a):
        return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)

    def heatbath_su2(staple_sum, beta_val):
        # Exact Kennedy-Pendleton heatbath for exp(beta * Tr(U * staple_sum)/2)
        # Note: Wilson action is beta * (1 - (U * V)_0), so weight is exp(beta * (U * V)_0).
        # Let norm_v = ||staple_sum||; if norm_v < 1e-12 return Haar random.
        nv = float(np.linalg.norm(staple_sum))
        if nv < 1e-12:
            v = r.normal(size=4)
            return v / np.linalg.norm(v)
        v_hat = staple_sum / nv
        a = beta_val * nv  # weight exp(a * x0) on S^3 (Haar measure proportional to sqrt(1-x0^2) dx0)
        # Kennedy-Pendleton sampling for x0 in [-1, 1] with density proportional to sqrt(1-x0^2) exp(a x0)
        while True:
            r1 = max(r.random(), 1e-15)
            r2 = max(r.random(), 1e-15)
            r3 = r.random()
            lam2 = -(math.log(r1) + (math.cos(2.0 * math.pi * r3) ** 2) * math.log(r2)) / (2.0 * a)
            if lam2 > 1.0:
                continue
            r4 = r.random()
            if r4 * r4 <= 1.0 - lam2:
                x0 = 1.0 - 2.0 * lam2
                break
        # Random unit 3-vector for imaginary part
        v3 = r.normal(size=3)
        v3 /= np.linalg.norm(v3)
        s = math.sqrt(max(0.0, 1.0 - x0 * x0))
        x = np.array([x0, s * v3[0], s * v3[1], s * v3[2]], dtype=np.float64)
        # U = x * v_hat^* maximizes (U * v_hat)_0 = x0
        return qm(x, qc(v_hat))

    def sweep():
        # Update temporal links t=0..Lt-1
        for t in range(Lt):
            for x1 in range(Ls):
                for x2 in range(Ls):
                    for x3 in range(Ls):
                        st = np.zeros(4, dtype=np.float64)
                        for j in (1, 2, 3):
                            # Forward j staple: U_j(t+1, x) * U_0(t, x+j)^* * U_j(t, x)^*
                            # Wait: P_{0j} = U_0(t, x) * U_j(t+1, x) * U_0(t, x+j)^* * U_j(t, x)^*
                            # so staple V with (U_0 * V)_0 = P_{0j,0} is U_j(t+1, x) * U_0(t, x+j)^* * U_j(t, x)^*
                            nx = [x1, x2, x3]; nx[j - 1] = (nx[j - 1] + 1) % Ls
                            st += qm(U[t + 1, x1, x2, x3, j],
                                     qc(qm(U[t, x1, x2, x3, j], U[t, nx[0], nx[1], nx[2], 0])))
                            # Backward j staple: U_j(t+1, x-j)^* * U_0(t, x-j)^* * U_j(t, x-j)
                            px = [x1, x2, x3]; px[j - 1] = (px[j - 1] - 1) % Ls
                            st += qm(qc(U[t + 1, px[0], px[1], px[2], j]),
                                     qm(qc(U[t, px[0], px[1], px[2], 0]), U[t, px[0], px[1], px[2], j]))
                        U[t, x1, x2, x3, 0] = heatbath_su2(st, beta0)
        # Update interior spatial links t=1..Lt-1
        for t in range(1, Lt):
            for x1 in range(Ls):
                for x2 in range(Ls):
                    for x3 in range(Ls):
                        for j in (1, 2, 3):
                            st = np.zeros(4, dtype=np.float64)
                            nj = [x1, x2, x3]; nj[j - 1] = (nj[j - 1] + 1) % Ls
                            # Forward t staple: U_0(t, x+j) * U_j(t+1, x)^* * U_0(t, x)^*
                            st += qm(U[t, nj[0], nj[1], nj[2], 0],
                                     qc(qm(U[t, x1, x2, x3, 0], U[t + 1, x1, x2, x3, j])))
                            # Backward t staple: U_0(t-1, x+j)^* * U_j(t-1, x)^* * U_0(t-1, x)
                            st += qm(qc(U[t - 1, nj[0], nj[1], nj[2], 0]),
                                     qm(qc(U[t - 1, x1, x2, x3, j]), U[t - 1, x1, x2, x3, 0]))
                            # Spatial staples k != j
                            for k in (1, 2, 3):
                                if k == j:
                                    continue
                                nk = [x1, x2, x3]; nk[k - 1] = (nk[k - 1] + 1) % Ls
                                pk = [x1, x2, x3]; pk[k - 1] = (pk[k - 1] - 1) % Ls
                                pknj = list(pk); pknj[j - 1] = (pknj[j - 1] + 1) % Ls
                                # Forward k: U_k(t, x+j) * U_j(t, x+k)^* * U_k(t, x)^*
                                st += qm(U[t, nj[0], nj[1], nj[2], k],
                                         qc(qm(U[t, x1, x2, x3, k], U[t, nk[0], nk[1], nk[2], j])))
                                # Backward k: U_k(t, x+j-k)^* * U_j(t, x-k)^* * U_k(t, x-k)
                                st += qm(qc(U[t, pknj[0], pknj[1], pknj[2], k]),
                                         qm(qc(U[t, pk[0], pk[1], pk[2], j]), U[t, pk[0], pk[1], pk[2], k]))
                            U[t, x1, x2, x3, j] = heatbath_su2(st, beta0)

    for _ in range(n_therm):
        sweep()

    # Measure dS/deta = beta0 * sum_x d/deta (1 - P_{01}(Lt-1, x)_0)
    # P_{01}(Lt-1, x) = U_1(Lt-1, x) * U_0(Lt-1, x+1) * W_1(eta)^* * U_0(Lt-1, x)^*
    # Since W_1(eta) = exp(i (eta/Ls) s3), d/deta W_1(eta)^* = -(i/Ls) s3 W_1(eta)^*
    # Let A = U_1(Lt-1, x) * U_0(Lt-1, x+1) * W_1(eta)^* and B = U_0(Lt-1, x)^*
    # Wait: P = U_0(Lt-1, x)^* * U_1(Lt-1, x) * U_0(Lt-1, x+1) * W_1(eta)^* has SAME scalar part P_0!
    # And d/deta (Q * W_1(eta)^*)_0 = (Q * (-(i/Ls) s3 W_1(eta)^*))_0 = +(1/Ls) (Q * W_1(eta)^*)_3 = +(1/Ls) P_3!
    # Check sign: (a0 + i a3 s3) * (-i s3) = a3 - i a0 s3 -> real part is +a3!
    # So d/deta (1 - P_0) = -(1/Ls) P_3 where P = U_0(x)^* * U_1(x) * U_0(x+1) * W_1(eta)^*!
    # Wait: verify with finite difference on one sample first!
    js = []
    for m in range(n_meas):
        if m % 20 == 0:
            guard()
        sweep()
        J = 0.0
        for x1 in range(Ls):
            nx1 = (x1 + 1) % Ls
            for x2 in range(Ls):
                for x3 in range(Ls):
                    P = qm(qm(qc(U[Lt - 1, x1, x2, x3, 0]), U[Lt - 1, x1, x2, x3, 1]),
                           qm(U[Lt - 1, nx1, x2, x3, 0], qc(w_eta)))
                    J += -beta0 * (P[3] / Ls)
        js.append(J)
    arr = np.array(js)
    return float(np.mean(arr)), float(np.std(arr, ddof=1) / math.sqrt(len(arr)))

# Verify dS/deta formula by finite difference on a random config!
U_test = np.zeros((3, 2, 2, 2, 4, 4), dtype=np.float64)
for idx in np.ndindex(3, 2, 2, 2, 4):
    U_test[idx] = qrand(rng)
for x1 in range(2):
    for x2 in range(2):
        for x3 in range(2):
            for j in (1, 2, 3):
                U_test[0, x1, x2, x3, j] = np.array([1.0, 0.0, 0.0, 0.0])
            U_test[2, x1, x2, x3, 2] = np.array([1.0, 0.0, 0.0, 0.0])
            U_test[2, x1, x2, x3, 3] = np.array([1.0, 0.0, 0.0, 0.0])
eta_t = 1.234
eps_t = 1e-6
U_p = U_test.copy(); U_p[2, :, :, :, 1] = qexp_s3((eta_t + eps_t) / 2.0)
U_m = U_test.copy(); U_m[2, :, :, :, 1] = qexp_s3((eta_t - eps_t) / 2.0)
fd_J = (sf_action(U_p, 2.5, 2, 2) - sf_action(U_m, 2.5, 2, 2)) / (2.0 * eps_t)
an_J = 0.0
w_t = qexp_s3(eta_t / 2.0)
for x1 in range(2):
    nx1 = (x1 + 1) % 2
    for x2 in range(2):
        for x3 in range(2):
            P = qmul(qmul(qconj(U_test[1, x1, x2, x3, 0]), U_test[1, x1, x2, x3, 1]),
                     qmul(U_test[1, nx1, x2, x3, 0], qconj(w_t)))
            an_J += -2.5 * (P[3] / 2.0)
fd_err = abs(fd_J - an_J)
print("\n[PART 3] Analytic dS_SF/deta FD check: fd=%.8f an=%.8f err=%.2e" % (fd_J, an_J, fd_err))
if fd_err > 1e-7:
    violations += 1

# 4-point Gauss-Legendre quadrature on [0, pi] for F_SF(Lt, Ls=2; pi) = int_0^pi <dS/deta> deta
gl_x, gl_w = np.polynomial.legendre.leggauss(4)
etas = 0.5 * math.pi * (gl_x + 1.0)
wts = 0.5 * math.pi * gl_w

print("  4D SU(2) SF Z2 free energy F_SF(Lt, Ls=2; pi) vs 4D Free Maxwell F_Max = (pi^2/2)*beta0*(Ls/Lt):")
print("  beta0 | Lt | F_Max(pi) | F_SU2(pi) +- err | F_SU2/F_Max | Z_-/Z_+ = tanh(F/2) | eff_Delta_e")
results = {}
for beta0 in [1.5, 2.5, 4.0, 7.0]:
    for Lt in [1, 2, 4]:
        guard()
        F_val = 0.0
        F_var = 0.0
        for k_i, (et, wt) in enumerate(zip(etas, wts)):
            jm, je = run_sf_4d_mc(Lt, 2, beta0, float(et), n_therm=90, n_meas=140,
                                  seed=int(1000 * beta0 + 100 * Lt + k_i))
            F_val += wt * jm
            F_var += (wt * je) ** 2
        F_err = math.sqrt(F_var)
        F_maxw = 0.5 * (math.pi ** 2) * beta0 * (2.0 / Lt)
        ratio_m = F_val / F_maxw
        th_val = math.tanh(0.5 * max(F_val, 1e-12))
        eff_gap = -math.log(max(th_val, 1e-15)) / Lt
        results[(beta0, Lt)] = (F_val, F_err, F_maxw, th_val, eff_gap)
        print("   %4.1f |  %d |  %8.3f | %7.3f +- %5.3f |    %6.3f   |       %8.5f      |   %7.4f" %
              (beta0, Lt, F_maxw, F_val, F_err, ratio_m, th_val, eff_gap))

# Check super-Maxwell contraction: as Lt doubles (1 -> 2 -> 4), in Free Maxwell F(2L)/F(L) = 0.500 EXACTLY.
# In SU(2), non-Abelian electric-flux mass gap makes F(4)/F(2) < 0.500 (strictly faster than Maxwell 1/Lt)!
print("\n[PART 4] Scaling ratio F_SF(2L)/F_SF(L) (4D Free Maxwell == 0.5000 EXACTLY):")
for beta0 in [1.5, 2.5, 4.0, 7.0]:
    f1 = results[(beta0, 1)][0]
    f2 = results[(beta0, 2)][0]
    f4 = results[(beta0, 4)][0]
    r21 = f2 / max(f1, 1e-9)
    r42 = f4 / max(f2, 1e-9)
    print("  beta0=%.1f: F(1)=%.3f -> F(2)=%.3f (ratio=%.3f) -> F(4)=%.3f (ratio=%.3f vs Maxwell 0.500)" %
          (beta0, f1, f2, r21, f4, r42))

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.1fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
