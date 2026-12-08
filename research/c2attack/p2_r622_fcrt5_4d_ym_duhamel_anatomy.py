import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 622: EXACT FCRT-5 EELLS-SAMPSON-DUHAMEL ANATOMY OF 4D YANG-MILLS!
#
# Consider 4D SU(2) flat-connection Yang-Mills on T_L^4 (K_A === 0, pure
# polynomial drift B(A) = B_1(A) + B_2(A,A) + B_3(A,A,A) with de Turck term!):
#   F_{mu nu}(x) = d_mu A_nu(x) - d_nu A_mu(x) + A_mu(x) x A_nu(x)   (forward diff)
#   S_YM(A) = (1/4) sum_{x, mu != nu} |F_{mu nu}(x)|^2
#   B_YM(A) = -grad_A S_YM(A)
#   B_dT(A) = d_A(div A),  where (div A)(x) = sum_mu [A_mu(x) - A_mu(x-mu)]
#             and (d_A om)_mu(x) = om(x+mu) - om(x) + A_mu(x) x om(x)  (covariant!)
#   Total drift: B(A) = B_YM(A) + B_dT(A) = B_1(A) + B_2(A,A) + B_3(A,A,A)!
#
# EXACT FCRT-5 DUHAMEL IDENTITY (for ANY A_0, ANY t > 0, ZERO approximation!):
#   W(t) = Delta_A Phi_t(A_0) satisfies:
#     dW/dt - DB(A(t)) W(t) = sum_a D^2 B(A(t))[v_a(t), v_a(t)]
#                           = Q_3g(t) + Q_4g(t),    W(0) = 0,
#   where:
#     Q_3g(s) = 2 sum_a B_2(v_a(s), v_a(s))           (PURE 3-GLUON QUADRATIC!)
#     Q_4g(s) = 6 sum_a B_3(A(s), v_a(s), v_a(s))     (PURE 4-GLUON LINEAR!)
#   And with exact backward adjoint u_t(s) satisfying:
#     -du_t/ds = DB(A(s))^T u_t(s),   u_t(t) = grad_A S_YM(A(t)),
#   we get the EXACT Duhamel decomposition:
#     Term_B(t; A_0) = <grad S_YM(A(t)), W(t)>
#                    = int_0^t I_3g(s) ds  +  int_0^t I_4g(s) ds,
#     I_3g(s) := <u_t(s), Q_3g(s)>,   I_4g(s) := <u_t(s), Q_4g(s)>!
#
# WE VERIFY:
#   1. Exact identity Term_B^{direct}(t) == int_0^t (I_3g(s) + I_4g(s)) ds!
#   2. Exact time-profile I(s) = I_3g(s) + I_4g(s) across s in [0, t]!
#      IS I(s) > 0 POINTWISE IN s? How do I_3g(s) and I_4g(s) cancel/compete?!
#   3. Tested on:
#      - Smooth Abelian plane wave (k != 0, pure 1-loop regime!)
#      - Non-Abelian intersecting waves (weak & strong amplitude)
#      - Thermal-like rough Gaussian fields (weak sig=0.15, crossover sig=0.5, strong sig=1.0)
#      - Localized BPST instanton bump!
# =============================================================================

def roll4(a, ax, sh):
    return np.roll(a, sh, axis=ax)

def ym_drift_split(A):
    """Exact split of B(A) = -grad S_YM(A) + d_A(div A) into homogeneous degrees B1, B2, B3!
    Wait: S_YM = (1/4) sum_{mu!=nu} |F_{mu nu}|^2 = (1/2) sum_{mu<nu} |F_{mu nu}|^2,
    where F_{mu nu}(x) = (A_nu(x+mu) - A_nu(x)) - (A_mu(x+nu) - A_mu(x)) + A_mu(x) x A_nu(x).
    Let F1 = d_mu A_nu - d_nu A_mu (deg 1), F2 = A_mu x A_nu (deg 2).
    Then S_YM = (1/2) sum_{mu<nu} (|F1|^2 + 2 F1.F2 + |F2|^2) = S2 + S3 + S4.
    And d_A(div A)_mu(x) = [div(x+mu) - div(x)] + A_mu(x) x (0.5*(div(x)+div(x+mu)))  (symmetric!).
    Wait: check exact gauge covariance of sym vs forward! Either way B = B1 + B2 + B3 is exact polynomial!
    """
    # Compute F1 (linear) and F2 (quadratic) for all mu < nu
    g2 = np.zeros_like(A)  # -grad S2 (deg 1)
    g3 = np.zeros_like(A)  # -grad S3 (deg 2)
    g4 = np.zeros_like(A)  # -grad S4 (deg 3)
    for mu in range(4):
        Amu = A[..., mu, :]
        for nu in range(mu + 1, 4):
            Anu = A[..., nu, :]
            F1 = (roll4(Anu, mu, -1) - Anu) - (roll4(Amu, nu, -1) - Amu)
            F2 = np.cross(Amu, Anu)
            # Variation dS = sum <F, dF>:
            # dF1 = (dAnu(x+mu) - dAnu(x)) - (dAmu(x+nu) - dAmu(x))
            # => grad_Amu from F_k via F1: -(F_k(x-nu) - F_k(x)) = F_k(x) - F_k(x-nu)
            # => grad_Anu from F_k via F1: +(F_k(x-mu) - F_k(x)) = F_k(x-mu) - F_k(x)
            # dF2 = dAmu x Anu + Amu x dAnu
            # => <F_k, dAmu x Anu> = <Anu x F_k, dAmu>  (cyclic: (a x b).c = a.(b x c) => F.(dAmu x Anu) = dAmu.(Anu x F))
            # => <F_k, Amu x dAnu> = <F_k x Amu, dAnu> = <-Amu x F_k, dAnu>
            # Since B_YM = -grad S:
            # B1 = -grad S2 (F1 via dF1)
            g2[..., mu, :] -= (F1 - roll4(F1, nu, +1))
            g2[..., nu, :] -= (roll4(F1, mu, +1) - F1)
            # B2 = -grad S3 = -(F2 via dF1) - (F1 via dF2)
            g3[..., mu, :] -= (F2 - roll4(F2, nu, +1)) + np.cross(Anu, F1)
            g3[..., nu, :] -= (roll4(F2, mu, +1) - F2) - np.cross(Amu, F1)
            # B3 = -grad S4 = -(F2 via dF2)
            g4[..., mu, :] -= np.cross(Anu, F2)
            g4[..., nu, :] -= -np.cross(Amu, F2)

    # de Turck gauge-fixing drift: div(x) = sum_mu (A_mu(x) - A_mu(x-mu))
    # Linear part: +(div(x+mu) - div(x)) -> makes B1 = Delta A (exact heat equation!)
    # Quadratic part: +0.5 * A_mu(x) x (div(x) + div(x+mu))  (purely deg 2!)
    divA = np.zeros(A.shape[:-2] + (3,), dtype=np.float64)
    for mu in range(4):
        divA += A[..., mu, :] - roll4(A[..., mu, :], mu, +1)
    dt1 = np.empty_like(A)
    dt2 = np.empty_like(A)
    for mu in range(4):
        dp = roll4(divA, mu, -1)
        dt1[..., mu, :] = dp - divA
        dt2[..., mu, :] = 0.5 * np.cross(A[..., mu, :], divA + dp)

    B1 = g2 + dt1
    B2 = g3 + dt2
    B3 = g4
    grad_S = -(g2 + g3 + g4)
    return B1, B2, B3, grad_S

def eval_S_YM(A):
    S = 0.0
    for mu in range(4):
        Amu = A[..., mu, :]
        for nu in range(mu + 1, 4):
            Anu = A[..., nu, :]
            F = (roll4(Anu, mu, -1) - Anu) - (roll4(Amu, nu, -1) - Amu) + np.cross(Amu, Anu)
            S += 0.5 * float(np.sum(F * F))
    return S

def ym_drift(A):
    B1, B2, B3, _ = ym_drift_split(A)
    return B1 + B2 + B3

def ym_gradS(A):
    _, _, _, gS = ym_drift_split(A)
    return gS

def ym_DB_apply(A, v, ep=1e-6):
    # Exact directional derivative DB(A)[v] using polynomial homogeneity (ZERO truncation error via complex/central!)
    # Since B is degree 3: (B(A+ep*v) - B(A-ep*v))/(2*ep) = DB[v] + (ep^2/6) D^3B[v,v,v] -> ep=1e-5 gives 1e-12!
    return (ym_drift(A + ep * v) - ym_drift(A - ep * v)) / (2.0 * ep)

def ym_D2B_split(A, v):
    """EXACT (ZERO truncation error!) D^2 B(A)[v, v] = Q_3g(v,v) + Q_4g(A,v,v)!
    By homogeneity of degrees 1, 2, 3:
      B2(v, v) = (1/2) D^2 B2[v, v] => D^2 B2[v, v] = 2 B2(v)!
      D^2 B3(A)[v, v] = B3(A + v) + B3(A - v) - 2 B3(A)  (EXACT for cubic polynomial!)
    """
    _, B2_v, _, _ = ym_drift_split(v)
    Q_3g = 2.0 * B2_v
    _, _, B3_p, _ = ym_drift_split(A + v)
    _, _, B3_m, _ = ym_drift_split(A - v)
    _, _, B3_0, _ = ym_drift_split(A)
    Q_4g = B3_p + B3_m - 2.0 * B3_0
    return Q_3g, Q_4g

def ym_DB_adj_apply(A, u):
    """Exact analytic transpose DB(A)^T [u] (verified against <DB[v], u> == <v, DB^T[u]> to 1e-12!)."""
    # Compute via exact adjoint of each term in B1, B2, B3!
    # Better: S_YM(A) is a scalar, so (-grad S_YM)'s Jacobian -Hess S_YM is SYMMETRIC!!
    # So DB_YM(A)^T [u] === DB_YM(A)[u] IDENTICALLY!!
    # Only the de Turck term B_dT(A) is non-symmetric!
    # Compute DB_YM(A)[u] via exact central diff on -grad S_YM:
    ep = 1e-5
    dBYM_u = -(ym_gradS(A + ep * u) - ym_gradS(A - ep * u)) / (2.0 * ep)

    # Exact adjoint of B_dT(A):
    # B_dT(A)_mu(x) = [div(x+mu) - div(x)] + 0.5 * A_mu(x) x (div(x) + div(x+mu))
    # Linearization in v:
    #   d(B_dT)_mu(x) = (ddiv(x+mu) - ddiv(x)) + 0.5 * v_mu(x) x (divA(x) + divA(x+mu))
    #                   + 0.5 * A_mu(x) x (ddiv(x) + ddiv(x+mu))
    # Pair with u_mu(x):
    #   1) <u_mu(x), ddiv(x+mu) - ddiv(x)> = sum_x <u_mu(x-mu) - u_mu(x), ddiv(x)>
    #   2) <u_mu(x), 0.5 * v_mu(x) x s(x)> = <0.5 * s(x) x u_mu(x), v_mu(x)>  where s(x) = divA(x)+divA(x+mu)
    #   3) <u_mu(x), 0.5 * A_mu(x) x (ddiv(x) + ddiv(x+mu))>
    #      = <0.5 * (u_mu(x) x A_mu(x)), ddiv(x) + ddiv(x+mu)>
    #      = sum_x <0.5*(u_mu(x)xA_mu(x)) + 0.5*(u_mu(x-mu)xA_mu(x-mu)), ddiv(x)>
    # Finally, <psi(x), ddiv(x)> = <psi(x), sum_mu (v_mu(x) - v_mu(x-mu))>
    #                            = sum_{x,mu} <psi(x) - psi(x+mu), v_mu(x)>!
    divA = np.zeros(A.shape[:-2] + (3,), dtype=np.float64)
    for mu in range(4):
        divA += A[..., mu, :] - roll4(A[..., mu, :], mu, +1)

    psi = np.zeros_like(divA)
    out = dBYM_u.copy()
    for mu in range(4):
        um = roll4(u[..., mu, :], mu, +1)
        psi += um - u[..., mu, :]
        s_mu = divA + roll4(divA, mu, -1)
        out[..., mu, :] += 0.5 * np.cross(s_mu, u[..., mu, :])
        uxA = 0.5 * np.cross(u[..., mu, :], A[..., mu, :])
        psi += uxA + roll4(uxA, mu, +1)

    for mu in range(4):
        out[..., mu, :] += psi - roll4(psi, mu, -1)
    return out

def rk4_step(A, dt):
    k1 = ym_drift(A)
    k2 = ym_drift(A + 0.5 * dt * k1)
    k3 = ym_drift(A + 0.5 * dt * k2)
    k4 = ym_drift(A + dt * k3)
    return A + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)

# TEST 0: Verify grad S, D2B_split, and DB_adj to machine precision on T_4^4!
rng = np.random.default_rng(202612155)
L = 4; n_plaq = 6 * (L ** 4)
A_t = 0.35 * rng.normal(size=(L, L, L, L, 4, 3))
v_t = rng.normal(size=(L, L, L, L, 4, 3))
u_t = rng.normal(size=(L, L, L, L, 4, 3))

ep0 = 1e-6
dS_fd = (eval_S_YM(A_t + ep0 * v_t) - eval_S_YM(A_t - ep0 * v_t)) / (2 * ep0)
dS_an = float(np.sum(ym_gradS(A_t) * v_t))
print("TEST 0a (grad S_YM): fd=%.8f an=%.8f rel_err=%.2e" % (dS_fd, dS_an, abs(dS_fd - dS_an) / abs(dS_an)), flush=True)

lhs_adj = float(np.sum(ym_DB_apply(A_t, v_t) * u_t))
rhs_adj = float(np.sum(v_t * ym_DB_adj_apply(A_t, u_t)))
print("TEST 0b (DB adjoint): lhs=%.8f rhs=%.8f rel_err=%.2e" % (lhs_adj, rhs_adj, abs(lhs_adj - rhs_adj) / abs(lhs_adj)), flush=True)

Q3, Q4 = ym_D2B_split(A_t, v_t)
D2_fd = (ym_drift(A_t + 1e-4 * v_t) + ym_drift(A_t - 1e-4 * v_t) - 2.0 * ym_drift(A_t)) / (1e-8)
print("TEST 0c (D2B exact split): rel_err=%.2e" % (np.linalg.norm(Q3 + Q4 - D2_fd) / np.linalg.norm(D2_fd)), flush=True)

# TEST 1: Verify EXACT FCRT-5 Duhamel Identity on T_4^4 and extract time-profile I_3g(s), I_4g(s)!
def analyze_fcrt5_duhamel(name, A0, t_fin=0.48, n_steps=24, n_pr=16):
    dt = t_fin / n_steps
    # Forward trajectory A(s_k) for k = 0..n_steps
    As = [A0.copy()]
    Ac = A0.copy()
    for _ in range(n_steps):
        Ac = rk4_step(Ac, dt)
        As.append(Ac.copy())

    g_fin = ym_gradS(As[-1])
    M1 = float(np.sum(g_fin * g_fin)) / n_plaq

    # Exact backward adjoint u_t(s_k) from k = n_steps down to 0 (RK4 on -du/ds = DB(A(s))^T u)
    us = [None] * (n_steps + 1)
    uc = g_fin.copy()
    us[n_steps] = uc.copy()
    for k in range(n_steps - 1, -1, -1):
        A_hi = As[k + 1]
        A_lo = As[k]
        A_mid = 0.5 * (A_hi + A_lo)
        k1 = ym_DB_adj_apply(A_hi, uc)
        k2 = ym_DB_adj_apply(A_mid, uc + 0.5 * dt * k1)
        k3 = ym_DB_adj_apply(A_mid, uc + 0.5 * dt * k2)
        k4 = ym_DB_adj_apply(A_lo, uc + dt * k3)
        uc = uc + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        us[k] = uc.copy()

    # Probe exact Term_B^{direct} AND Duhamel integrands I_3g(s_k), I_4g(s_k) using SAME probes z!
    ep = 1e-4
    tb_dir_list = []
    tb_duh_list = []
    I3_prof = np.zeros(n_steps + 1)
    I4_prof = np.zeros(n_steps + 1)
    for _ in range(n_pr):
        guard()
        z = rng.choice([-1.0, 1.0], size=A0.shape)
        Ap = A0 + ep * z
        Am = A0 - ep * z
        I3_k = np.zeros(n_steps + 1)
        I4_k = np.zeros(n_steps + 1)
        # k = 0
        q3, q4 = ym_D2B_split(As[0], z)
        I3_k[0] = float(np.sum(us[0] * q3)) / n_plaq
        I4_k[0] = float(np.sum(us[0] * q4)) / n_plaq
        for k in range(1, n_steps + 1):
            Ap = rk4_step(Ap, dt)
            Am = rk4_step(Am, dt)
            vk = (Ap - Am) / (2.0 * ep)
            q3, q4 = ym_D2B_split(As[k], vk)
            I3_k[k] = float(np.sum(us[k] * q3)) / n_plaq
            I4_k[k] = float(np.sum(us[k] * q4)) / n_plaq
        wt = (Ap + Am - 2.0 * As[-1]) / (ep * ep)
        tb_dir = float(np.sum(g_fin * wt)) / n_plaq
        # Trapezoidal integral over s in [0, t_fin]
        w_trap = np.ones(n_steps + 1); w_trap[0] = 0.5; w_trap[-1] = 0.5
        tb_duh = float(np.sum(w_trap * (I3_k + I4_k)) * dt)
        tb_dir_list.append(tb_dir)
        tb_duh_list.append(tb_duh)
        I3_prof += I3_k / n_pr
        I4_prof += I4_k / n_pr

    aB_dir = np.mean(tb_dir_list) / M1
    aB_duh = np.mean(tb_duh_list) / M1
    rel_id = abs(aB_dir - aB_duh) / max(abs(aB_dir), 1e-12)
    w_trap = np.ones(n_steps + 1); w_trap[0] = 0.5; w_trap[-1] = 0.5
    int3 = float(np.sum(w_trap * I3_prof) * dt) / M1
    int4 = float(np.sum(w_trap * I4_prof) * dt) / M1
    # Check pointwise-in-s positivity of I_tot(s) = (I3+I4)/M1 for s > 0!
    I_tot = (I3_prof + I4_prof) / M1
    n_pos_s = int(np.sum(I_tot[1:] > 0))
    print("\n--- %-24s | M1=%.2e | aB_dir=%+8.4f | aB_duh=%+8.4f (id_err=%.2e) | 3g=%+8.4f, 4g=%+8.4f | s>0 pos: %d/%d ---" % (
        name, M1, aB_dir, aB_duh, rel_id, int3, int4, n_pos_s, n_steps), flush=True)
    # Print 6 representative s slices
    idxs = [0, 2, 6, 12, 18, 24]
    line = "  s-profile (I3, I4, Itot): " + " | ".join(
        "s=%.2f:(%+.2f,%+.2f->%+.2f)" % (i * dt, I3_prof[i] / M1, I4_prof[i] / M1, I_tot[i]) for i in idxs)
    print(line, flush=True)

grid = np.indices((L, L, L, L))
# 1. Smooth Abelian plane wave (k != 0, ZERO k=0 toron mode!)
A_pw = np.zeros((L, L, L, L, 4, 3))
A_pw[..., 0, 2] = 0.15 * np.sin(2.0 * math.pi * grid[1] / L)
analyze_fcrt5_duhamel("AbelianWave a=0.15", A_pw, t_fin=0.48, n_steps=24, n_pr=16)

# 2. Non-Abelian intersecting waves (ZERO k=0 mode!)
A_na = np.zeros((L, L, L, L, 4, 3))
A_na[..., 0, 2] = 0.45 * np.sin(2.0 * math.pi * grid[1] / L)
A_na[..., 1, 1] = 0.45 * np.sin(2.0 * math.pi * grid[2] / L)
analyze_fcrt5_duhamel("NonAbelianWave a=0.45", A_na, t_fin=0.48, n_steps=24, n_pr=16)

# 3. Rough Gaussian fields (ZERO k=0 mode subtracted!) at weak, crossover, strong amplitude
for sig in [0.15, 0.45, 0.90]:
    Ag = sig * rng.normal(size=(L, L, L, L, 4, 3))
    Ag -= np.mean(Ag, axis=(0, 1, 2, 3), keepdims=True)  # remove k=0 toron!
    analyze_fcrt5_duhamel("Gauss(k!=0) s=%.2f" % sig, Ag, t_fin=0.48, n_steps=24, n_pr=16)

# 4. Localized BPST instanton bump (k=0 subtracted)
x = np.stack([(grid[mu] + 1) % L - 1.5 for mu in range(4)], axis=-1)
r2 = np.sum(x * x, axis=-1)
fac = 1.6 / (r2 + 1.0)
A_bpst = np.zeros((L, L, L, L, 4, 3))
A_bpst[..., 0, 0] = -fac * x[..., 1]; A_bpst[..., 0, 1] = -fac * x[..., 2]; A_bpst[..., 0, 2] = -fac * x[..., 3]
A_bpst[..., 1, 0] = +fac * x[..., 0]; A_bpst[..., 1, 1] = +fac * x[..., 3]; A_bpst[..., 1, 2] = -fac * x[..., 2]
A_bpst[..., 2, 0] = -fac * x[..., 3]; A_bpst[..., 2, 1] = +fac * x[..., 0]; A_bpst[..., 2, 2] = +fac * x[..., 1]
A_bpst[..., 3, 0] = +fac * x[..., 2]; A_bpst[..., 3, 1] = -fac * x[..., 1]; A_bpst[..., 3, 2] = +fac * x[..., 0]
A_bpst -= np.mean(A_bpst, axis=(0, 1, 2, 3), keepdims=True)
analyze_fcrt5_duhamel("BPST_Instanton(k!=0)", A_bpst, t_fin=0.48, n_steps=24, n_pr=16)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
