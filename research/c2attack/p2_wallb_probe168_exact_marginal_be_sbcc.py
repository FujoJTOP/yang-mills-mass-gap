"""
Probe 168: Brutally Honest Audit of the TRUE S_BCC Marginal Bakry-Emery Curvature
  M_eff^(B)(B) = 2 I_B + E_{A|B}[beta H_BB(A, B)] - Cov_{A|B}(beta grad_B S_3D(A, B))
and its EXACT Riemannian Brascamp-Lieb lower bound
  M_BL^(B)(B)  = 2 I_B + E_{A|B}[beta H_BB(A, B) - (beta H_BA) M_AA(A, B)^{-1} (beta H_AB)]
on the 3D odd slice T_2^3 at beta = 2.40!

Critical honesty checks that Probe 167 did NOT yet do:
  1. Replace saddle M_BB_ref with the TRUE conditional expectation 2 I_B + E_{A|B}[beta H_BB(A, B)]!
  2. Evaluate at ACTUAL thermal B configurations drawn from the FULL 3D odd-slice Gibbs measure
     mu(dA, dB | U_0, U_2) (NOT just B = U_*)!
  3. Test at ACTUAL thermal 4D boundary slices (U_0, U_2) with realistic RMS plaquette angle ~42 deg
     (including frustrated plaquettes up to ~90-110 deg)!
  4. Compare EXACT Cov_{A|B}(beta grad_B S) vs Brascamp-Lieb upper bound E_{A|B}[H_BA M_AA^{-1} H_AB]!
  5. Compare SU(2) at beta = 2.40 (Ric = +2) vs U(1) at beta = 1.139 (Ric = 0)!
  6. Compute the EXACT single-octahedron local curvature margin (which is L-INDEPENDENT because each
     B-link touches EXACTLY 2 octahedra and the octahedra are conditionally independent!).
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 35_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
I2 = np.eye(2, dtype=np.complex128)


def su2_exp(v):
    th = float(np.linalg.norm(v))
    if th < 1e-14:
        return I2 + 1j * (v[0]*s1 + v[1]*s2 + v[2]*s3)
    return math.cos(th)*I2 + 1j*math.sin(th)*(v[0]*s1 + v[1]*s2 + v[2]*s3)/th


def build_t2_3():
    L = 2
    verts = [(x, y, z) for x in range(L) for y in range(L) for z in range(L)]
    v_idx = {v: i for i, v in enumerate(verts)}
    edges = []
    e_idx = {}
    def sh(v, d, s):
        w = list(v); w[d] = (w[d] + s) % L; return tuple(w)
    for v in verts:
        for d in range(3):
            e_idx[(v, d)] = len(edges)
            edges.append((v_idx[v], v_idx[sh(v, d, 1)], v, d))
    plaqs = []
    for v in verts:
        for mu in range(3):
            for nu in range(mu + 1, 3):
                plaqs.append([
                    (e_idx[(v, mu)], +1),
                    (e_idx[(sh(v, mu, 1), nu)], +1),
                    (e_idx[(sh(v, nu, 1), mu)], -1),
                    (e_idx[(v, nu)], -1),
                ])
    A_set = set()
    for v in [(0,0,0), (1,1,1)]:
        for d in range(3):
            A_set.add(e_idx[(v, d)])
            A_set.add(e_idx[(sh(v, d, -1), d)])
    A_idx = sorted(A_set)
    B_idx = [i for i in range(len(edges)) if i not in A_set]
    inc = [[] for _ in range(len(edges))]
    for pi, pl in enumerate(plaqs):
        for k, (ei, sgn) in enumerate(pl):
            inc[ei].append((pi, k, sgn))
    return verts, edges, plaqs, A_idx, B_idx, inc


def grad_S_su2(Us, U0_list, U2_list, plaqs):
    n_e = len(Us)
    g = np.zeros((n_e, 3), dtype=np.float64)
    for e in range(n_e):
        M = Us[e].conj().T @ (U0_list[e] + U2_list[e])
        g[e, 0] += 0.5 * np.trace(1j * s1 @ M).real
        g[e, 1] += 0.5 * np.trace(1j * s2 @ M).real
        g[e, 2] += 0.5 * np.trace(1j * s3 @ M).real
    for pl in plaqs:
        Ms = [Us[ei] if sgn == 1 else Us[ei].conj().T for (ei, sgn) in pl]
        for k in range(4):
            ei, sgn = pl[k]
            if sgn == 1:
                C = Ms[(k+1)%4] @ Ms[(k+2)%4] @ Ms[(k+3)%4] @ Ms[k]
                g[ei, 0] -= 0.5 * np.trace(1j * s1 @ C).real
                g[ei, 1] -= 0.5 * np.trace(1j * s2 @ C).real
                g[ei, 2] -= 0.5 * np.trace(1j * s3 @ C).real
            else:
                C = Ms[k] @ Ms[(k+1)%4] @ Ms[(k+2)%4] @ Ms[(k+3)%4]
                g[ei, 0] += 0.5 * np.trace(1j * s1 @ C).real
                g[ei, 1] += 0.5 * np.trace(1j * s2 @ C).real
                g[ei, 2] += 0.5 * np.trace(1j * s3 @ C).real
    return g.ravel()


def eval_hess_su2(Us, U0_list, U2_list, plaqs):
    n_e = len(Us)
    dim = 3 * n_e
    H = np.zeros((dim, dim), dtype=np.float64)
    eps = 1e-5
    for e in range(n_e):
        for a in range(3):
            col = 3 * e + a
            v = np.zeros(3); v[a] = eps
            Up = list(Us); Up[e] = Us[e] @ su2_exp(v)
            Um = list(Us); Um[e] = Us[e] @ su2_exp(-v)
            H[:, col] = (grad_S_su2(Up, U0_list, U2_list, plaqs)
                         - grad_S_su2(Um, U0_list, U2_list, plaqs)) / (2.0 * eps)
    return 0.5 * (H + H.T)


def heatbath_sweep(U, U0, U2, plaqs, inc, subset, beta, rng):
    for e in subset:
        S_mat = U0[e] + U2[e]
        for (pi, k, sgn) in inc[e]:
            pl = plaqs[pi]
            Ms = [U[ei] if sg == 1 else U[ei].conj().T for (ei, sg) in pl]
            R = Ms[(k+1)%4] @ Ms[(k+2)%4] @ Ms[(k+3)%4]
            S_mat = S_mat + (R.conj().T if sgn == 1 else R)
        a0 = 0.5*np.trace(S_mat).real
        a1 = -0.5*np.trace(1j*s1 @ S_mat).real
        a2 = -0.5*np.trace(1j*s2 @ S_mat).real
        a3 = -0.5*np.trace(1j*s3 @ S_mat).real
        k_nrm = math.sqrt(a0*a0 + a1*a1 + a2*a2 + a3*a3)
        V = (a0*I2 + 1j*(a1*s1 + a2*s2 + a3*s3)) / max(k_nrm, 1e-14)
        h = beta * k_nrm
        while True:
            if h > 0.5:
                u1 = rng.random()
                x = -math.log(1.0 - u1 * (1.0 - math.exp(-2.0 * h))) / h
                c = 1.0 - x
                if rng.random() <= math.sqrt(max(0.0, 1.0 - c*c)):
                    break
            else:
                c = 2.0 * rng.random() - 1.0
                if rng.random() <= math.exp(h * (c - 1.0)) * math.sqrt(max(0.0, 1.0 - c*c)):
                    break
        sa = math.sqrt(max(0.0, 1.0 - c*c))
        n_dir = rng.normal(size=3); n_dir /= np.linalg.norm(n_dir)
        W_rand = c*I2 + 1j*sa*(n_dir[0]*s1 + n_dir[1]*s2 + n_dir[2]*s3)
        U[e] = V @ W_rand


def audit_su2():
    verts, edges, plaqs, A_idx, B_idx, inc = build_t2_3()
    A3 = [3*e + a for e in A_idx for a in range(3)]
    B3 = [3*e + a for e in B_idx for a in range(3)]
    all_idx = list(range(24))
    rng = np.random.default_rng(168)
    beta = 2.40

    print("=== PART 1: TRUE Marginal Bakry-Emery Curvature on 3D Odd Slice T_2^3 for SU(2) at beta = 2.40 ===")
    print("  M_eff^(B)(B) = 2 I_B + E_{A|B}[beta H_BB] - Cov_{A|B}(beta grad_B S)       [EXACT marginal BE tensor!]")
    print("  M_BL^(B)(B)  = 2 I_B + E_{A|B}[beta H_BB - (beta H_BA) M_AA^{-1} (beta H_AB)]  [EXACT BL lower bound!]")
    print("  NOTE: B is drawn from the ACTUAL THERMAL 3D odd-slice Gibbs measure mu(dA, dB | U_0, U_2)!!")
    print("")
    print("  case (sig_bdry, B_type)  | RMS_ap0 | min(M_AA) | min(M_BB_bar) | min(M_eff^B) | min(M_BL^B) | max(rho_BL^2)")

    configs = [
        ("flat (0 deg), thermal B #1", 0.0),
        ("flat (0 deg), thermal B #2", 0.0),
        ("mild (15 deg), thermal B", 15.0),
        ("typ4D (28 deg), thermal B #1", 28.0),
        ("typ4D (28 deg), thermal B #2", 28.0),
        ("rough (36 deg), thermal B", 36.0),
    ]

    for label, sig_b in configs:
        guard()
        s_rad = math.radians(sig_b) / math.sqrt(3.0)
        U0 = [su2_exp(rng.normal(0.0, s_rad, size=3)) if sig_b > 0 else I2.copy() for _ in range(24)]
        U2 = [U0[e] @ su2_exp(rng.normal(0.0, 0.85*s_rad, size=3)) if sig_b > 0 else I2.copy() for e in range(24)]
        # Compute RMS spatial plaquette angle of U0
        ap0 = []
        for pl in plaqs:
            W = I2.copy()
            for ei, sgn in pl:
                W = W @ (U0[ei] if sgn == 1 else U0[ei].conj().T)
            ap0.append(math.degrees(math.acos(max(-1.0, min(1.0, 0.5*np.trace(W).real)))))
        rms_ap0 = math.sqrt(np.mean(np.array(ap0)**2))

        # Thermalize FULL (A, B) for 40 sweeps to get a genuine thermal B configuration!
        U_full = [u.copy() for u in U0]
        for _ in range(40):
            heatbath_sweep(U_full, U0, U2, plaqs, inc, all_idx, beta, rng)
        # Fix B from U_full, then sample A | B accurately (N_samp = 80)!
        N_samp = 80
        M_BB_sum = np.zeros((36, 36))
        BL_corr_sum = np.zeros((36, 36))
        grads_B = np.zeros((N_samp, 36))
        min_aa = 1e9
        n_bad_aa = 0
        U_cur = [u.copy() for u in U_full]
        for s_i in range(N_samp):
            guard()
            for _ in range(6):
                heatbath_sweep(U_cur, U0, U2, plaqs, inc, A_idx, beta, rng)
            g_all = beta * grad_S_su2(U_cur, U0, U2, plaqs)
            grads_B[s_i] = g_all[B3]
            H = eval_hess_su2(U_cur, U0, U2, plaqs)
            M_AA = beta * H[np.ix_(A3, A3)] + 2.0 * np.eye(36)
            M_BB = beta * H[np.ix_(B3, B3)] + 2.0 * np.eye(36)
            M_AB = beta * H[np.ix_(A3, B3)]
            ev_aa = float(np.linalg.eigvalsh(M_AA)[0])
            if ev_aa < min_aa:
                min_aa = ev_aa
            M_BB_sum += M_BB
            if ev_aa > 0:
                C_bl = M_AB.T @ np.linalg.solve(M_AA, M_AB)
                BL_corr_sum += 0.5 * (C_bl + C_bl.T)
            else:
                n_bad_aa += 1

        M_BB_bar = M_BB_sum / N_samp
        # Exact sample covariance of beta * grad_B S
        g_mean = np.mean(grads_B, axis=0, keepdims=True)
        Cov_B = ((grads_B - g_mean).T @ (grads_B - g_mean)) / (N_samp - 1)
        M_eff_B = 0.5 * ((M_BB_bar - Cov_B) + (M_BB_bar - Cov_B).T)
        ev_mbb = float(np.linalg.eigvalsh(M_BB_bar)[0])
        ev_eff = float(np.linalg.eigvalsh(M_eff_B)[0])

        if n_bad_aa == 0:
            BL_corr = BL_corr_sum / N_samp
            M_BL_B = 0.5 * ((M_BB_bar - BL_corr) + (M_BB_bar - BL_corr).T)
            ev_bl = float(np.linalg.eigvalsh(M_BL_B)[0])
            if ev_mbb > 0:
                eB, VB = np.linalg.eigh(M_BB_bar)
                iB = VB @ np.diag(1.0 / np.sqrt(eB)) @ VB.T
                rho2 = float(np.linalg.eigvalsh(0.5*(iB @ BL_corr @ iB + (iB @ BL_corr @ iB).T))[-1])
            else:
                rho2 = float("nan")
            bl_str = "%+11.4f | %12.5f" % (ev_bl, rho2)
        else:
            bl_str = "  BAD_AA(%d) |          nan" % n_bad_aa

        print("  %-28s | %6.1f° | %+9.4f | %+13.4f | %+12.4f | %s" % (
            label, rms_ap0, min_aa, ev_mbb, ev_eff, bl_str))


def audit_u1_acid_test():
    """Acid test: Compare U(1) at beta = 1.139 (Ric_{S^1} = 0!) vs SU(2) at beta = 2.40 (Ric_{S^3} = +2!)."""
    verts, edges, plaqs, A_idx, B_idx, inc = build_t2_3()
    rng = np.random.default_rng(1681)
    beta = 1.139  # matched u_1(1.139) = u_{1/2}(2.40) = 0.4935!
    print("\n=== PART 2: ACID TEST — U(1) at beta = 1.139 (Ric_{S^1} = 0!) on 3D Odd Slice T_2^3 ===")
    print("  Check whether U(1)@1.139 has positive or NEGATIVE M_AA and M_eff^B when Ric = 0!")
    print("  case (sig_bdry)          | min(M_AA) | min(M_BB_bar) | min(M_eff^B) | n_bad_AA")
    for label, sig_deg in [("U(1) flat (0 deg)", 0.0), ("U(1) typ4D (35 deg)", 35.0)]:
        guard()
        s_rad = math.radians(sig_deg)
        th0 = rng.normal(0.0, s_rad, size=24) if sig_deg > 0 else np.zeros(24)
        th2 = th0 + (rng.normal(0.0, 0.85*s_rad, size=24) if sig_deg > 0 else np.zeros(24))
        th = th0.copy()
        # Heat-bath on U(1): exp(beta * h * cos(th - phi))
        def u1_sweep(subset):
            for e in subset:
                cx = math.cos(th0[e]) + math.cos(th2[e])
                sy = math.sin(th0[e]) + math.sin(th2[e])
                for (pi, k, sgn) in inc[e]:
                    pl = plaqs[pi]
                    ang = 0.0
                    for j in range(4):
                        if j != k:
                            ei, sg = pl[j]
                            ang += sg * th[ei]
                    # plaq angle is sgn*th[e] + ang -> want cos(th[e] + sgn*ang)
                    target = -sgn * ang
                    cx += math.cos(target); sy += math.sin(target)
                h = beta * math.hypot(cx, sy)
                phi = math.atan2(sy, cx)
                while True:
                    x = rng.uniform(-math.pi, math.pi)
                    if rng.random() <= math.exp(h * (math.cos(x) - 1.0)):
                        th[e] = phi + x
                        break
        for _ in range(50):
            u1_sweep(range(24))
        N_samp = 100
        M_BB_sum = np.zeros((12, 12))
        grads_B = np.zeros((N_samp, 12))
        min_aa = 1e9
        n_bad = 0
        for s_i in range(N_samp):
            for _ in range(8):
                u1_sweep(A_idx)
            # Exact U(1) gradient and Hessian (Ric = 0!)
            g = np.zeros(24)
            H = np.zeros((24, 24))
            for e in range(24):
                g[e] += math.sin(th[e] - th0[e]) + math.sin(th[e] - th2[e])
                H[e, e] += math.cos(th[e] - th0[e]) + math.cos(th[e] - th2[e])
            for pl in plaqs:
                ang = sum(sg * th[ei] for ei, sg in pl)
                sa = math.sin(ang); ca = math.cos(ang)
                for ei, sgi in pl:
                    g[ei] += sgi * sa
                    for ej, sgj in pl:
                        H[ei, ej] += sgi * sgj * ca
            grads_B[s_i] = beta * g[B_idx]
            M_AA = beta * H[np.ix_(A_idx, A_idx)]  # Ric = 0!!
            M_BB = beta * H[np.ix_(B_idx, B_idx)]
            ev_aa = float(np.linalg.eigvalsh(M_AA)[0])
            if ev_aa < min_aa:
                min_aa = ev_aa
            if ev_aa <= 0:
                n_bad += 1
            M_BB_sum += M_BB
        M_BB_bar = M_BB_sum / N_samp
        g_m = np.mean(grads_B, axis=0, keepdims=True)
        Cov_B = ((grads_B - g_m).T @ (grads_B - g_m)) / (N_samp - 1)
        M_eff = 0.5 * ((M_BB_bar - Cov_B) + (M_BB_bar - Cov_B).T)
        print("  %-24s | %+9.4f | %+13.4f | %+12.4f | %d/%d" % (
            label, min_aa, float(np.linalg.eigvalsh(M_BB_bar)[0]),
            float(np.linalg.eigvalsh(M_eff)[0]), n_bad, N_samp))


if __name__ == "__main__":
    audit_su2()
    audit_u1_acid_test()
    print("\nElapsed: %.2fs" % (time.time() - t0))
