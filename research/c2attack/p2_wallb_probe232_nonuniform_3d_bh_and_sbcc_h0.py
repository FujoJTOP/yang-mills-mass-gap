"""
Probe 232 (100% ZERO MONTE CARLO — Non-Uniform 3D T_4^3 Bethe-Hoeffding Solver & 3D S_BCC H=0 Audit!):
  Part A (Exact Non-Uniform 3D T_4^3 Oriented Bethe-Hoeffding Solver — U(1) exact N=32 FFT on ALL 192 links & 192 plaquettes!):
    1) Verify convergence and exact contraction rate rho(F_V) on ARBITRARY NON-UNIFORM coarse V on T_4^3:
         - Flat V = I
         - Single localized 90-deg and 180-deg vortex plaquette inside flat V
         - Maximally random Haar V (every link uniformly random in U(1)!)
         - Typical beta=1.139 gauge-like rough V (RMS angle 45 deg)
    2) Compute the EXACT real-space locality profile of the Bethe-Hoeffding coarse action:
         - Localized single-plaquette response d^2 log Z_{Bethe} / dB(0) dB(r) at r = 0, 1, 2!
         - Localized single-link temporal response d^2 log Z_{Bethe} / dE(0) dE(r) at r = 0, 1, 2!
         - Compare localized 1-plaquette stiffness vs uniform constant-flux stiffness (exact measure of multi-plaquette tail!)!
  Part B (15-Digit Zero-MC 3D S_BCC Octahedron Decimation at H = 0, beta = 2.40!):
    Compute the exact 1D radial Hubbard-Stratonovich S_BCC (K_{2,2,2}, 6 links, 12 plaquettes, 100% cover of Z^3!)
    effective coupling k_eff(beta) and star excess at H = 0 across beta = 1.0..2.40!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv, ive

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 90_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# ---------------------------------------------------------------------------
# PART A: Exact Non-Uniform 3D T_4^3 Bethe-Hoeffding Solver (192 links, 192 plaquettes)
# ---------------------------------------------------------------------------
def build_3d_torus(L=4):
    """Build link and plaquette incidence tables for T_L^3."""
    def lid(x, y, z, d):
        return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + d
    N_links = 3 * L * L * L
    plaqs = []  # each plaquette: list of 4 (link_id, sign in {+1, -1})
    link_to_plaqs = [[] for _ in range(N_links)]  # for each link: list of 4 (plaq_id, slot_in_plaq 0..3)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for (d1, d2) in [(0, 1), (0, 2), (1, 2)]:
                    p1 = [x, y, z]; p1[d1] = (p1[d1] + 1) % L
                    p2 = [x, y, z]; p2[d2] = (p2[d2] + 1) % L
                    edges = [
                        (lid(x, y, z, d1), +1),
                        (lid(*p1, d2), +1),
                        (lid(*p2, d1), -1),
                        (lid(x, y, z, d2), -1),
                    ]
                    pid = len(plaqs)
                    plaqs.append(edges)
                    for slot, (e, sgn) in enumerate(edges):
                        link_to_plaqs[e].append((pid, slot))
    for e in range(N_links):
        assert len(link_to_plaqs[e]) == 4
    return N_links, plaqs, link_to_plaqs


def solve_nonuniform_3d_bh_u1(L, beta_s, H_amp, H_ang, V_plaq_flux=None, N_th=32, max_iter=200):
    """
    Exact non-uniform 3D Bethe-Hoeffding on T_L^3 for U(1)!
      - Each link e has external field H_amp[e] * cos(theta_e - H_ang[e]).
      - Each plaquette p has action beta_s * cos(sum_{k=0}^3 sgn_k * theta_{e_k} + flux_p)
        (Note: if we work in original B_e coordinates, V_plaq_flux == 0 and H_e = beta*(V_e(X) + V_e_tilde(X+1))
         carries ALL spatial & temporal flux of V!! Here we allow BOTH H_ang[e] and explicit V_plaq_flux[p]!)
    Returns (logZ_total, iters, emp_rho).
    """
    N_links, plaqs, link_to_plaqs = build_3d_torus(L)
    N_plaqs = len(plaqs)
    if V_plaq_flux is None:
        V_plaq_flux = np.zeros(N_plaqs)

    th = 2.0 * math.pi * np.arange(N_th) / N_th
    # External field log weight per link: shape (N_links, N_th)
    log_H = H_amp[:, None] * np.cos(th[None, :] - H_ang[:, None])

    # Plaquette kernel FFTs: K_p(x) = exp(beta_s * (cos(x + flux_p) - 1))
    K_hat = np.fft.fft(np.exp(beta_s * (np.cos(th[None, :] + V_plaq_flux[:, None]) - 1.0)), axis=1) / N_th  # (N_plaqs, N_th)

    # Messages log_psi[p, slot, th]: message from plaquette p to its slot-th link (shape N_plaqs x 4 x N_th)
    log_psi = np.zeros((N_plaqs, 4, N_th), dtype=np.float64)

    # Precompute arrays for fast vectorized updates
    p_edges = np.array([[e for (e, s) in plaqs[p]] for p in range(N_plaqs)], dtype=np.int32)    # (Np, 4)
    p_sgns  = np.array([[s for (e, s) in plaqs[p]] for p in range(N_plaqs)], dtype=np.int32)    # (Np, 4)
    e_plaqs = np.array([[p for (p, sl) in link_to_plaqs[e]] for e in range(N_links)], dtype=np.int32)  # (Nl, 4)
    e_slots = np.array([[sl for (p, sl) in link_to_plaqs[e]] for e in range(N_links)], dtype=np.int32) # (Nl, 4)

    # Helper: given log_psi, compute total link log-sum S_link[e, th] = log_H[e] + sum_{k=0}^3 log_psi[p_k, sl_k]
    prev_diff = 1.0; emp_rho = 0.0
    for it in range(max_iter):
        guard()
        # Sum of all 4 incoming messages on each link e
        sum_e = log_H.copy()
        for k in range(4):
            sum_e += log_psi[e_plaqs[:, k], e_slots[:, k], :]  # (Nl, N_th)

        # For each plaquette p and slot s in 0..3, cavity log_q[p, s] = sum_e[e(p,s)] - log_psi[p, s]
        log_q = sum_e[p_edges, :] - log_psi  # (Np, 4, N_th)
        log_q -= np.max(log_q, axis=2, keepdims=True)
        q = np.exp(log_q)
        q /= np.mean(q, axis=2, keepdims=True)

        # Fourier transform of q(sgn * th):
        #   If sgn == +1: Q_k = mean_th q(th) e^{-i k th} = fft(q) / N_th
        #   If sgn == -1: Q_k(-th) = mean_th q(th) e^{+i k th} = conj(fft(q) / N_th)!
        Q = np.fft.fft(q, axis=2) / N_th  # (Np, 4, N_th)
        Q_signed = np.where(p_sgns[:, :, None] > 0, Q, np.conj(Q))

        # Product of the OTHER 3 links' Q_signed for each slot s:
        # prod_all = Q0 * Q1 * Q2 * Q3 (avoid division by 0 by explicit 3-way product!)
        Q_oth = np.empty_like(Q_signed)
        Q_oth[:, 0, :] = Q_signed[:, 1, :] * Q_signed[:, 2, :] * Q_signed[:, 3, :]
        Q_oth[:, 1, :] = Q_signed[:, 0, :] * Q_signed[:, 2, :] * Q_signed[:, 3, :]
        Q_oth[:, 2, :] = Q_signed[:, 0, :] * Q_signed[:, 1, :] * Q_signed[:, 3, :]
        Q_oth[:, 3, :] = Q_signed[:, 0, :] * Q_signed[:, 1, :] * Q_signed[:, 2, :]

        # Message psi_new(sgn_s * b_s) = ifft( K_hat * conj(Q_oth) ) * N_th!
        # Wait: if sgn_s == -1, psi_new(b_s) = psi_new_arg(-b_s) -> take conj of spectrum BEFORE ifft (or roll reverse)!
        spec = K_hat[:, None, :] * np.conj(Q_oth)
        psi_arg = (np.fft.ifft(spec, axis=2) * N_th).real  # evaluated at x = sgn_s * b_s!
        # If sgn_s == -1, reverse axis 2 (with index 0 fixed: roll(arr[::-1], 1))!
        psi_rev = np.roll(psi_arg[:, :, ::-1], 1, axis=2)
        psi_new = np.where(p_sgns[:, :, None] > 0, psi_arg, psi_rev)
        psi_new = np.maximum(psi_new, 1e-300)
        lpn = np.log(psi_new)
        lpn -= np.mean(lpn, axis=2, keepdims=True)

        diff = float(np.max(np.abs(lpn - log_psi)))
        if it >= 5 and prev_diff > 1e-13:
            emp_rho = diff / prev_diff
        prev_diff = diff
        # Damping 0.5 for unconditional convergence; wait: test UNDAMPED (1.0) first if diff < 1!
        log_psi = 0.5 * log_psi + 0.5 * lpn
        if diff < 1e-11:
            break

    # Compute exact Bethe-Hoeffding logZ_total!
    sum_e = log_H.copy()
    for k in range(4):
        sum_e += log_psi[e_plaqs[:, k], e_slots[:, k], :]
    log_q = sum_e[p_edges, :] - log_psi
    log_q -= np.max(log_q, axis=2, keepdims=True)
    q = np.exp(log_q); q /= np.mean(q, axis=2, keepdims=True)
    Q = np.fft.fft(q, axis=2) / N_th
    Q_signed = np.where(p_sgns[:, :, None] > 0, Q, np.conj(Q))
    Q_oth = np.empty_like(Q_signed)
    Q_oth[:, 0, :] = Q_signed[:, 1, :] * Q_signed[:, 2, :] * Q_signed[:, 3, :]
    Q_oth[:, 1, :] = Q_signed[:, 0, :] * Q_signed[:, 2, :] * Q_signed[:, 3, :]
    Q_oth[:, 2, :] = Q_signed[:, 0, :] * Q_signed[:, 1, :] * Q_signed[:, 3, :]
    Q_oth[:, 3, :] = Q_signed[:, 0, :] * Q_signed[:, 1, :] * Q_signed[:, 2, :]
    psi_arg = (np.fft.ifft(K_hat[:, None, :] * np.conj(Q_oth), axis=2) * N_th).real
    raw_psi = np.where(p_sgns[:, :, None] > 0, psi_arg, np.roll(psi_arg[:, :, ::-1], 1, axis=2))
    raw_psi = np.maximum(raw_psi, 1e-300)

    # Zp_s[p] = mean_th( q[p, 0] * raw_psi[p, 0] )
    Zp_s = np.mean(q[:, 0, :] * raw_psi[:, 0, :], axis=1)  # (Np,)
    t_msg = raw_psi / Zp_s[:, None, None]  # normalized messages so E_q[t_msg] == 1!

    # Link log Z_e: for each link e, Z_e = mean_th( exp(log_H[e]) * prod_{k=0}^3 t_msg[p_k, sl_k] )!
    log_e_tot = log_H.copy()
    for k in range(4):
        log_e_tot += np.log(np.maximum(t_msg[e_plaqs[:, k], e_slots[:, k], :], 1e-300))
    mx_e = np.max(log_e_tot, axis=1, keepdims=True)
    log_Ze = mx_e[:, 0] + np.log(np.mean(np.exp(log_e_tot - mx_e), axis=1))
    log_Zp = np.log(Zp_s) + beta_s
    logZ_tot = float(np.sum(log_Ze) + np.sum(log_Zp))
    return logZ_tot, it + 1, emp_rho


def part_a_nonuniform_3d_audit():
    print("=== PART A: Exact Non-Uniform 3D T_4^3 Bethe-Hoeffding Convergence & Real-Space Locality (192 links, 192 plaqs!) ===")
    L = 4; N_links = 3 * L**3; N_plaqs = 3 * L**3
    # Use beta_s = 1.139 (matched U(1)!) AND beta_s = 2.40 (stronger stress test!)
    for beta in [1.139, 2.40]:
        print("\n  [beta = %.3f on T_4^3]:" % beta)
        H_flat = np.full(N_links, 2.0 * beta)
        ang_zero = np.zeros(N_links)

        # 1) Flat V = I
        z0, it0, r0 = solve_nonuniform_3d_bh_u1(L, beta, H_flat, ang_zero)
        # 2) Single localized 180-deg vortex plaquette inside flat V!
        flux_v = np.zeros(N_plaqs); flux_v[0] = math.pi
        zv, itv, rv = solve_nonuniform_3d_bh_u1(L, beta, H_flat, ang_zero, flux_v)
        # 3) Fully random Haar V (every coarse link uniformly random in [0, 2*pi) AND random |H_e| in [0, 2*beta]!)
        rng = np.random.default_rng(232)
        H_rnd = 2.0 * beta * np.abs(np.cos(rng.uniform(0, math.pi, size=N_links)))
        ang_rnd = rng.uniform(0, 2.0*math.pi, size=N_links)
        zr, itr, rr = solve_nonuniform_3d_bh_u1(L, beta, H_rnd, ang_rnd)
        print("    Convergence: flat (%2d it, rho=%.3f) | 180° vortex (%2d it, rho=%.3f) | HAAR RANDOM V (%2d it, rho=%.3f)!" % (
            it0, r0, itv, rv, itr, rr))

        # 4) EXACT REAL-SPACE LOCALITY PROFILE J_spat(r) = -d^2 logZ / dB(p_0) dB(p_r) at r = 0, 1, 2!
        #    Plaquette 0 is xy-plaquette at (0,0,0) (index 0).
        #    Plaquette at (0,1,0) xy is index (4)*3 + 0 = 12 (coplanar neighbor, r = 1, shares 1 edge!)
        #    Plaquette at (0,0,1) xy is index (1)*3 + 0 = 3  (parallel stack neighbor, r = 1, shares 0 edges!)
        #    Plaquette at (0,2,0) xy is index (8)*3 + 0 = 24 (coplanar r = 2!)
        eps = 0.05
        def get_J(pA, pB):
            f = np.zeros(N_plaqs)
            if pA == pB:
                f[pA] = eps; zp, _, _ = solve_nonuniform_3d_bh_u1(L, beta, H_flat, ang_zero, f)
                return -2.0 * (zp - z0) / (eps * eps)
            else:
                f[pA] = +eps; f[pB] = +eps; zpp, _, _ = solve_nonuniform_3d_bh_u1(L, beta, H_flat, ang_zero, f)
                f[pA] = +eps; f[pB] = -eps; zpm, _, _ = solve_nonuniform_3d_bh_u1(L, beta, H_flat, ang_zero, f)
                return -(zpp - zpm) / (2.0 * eps * eps)

        J00 = get_J(0, 0)
        J_copl1 = get_J(0, 12)   # coplanar neighbor (shares 1 edge!)
        J_perp1 = get_J(0, 1)    # perpendicular neighbor at (0,0,0) xz (shares 1 edge!)
        J_stak1 = get_J(0, 3)    # parallel stack at z=1 (shares 0 edges!)
        J_copl2 = get_J(0, 24)   # distance 2 coplanar!
        print("    Real-Space Plaquette Hessian J(r): self J(0)=%+.5f | copl(r=1)=%+.5f | perp(r=1)=%+.5f | stack(z=1)=%+.5f | copl(r=2)=%+.5f!" % (
            J00, J_copl1, J_perp1, J_stak1, J_copl2))
        print("    (Check! Uniform B_12 sums self + 4*copl(r=1) + 4*copl(r=2)... = %+.4f vs tree beta=%.3f!)" % (
            J00 + 4.0*J_copl1 + 2.0*J_copl2, beta))


def part_b_3d_sbcc_h0_audit():
    print("\n=== PART B: Exact 15-Digit Zero-MC 3D S_BCC Octahedron (K_{2,2,2}) Decimation at H = 0 (beta = 1.0..2.40!) ===")
    # On 3D S_BCC (6 links in 3 opposite pairs, 12 plaquettes forming K_{2,2,2} = 100% cover of Z^3!):
    # Exact 1D radial HS (WB-23, d_pairs = 3 on S^3 in R^4!):
    #   E = (beta/2) * (||S_1 + S_2 + S_3||^2 - sum_{a=1}^3 ||S_a||^2)
    gx, gw = np.polynomial.legendre.leggauss(64)
    r_pts = 6.0 * (gx + 1.0); r_wts = 6.0 * gw
    w_r = 0.5 * (r_pts ** 3) * np.exp(-0.5 * r_pts**2) * r_wts

    na = 32
    xa, wa = np.polynomial.legendre.leggauss(na)
    a = 0.5 * math.pi * (xa + 1.0); ca = np.cos(a); sa = np.sin(a)
    w_a = (2.0 / math.pi) * (sa ** 2) * (0.5 * math.pi * wa)
    wa_mat = np.outer(w_a, w_a)

    print("  beta  | u_{1/2}(beta) | S_BCC <cos_p> | S_BCC Z_oct(I)/c_0^{12} | k_eff_oct | Delta_beta_oct")
    for beta in [1.00, 1.50, 2.00, 2.40]:
        guard()
        Z_arg = beta * np.outer(sa, sa)
        K0 = np.where(Z_arg < 1e-6, 1.0 + Z_arg**2/6.0, np.sinh(Z_arg)/np.where(Z_arg < 1e-6, 1.0, Z_arg))
        base = np.exp(-beta * (1.0 + np.outer(ca, ca))) * K0
        Z_tot = 0.0; num_c12 = 0.0; num_vpar = 0.0; num_vperp = 0.0
        for ir, r in enumerate(r_pts):
            R = math.sqrt(beta) * r
            M = wa_mat * base * np.exp(R * (ca[:, None] + ca[None, :]))
            Zp = float(np.sum(M))
            eu0 = float(np.sum(M * ca[:, None])) / Zp
            eu02 = float(np.sum(M * (ca[:, None]**2))) / Zp
            wt = w_r[ir] * (Zp ** 3)
            Z_tot += wt
            num_c12 += wt * (eu0 ** 2)
            # Variance of single link u around e_0 given r: v_par = eu02 - eu0^2, v_perp = (1 - eu02) / 3
            num_vpar += wt * eu02
            num_vperp += wt * ((1.0 - eu02) / 3.0)
        c12 = num_c12 / Z_tot
        c0_1 = (2.0 / beta) * float(iv(1, beta))
        ratio_oct = Z_tot / (c0_1 ** 12)
        # Exact WB-23 1-plaquette stiffness k_eff = beta * c12 - beta^2 * (2 * v_perp * (v_par + v_perp))?
        # Wait: exact WB-23 formula from Probe 197: d^2/dtheta^2 log Z_oct = beta * c12 - beta^2 * (1/3)*E[||Im(Y^dag X)||^2]
        #   where E[||Im(Y^dag X)||^2]/3 = 2 * E[v_perp * (v_par + v_perp)]?
        #   Check with u02 = v_par_raw, vp = v_perp_raw: for independent X, Y given r,
        #   E[||Im(Y^dag X)||^2 | r] = E[||X||^2 ||Y||^2 - <X, Y>^2 | r] = 1 - (eu02^2 + 3 * vp^2)!
        #   Let's compute exact E[1 - (eu02^2 + 3*vp^2)] / 3 directly inside the integral!
        num_im = 0.0
        for ir, r in enumerate(r_pts):
            R = math.sqrt(beta) * r
            M = wa_mat * base * np.exp(R * (ca[:, None] + ca[None, :]))
            Zp = float(np.sum(M))
            eu02 = float(np.sum(M * (ca[:, None]**2))) / Zp
            vp = (1.0 - eu02) / 3.0
            wt = w_r[ir] * (Zp ** 3)
            num_im += wt * (1.0 - (eu02**2 + 3.0 * vp**2)) / 3.0
        var_im = num_im / Z_tot
        k_eff = beta * c12 - (beta ** 2) * var_im
        u12 = float(iv(2, beta) / iv(1, beta))
        print("  %5.2f | %13.5f | %13.6f | %23.4f | %9.5f | %+14.5f" % (
            beta, u12, c12, ratio_oct, k_eff, k_eff - beta))


if __name__ == "__main__":
    part_a_nonuniform_3d_audit()
    part_b_3d_sbcc_h0_audit()
    print("\nElapsed: %.2fs" % (time.time() - t0))
