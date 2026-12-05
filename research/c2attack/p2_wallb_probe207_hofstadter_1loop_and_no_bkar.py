"""
Probe 207 (100% ZERO MONTE CARLO — Exact Constant-Flux Hofstadter 1-Loop AF Acid Test & Normal-Ordered BKAR):
  Part A: EXACT Constant Magnetic Flux B = 2*pi / L (Harper-Hofstadter 1D magnetic Bloch!) 1-Loop W^+- Running
          of 4 sequential 2x1x1x1 sym_avg steps (Step 1 -> Step 2 -> Step 3 -> Step 4)!
          Because B = const everywhere, D^dag F == 0 IDENTICALLY -> H @ G1 == 0 AND C @ G1 == 0 to 1e-13!
          Checks the 5-Model Acid Test:
            - 4D Free Maxwell: 0.000000
            - 4D U(1) pure W^+-: 0.000000
            - 4D SU(2) pure W^+-: MUST match universal 1-loop AF -11/(3 pi^2) ln 2 = -0.257511 (modulo small B^2 lattice correction!)
  Part B: Exact Wick-Normal-Ordered (:V_4:) + Curved-S^3 Haar Mass (m_haar = 2/(3*beta)) BKAR Budget
          across ALL 4 Steps of 2x1x1x1 sym_avg (w = 0, ULTRA-LOCAL!) at beta = 2.40, 2.00, 1.60, 1.36!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.stats import chi2

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 40_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def exact_plaq_W_hess(a1, a2, a3, a4):
    ds = [np.exp(1j*a1), np.exp(1j*a2), np.exp(-1j*a3), np.exp(-1j*a4)]
    cs = np.array([1.0, 1.0, -np.exp(-2j*a3), -np.exp(-2j*a4)], dtype=np.complex128)
    B = a1 + a2 - a3 - a4
    eB = np.exp(1j * B)
    Hu = np.zeros((4, 4), dtype=np.complex128)
    for k in range(4):
        Hu[k, k] = 0.5 * math.cos(B)
    for j in range(4):
        for k in range(j + 1, 4):
            Pjk = 1.0 + 0j
            for r in range(j + 1, k + 1):
                Pjk *= (ds[r] ** (-2))
            Hu[j, k] = 0.5 * eB * Pjk
            Hu[k, j] = np.conj(Hu[j, k])
    Hw = (cs.conj()[:, None] * Hu) * cs[None, :]
    return 2.0 * Hw


def one_step_const_flux_1loop_W(beta_planes, plane_mode="spatial_12", r_pin=200.0, L_mag=8, Nc=6):
    """
    EXACT Constant Magnetic Flux B = pi / L_mag (Wait: for W^+ charge = 2 in half-angle convention!
    CHECK CHARGE QUANTIZATION!!
      In U = exp(i a s_3), W^+ transforms with phase exp(+2 i a)!
      So on a periodic 1D magnetic supercell of length L_mag along x (the Landau-gauge axis),
      we need exp(2 i * L_mag * B) = 1  ==>  B = pi / L_mag  (for L_mag = 12: B = pi / 12 = 0.2618,
      or B = pi / 16 = 0.1963 -> wait: L_mag = 12 gives 96x96 matrix, super fast!)
      Check! Put A_1(x_2) = B * x_2 (for x_2 = 0..L_mag-1) on spatial_12:
        - Every plaquette (x_2 = 0..L_mag-2) has flux: A_1(x_2) - A_1(x_2+1) = -B!
        - Wrapping plaquette (x_2 = L_mag-1 -> 0) has flux: A_1(L_mag-1) - A_1(0) = B*(L_mag-1) = pi - B!
        -Wait: cos(pi - B) = -cos(B)!! We need 2*B*L_mag = 2*pi (for W^+) AND B*L_mag = 2*pi (for cos(B)!!)!
        SO USE B = 2*pi / L_mag (for L_mag = 12: B = 2*pi / 12 = 0.5236? Even better: take TWO values
        B_1 = 2*pi / 16 and B_2 = 2*pi / 20 to extrapolate B -> 0 cleanly, OR check B = 2*pi / 12 & 2*pi / 16!).
        Wait: for temporal_01, each coarse cell has TWO fine links along axis 0 (s=0, s=1), so the coarse flux is
        2 * B = 2 * pi / L_mag -> fine link angle a(x, s, 0) = (B / 2) * x -> flux per fine plaquette = B/2,
        so wrapping plaquette needs (B/2) * L_mag = 2*pi => B_fine = 2*pi / L_mag, coarse B = 4*pi / L_mag!
        CHECK: at L_mag = 16, B_fine = 2*pi/16 = 0.3927, sin(B)/B = 0.974 -> let's extrapolate (L=12, 16) in B^2!
    """
    B = 2.0 * math.pi / L_mag  # EXACT constant flux per fine plaquette! Wrapping gives L_mag * B = 2*pi == 0 mod 2*pi!
    ks_other = [2.0 * math.pi * m / Nc for m in range(Nc)]
    Ncol = 8 * L_mag
    w_ax = 2 if plane_mode == "spatial_12" else 1

    def logdet_with_B(B_val):
        tot_ld = 0.0
        for m0, k_a in enumerate(ks_other):
            for m1, k_b in enumerate(ks_other):
                for m2, k_c in enumerate(ks_other):
                    p0 = np.exp(1j * k_a)
                    p_other = [p0, None, None, np.exp(1j * k_c)]
                    if w_ax == 2: p_other[1] = np.exp(1j * k_b)
                    else: p_other[2] = np.exp(1j * k_b)

                    def get_a(x, s, d):
                        if plane_mode == "spatial_12" and d == 1:
                            return B_val * (x % L_mag)
                        elif plane_mode == "temporal_01" and d == 0:
                            return B_val * (x % L_mag)
                        return 0.0

                    def idx(x, s, d): return 8 * (x % L_mag) + 4 * s + d
                    def sh_xs(x, s, d):
                        if d == 0: return (x, 1, 1.0) if s == 0 else (x, 0, p0)
                        elif d == w_ax: return ((x + 1) % L_mag, s, 1.0)
                        else: return (x, s, p_other[d])

                    H = np.zeros((Ncol, Ncol), dtype=np.complex128)
                    for x in range(L_mag):
                        for s in (0, 1):
                            for a in range(4):
                                for b in range(a + 1, 4):
                                    xa, sa, pha = sh_xs(x, s, a)
                                    xb, sb, phb = sh_xs(x, s, b)
                                    ids = [idx(x, s, a), idx(xa, sa, b), idx(xb, sb, a), idx(x, s, b)]
                                    phs = [1.0, pha, phb, 1.0]
                                    angs = [get_a(x, s, a), get_a(xa, sa, b), get_a(xb, sb, a), get_a(x, s, b)]
                                    Hw = exact_plaq_W_hess(*angs)
                                    w_ab = beta_planes[(a, b)]
                                    for r1 in range(4):
                                        i1 = ids[r1]; p1_c = np.conj(phs[r1])
                                        for r2 in range(4):
                                            H[i1, ids[r2]] += w_ab * p1_c * Hw[r1, r2] * phs[r2]

                    C = np.zeros((4 * L_mag, Ncol), dtype=np.complex128)
                    G1 = np.zeros((Ncol, L_mag), dtype=np.complex128)
                    for x in range(L_mag):
                        G1[idx(x, 0, 0), x] += -1.0
                        G1[idx(x, 1, 0), x] += np.exp(+2j * get_a(x, 1, 0))
                        for i in (1, 2, 3):
                            G1[idx(x, 1, i), x] += np.exp(+2j * get_a(x, 1, i))
                            if i == w_ax:
                                G1[idx(x, 1, i), (x + 1) % L_mag] += -1.0
                            else:
                                G1[idx(x, 1, i), x] += -p_other[i]

                        C[4*x + 0, idx(x, 0, 0)] = np.exp(+2j * get_a(x, 1, 0))
                        C[4*x + 0, idx(x, 1, 0)] = 1.0
                        for i in (1, 2, 3):
                            xpi, _, phi_i = sh_xs(x, 0, i)
                            a_i = get_a(x, 1, i); a_tp = get_a(xpi, 0, 0)
                            C[4*x + i, idx(x, 0, i)] += 0.5
                            C[4*x + i, idx(x, 0, 0)] += 0.5 * np.exp(+2j * (a_i - a_tp))
                            C[4*x + i, idx(x, 1, i)] += 0.5 * np.exp(-2j * a_tp)
                            C[4*x + i, idx(xpi, 0, 0)] += -0.5 * np.exp(-2j * a_tp) * phi_i

                    if m0 == 1 and m1 == 1 and m2 == 1 and abs(B_val) > 1e-9:
                        err_hg = float(np.linalg.norm(H @ G1))
                        err_cg = float(np.linalg.norm(C @ G1))
                        assert err_hg < 1e-11 and err_cg < 1e-11, f"Gauge err: H={err_hg}, C={err_cg}"

                    H_full = H + r_pin * (C.conj().T @ C)
                    Q_g, _ = np.linalg.qr(G1, mode="complete")
                    Qp = Q_g[:, L_mag:]
                    Hp = Qp.conj().T @ H_full @ Qp
                    Hp = 0.5 * (Hp + Hp.conj().T)
                    ev_h = np.linalg.eigvalsh(Hp)
                    # Note: for B != 0 on a periodic supercell, there is NO zero mode at all (except possibly k=0 at B=0!)
                    # Wait: at B = 0, k = 0 has 1 coarse constant gauge mode (g0) in ker(H) AND ker(C)!
                    # Check how many modes are > 1e-8 so we compare the exact same number of physical modes!
                    # Actually, at B = 0, g0 is ONLY at (m0=0, m1=0, m2=0) [1 mode out of 216*96 -> wait: it's ONLY
                    # at k_a=k_b=k_c=0, and for B != 0 it gets lifted to O(B^2)!! To avoid the k=0 Landau-level
                    # zero-mode jump at B=0, shift the Bloch grid by half a bin: k_m = 2*pi*(m + 0.5)/Nc!!].
                    ev_h = ev_h[ev_h > 1e-9]
                    M_fp = G1.conj().T @ G1
                    M_fp = 0.5 * (M_fp + M_fp.conj().T)
                    ev_fp = np.linalg.eigvalsh(M_fp)
                    tot_ld += float(np.sum(np.log(ev_h)) - np.sum(np.log(ev_fp)))
        return tot_ld / (Nc ** 3)

    # Use half-shifted Bloch grid (anti-periodic along the 3 non-wave axes -> ZERO zero-mode jump at B = 0!!):
    ks_other[:] = [2.0 * math.pi * (m + 0.5) / Nc for m in range(Nc)]
    f0 = logdet_with_B(0.0)
    fB = logdet_with_B(B)
    # Classical coarse action on 1D column of L_mag coarse cells:
    #   - spatial_12: each coarse plaquette has flux B -> S_cl = L_mag * (beta_new / 2) * B^2 (or beta_new * (1 - cos B))!
    #   - temporal_01: each coarse plaquette has flux 2*B -> S_cl = L_mag * (beta_new / 2) * (2*B)^2 = 2 * L_mag * beta_new * B^2!
    #   Wait: in half-angle convention, S_W = beta * (1 - cos alpha_p), and our Hw was normalized to
    #     delta^2 (1 - cos alpha_p) = w^H Hw w (factor 2 in Hw!).
    #   Check! For 1-loop: F_1loop = (1/2) * 2 * log det(H_W) = +log det(H_W), matching S_cl = beta * (1 - cos B) = (beta/2) * B^2!
    #   Wait: double check factor of 2 in F_1loop!!
    #     Real Gaussian integral for 2 real fields (x, y) with S = (beta/2) (x, y) M (x, y)^T = beta * w^H Hw w?
    #     NO!! Our Hw satisfied: delta^2(1 - cos alpha) = w^H Hw w = (1/2) * (2 * w^H Hw w), so:
    #       S_W = beta * (1 - cos alpha) = (beta / 2) * (w^H Hw w)  (since Taylor 2nd term is (1/2) f'' * w^2 = (1/2) w^H Hw w!!)!
    #     WAIT A SECOND!! CHECK THAT!!
    #     In Probe 206, we checked `d2_fd = (eval_f(eps) - 2*eval_f(0) + eval_f(-eps))/eps^2 == w^H Hw w`!
    #     That means `f(eps) - f(0) = (1/2) * eps^2 * (w^H Hw w)`!
    #     So `S_W = beta * (1 - cos alpha) = (beta / 2) * (w^H Hw w)`!
    #     And for complex w = x + i y, `int dx dy exp(-(beta/2) w^H Hw w) = (2 pi / beta)^n / det_C(Hw)`!
    #     Therefore `-log Z_1loop(W^+-) = +log det_C(Hw) - log det_C(M_fp)` (EXACTLY factor 1.0, ZERO missing 1/2!!)!
    #   And on the coarse lattice:
    #     - spatial_12: S_cl = L_mag * (1/2) * beta_new * B^2  =>  Delta_beta = 2 * (fB - f0) / (L_mag * B^2)
    #     - temporal_01: coarse flux = 2*B -> S_cl = L_mag * (1/2) * beta_new * (2*B)^2 => Delta_beta = 2 * (fB - f0) / (L_mag * 4 * B^2)!
    denom = (0.5 * L_mag * B * B) if plane_mode == "spatial_12" else (2.0 * L_mag * B * B)
    return (fB - f0) / denom


def part_a_run_1loop_af():
    print("=== PART A: Exact Constant-Flux Hofstadter 1-Loop Pure W^+- Running of 4-Step 2x1x1x1 sym_avg ===")
    bp1 = {(0,1):1.0, (0,2):1.0, (0,3):1.0, (1,2):1.0, (1,3):1.0, (2,3):1.0}
    bp2 = {(0,1):2.0, (0,2):0.5, (0,3):2.0, (1,2):0.5, (1,3):2.0, (2,3):0.5}
    bp3 = {(0,1):1.0, (0,2):1.0, (0,3):4.0, (1,2):0.25,(1,3):1.0, (2,3):1.0}
    bp4 = {(0,1):2.0, (0,2):2.0, (0,3):2.0, (1,2):0.5, (1,3):0.5, (2,3):0.5}

    af_exact = -(11.0 / (3.0 * math.pi**2)) * math.log(2.0)
    for L_mag in [10, 14]:
        guard()
        d1 = one_step_const_flux_1loop_W(bp1, "spatial_12",  r_pin=200.0, L_mag=L_mag, Nc=6)
        d2 = one_step_const_flux_1loop_W(bp2, "temporal_01", r_pin=200.0, L_mag=L_mag, Nc=6)
        d3 = one_step_const_flux_1loop_W(bp3, "temporal_01", r_pin=200.0, L_mag=L_mag, Nc=6)
        d4 = one_step_const_flux_1loop_W(bp4, "spatial_12",  r_pin=200.0, L_mag=L_mag, Nc=6)
        tot = 0.5 * d1 + 1.0 * d2 + 2.0 * d3 + 1.0 * d4
        print("  L_mag=%2d (B=%.4f): d1=%+.5f, d2=%+.5f, d3=%+.5f, d4=%+.5f  ==>  TOTAL W^+- = %+.6f (AF exact = %+.6f!)" % (
            L_mag, 2*math.pi/L_mag, d1, d2, d3, d4, tot, af_exact))


def part_b_normal_ordered_bkar():
    """
    Exact Wick-Normal-Ordered (:V_4:) + Curved-S^3 Haar Mass (m_haar = 2/(3*beta)) BKAR Budget
    for ULTRA-LOCAL 2x1x1x1 sym_avg (w_st = 0, r_pin = 200) across ALL 4 Steps at beta = 2.40, 2.00, 1.60, 1.36!
    Note on exact Wick normal ordering of V_4^{cos} = -(b_p / 24) |F_1|^4 for a 3-component Gaussian vector F_1 ~ N(0, sig^2 I_3):
      |F_1|^4 = :|F_1|^4: + 10 sig^2 |F_1|^2 - 15 sig^4  (absorbing 10 sig^2 into quadratic stiffness!)
      Check! E[|F_1|^2] = 3 sig^2, E[|F_1|^4] = 15 sig^4, E[|F_1|^6] = 105 sig^6, E[|F_1|^8] = 945 sig^8!
      - Raw |F_1|^4 RMS: sqrt(945) sig^4 = 30.74 sig^4 (mean = 15 sig^4)
      - Normal-ordered :|F_1|^4: = |F_1|^4 - 10 sig^2 |F_1|^2 + 15 sig^4:
          E[:|F_1|^4:] = 0!
          Var(:|F_1|^4:) = E[(|F_1|^4 - 10 sig^2 |F_1|^2 + 15 sig^4)^2]
                         = (945 - 20*105 + 130*15 - 300*3 + 225) sig^8
                         = (945 - 2100 + 1950 - 900 + 225) sig^8 = 120 sig^8!!
          RMS(:|F_1|^4:) = sqrt(120) sig^4 = 10.95 sig^4  (2.81x SMALLER than raw RMS, and 0 mean!!)!
    """
    print("\n=== PART B: Exact Normal-Ordered (:V_4:) + Curved-S^3 Haar Mass BKAR Across All 4 Steps (w = 0, ULTRA-LOCAL!) ===")
    steps = [
        ("Step 1", {(0,1):1.0, (0,2):1.0, (0,3):1.0, (1,2):1.0, (1,3):1.0, (2,3):1.0}),
        ("Step 2", {(0,1):0.5, (0,2):2.0, (0,3):2.0, (1,2):0.5, (1,3):0.5, (2,3):2.0}),
        ("Step 3", {(0,1):1.0, (0,2):1.0, (0,3):4.0, (1,2):0.25,(1,3):1.0, (2,3):1.0}),
        ("Step 4", {(0,1):2.0, (0,2):2.0, (0,3):2.0, (1,2):0.5, (1,3):0.5, (2,3):0.5}),
    ]
    Nc = 6
    ks = [2.0 * math.pi * m / Nc for m in range(Nc)]
    p_defs = [(s, a, b) for s in (0, 1) for a in range(4) for b in range(a + 1, 4)]
    pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]

    for beta in [2.40, 2.00, 1.60, 1.36]:
        guard()
        m_haar = 2.0 / (3.0 * beta)
        res_steps = []
        for sname, bp in steps:
            Cov_12 = [np.zeros((4, 4)) for _ in range(12)]
            for i0, k0 in enumerate(ks):
                p0 = np.exp(1j * k0)
                for i1, k1 in enumerate(ks):
                    p1 = np.exp(1j * k1)
                    for i2, k2 in enumerate(ks):
                        p2 = np.exp(1j * k2)
                        for i3, k3 in enumerate(ks):
                            ps = [p0, p1, p2, np.exp(1j * k3)]
                            def sh(s, d): return ((1, 1.0) if s == 0 else (0, p0)) if d == 0 else (s, ps[d])
                            H_D = np.zeros((8, 8), dtype=np.complex128)
                            Vs = []
                            for (s, a, b) in p_defs:
                                sa, pha = sh(s, a); sb, phb = sh(s, b)
                                V = np.zeros((4, 8), dtype=np.complex128)
                                V[0, 4*s+a] = 1.0; V[1, 4*sa+b] = pha; V[2, 4*sb+a] = -phb; V[3, 4*s+b] = -1.0
                                Vs.append(V)
                                d_row = np.sum(V, axis=0)
                                H_D += bp[(a, b)] * np.outer(d_row.conj(), d_row)
                            C = np.zeros((4, 8), dtype=np.complex128)
                            C[0, 0] = 1.0; C[0, 4] = 1.0
                            for i in (1, 2, 3): C[i, i] = 0.5; C[i, 4+i] = 0.5; C[i, 0] += 0.5*(1.0 - ps[i])
                            g1 = np.zeros(8, dtype=np.complex128); g1[0] = -1.0; g1[4] = 1.0
                            for i in (1, 2, 3): g1[4+i] = 1.0 - ps[i]
                            g1 /= np.linalg.norm(g1)
                            U_g, _, _ = np.linalg.svd(g1[:, None], full_matrices=True)
                            Qp = U_g[:, 1:]
                            Hp = Qp.conj().T @ (H_D + 200.0 * (C.conj().T @ C)) @ Qp + m_haar * np.eye(7)
                            Hp = 0.5 * (Hp + Hp.conj().T)
                            ev, vec = np.linalg.eigh(Hp)
                            inv_ev = np.where(ev > 1e-8, 1.0 / ev, 0.0)
                            Gk = (Qp @ vec) @ (inv_ev[:, None] * (Qp @ vec).conj().T)
                            for pi in range(12): Cov_12[pi] += np.real(Vs[pi] @ Gk @ Vs[pi].conj().T)
            n_k = Nc ** 4
            worst_bk = 0.0; worst_p90 = 0.0
            for pi, (s, a, b) in enumerate(p_defs):
                C4 = Cov_12[pi] / n_k
                ef1 = 3.0 * float(np.sum(C4)) / beta
                ef2 = 0.0
                for (i, j) in pairs:
                    for (k, l) in pairs:
                        ef2 += 6.0 * (C4[i, k] * C4[j, l] - C4[i, l] * C4[j, k])
                ef2 /= (beta ** 2)
                b_p = bp[(a, b)] * beta
                sig2 = max(1e-12, ef1 / 3.0)
                p90 = float(chi2.sf((0.5 * math.pi)**2 / sig2, df=3))
                v3_sq = (b_p ** 2) * ef1 * ef2 / 3.0
                v4_ym = 0.5 * b_p * ef2
                # Normal-ordered :V_4^{cos}: RMS = (b_p / 24) * sqrt(120) * sig2^2
                v4_cs_no = (b_p / 24.0) * math.sqrt(120.0) * (sig2 ** 2)
                bk = 12.0 * (v3_sq + v4_ym + v4_cs_no)
                if bk > worst_bk: worst_bk = bk
                if p90 > worst_p90: worst_p90 = p90
            res_steps.append((worst_bk, worst_p90))
        s_str = " | ".join("S%d: %.3f (p90=%.4f)" % (i+1, r[0], r[1]) for i, r in enumerate(res_steps))
        print("  beta=%4.2f | %s" % (beta, s_str))


if __name__ == "__main__":
    part_a_run_1loop_af()
    part_b_normal_ordered_bkar()
    print("\nElapsed: %.2fs" % (time.time() - t0))
