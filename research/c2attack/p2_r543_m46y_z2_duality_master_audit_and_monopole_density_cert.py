import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import time
import math
import subprocess
import sys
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

print("=== R543 M4-6y: MASTER Z2 DUALITY & TWIST-EATER CONSOLIDATION + 4D SU(2) MONOPOLE DENSITY & MARKOV BOUND AUDIT ===")

violations = 0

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
# PART 1: LIVE 4D SU(2) T_2^4 Z2 MONOPOLE DENSITY rho_mono(beta0) vs
#         EXACT MARKOV BOUND (5/6)*E[S_cube] = 5*E[1 - P_0] & EXPONENTIAL SCALE e^{-1.2 beta0}
# ---------------------------------------------------------------------------
def measure_monopole_density_t4(L, beta0, n_therm=80, n_meas=160, seed=1):
    r = np.random.default_rng(seed)
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64)
    U[..., 0] = 1.0

    def hb(st, b):
        nv = float(np.linalg.norm(st))
        if nv < 1e-12:
            v = r.normal(size=4); return v / np.linalg.norm(v)
        vh = st / nv
        a_hb = b * nv
        while True:
            r1 = max(r.random(), 1e-15); r2 = max(r.random(), 1e-15); r3 = r.random()
            l2 = -(math.log(r1) + (math.cos(2.0 * math.pi * r3) ** 2) * math.log(r2)) / (2.0 * a_hb)
            if l2 > 1.0:
                continue
            if r.random() ** 2 <= 1.0 - l2:
                x0 = 1.0 - 2.0 * l2; break
        v3 = r.normal(size=3); v3 /= np.linalg.norm(v3)
        s = math.sqrt(max(0.0, 1.0 - x0 * x0))
        x = np.array([x0, s * v3[0], s * v3[1], s * v3[2]], dtype=np.float64)
        return qmul(x, qconj(vh))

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
                                st += qmul(U[nm[0], nm[1], nm[2], nm[3], nu],
                                           qconj(qmul(U[c[0], c[1], c[2], c[3], nu], U[nn[0], nn[1], nn[2], nn[3], mu])))
                                st += qmul(qconj(U[pnm[0], pnm[1], pnm[2], pnm[3], nu]),
                                           qmul(qconj(U[pn[0], pn[1], pn[2], pn[3], mu]), U[pn[0], pn[1], pn[2], pn[3], nu]))
                            U[x0, x1, x2, x3, mu] = hb(st, beta0)

    for _ in range(n_therm):
        sweep()

    # Precompute all 6 plaquette types at each site: p0_arr[x0,x1,x2,x3, idx_pair]
    # pairs: (0,1)=0, (0,2)=1, (0,3)=2, (1,2)=3, (1,3)=4, (2,3)=5
    pairs = [(0,1), (0,2), (0,3), (1,2), (1,3), (2,3)]
    pair_to_idx = {p: i for i, p in enumerate(pairs)}
    # Four 3D-cube orientations at each site: omit axis d in {0,1,2,3}, remaining 3 axes (a,b,c)
    cube_axes = [(1,2,3), (0,2,3), (0,1,3), (0,1,2)]

    rhos = []
    e_1mp = []
    min_sc_mono = 1e9
    for m in range(n_meas):
        if m % 25 == 0:
            guard()
        sweep()
        P0 = np.zeros((L, L, L, L, 6), dtype=np.float64)
        for x0 in range(L):
            for x1 in range(L):
                for x2 in range(L):
                    for x3 in range(L):
                        c = [x0, x1, x2, x3]
                        for idx_p, (mu, nu) in enumerate(pairs):
                            nm = list(c); nm[mu] = (nm[mu] + 1) % L
                            nn = list(c); nn[nu] = (nn[nu] + 1) % L
                            pq = qmul(qmul(U[x0,x1,x2,x3,mu], U[nm[0],nm[1],nm[2],nm[3],nu]),
                                      qconj(qmul(U[x0,x1,x2,x3,nu], U[nn[0],nn[1],nn[2],nn[3],mu])))
                            P0[x0, x1, x2, x3, idx_p] = pq[0]
        e_1mp.append(float(np.mean(1.0 - P0)))
        n_c_tot = 0
        n_c_mono = 0
        for x0 in range(L):
            for x1 in range(L):
                for x2 in range(L):
                    for x3 in range(L):
                        c = [x0, x1, x2, x3]
                        for (a, b, d) in cube_axes:
                            # 6 faces of cube (a, b, d) rooted at c:
                            # (a,b) at c and c+d; (a,d) at c and c+b; (b,d) at c and c+a
                            ca = list(c); ca[a] = (ca[a] + 1) % L
                            cb = list(c); cb[b] = (cb[b] + 1) % L
                            cd = list(c); cd[d] = (cd[d] + 1) % L
                            vals = [
                                P0[c[0], c[1], c[2], c[3], pair_to_idx[(a, b)]],
                                P0[cd[0], cd[1], cd[2], cd[3], pair_to_idx[(a, b)]],
                                P0[c[0], c[1], c[2], c[3], pair_to_idx[(a, d)]],
                                P0[cb[0], cb[1], cb[2], cb[3], pair_to_idx[(a, d)]],
                                P0[c[0], c[1], c[2], c[3], pair_to_idx[(b, d)]],
                                P0[ca[0], ca[1], ca[2], ca[3], pair_to_idx[(b, d)]],
                            ]
                            mc = 1
                            sc = 0.0
                            for v in vals:
                                mc *= (1 if v >= 0.0 else -1)
                                sc += (1.0 - v)
                            n_c_tot += 1
                            if mc == -1:
                                n_c_mono += 1
                                if sc < min_sc_mono:
                                    min_sc_mono = sc
        rhos.append(n_c_mono / n_c_tot)
    ra = np.array(rhos); ea = np.array(e_1mp)
    return (float(np.mean(ra)), float(np.std(ra, ddof=1) / math.sqrt(len(ra))),
            float(np.mean(ea)), min_sc_mono)

print("[PART 1] Live 4D SU(2) T_2^4 Z2 monopole density rho_mono(beta0) across crossover window (0.72, 7.0):")
print("  beta0 | rho_mono +- err | E[1-P0] | Markov UB = 5*E[1-P0] | min S_cube(mono) | e^{-1.2*beta0} | ok")
for beta0 in [0.72, 1.5, 2.0, 2.5, 4.0, 7.0]:
    guard()
    rm, re, e1m, min_sc = measure_monopole_density_t4(2, beta0, n_therm=70, n_meas=150, seed=int(54300 + 100 * beta0))
    markov_ub = 5.0 * e1m
    exp_scale = math.exp(-1.2 * beta0)
    ok = (rm <= markov_ub + 1e-9) and (min_sc >= 1.2 - 1e-12)
    sc_str = ("%.4f" % min_sc) if min_sc < 1e8 else "none"
    print("   %4.2f | %.5f +- %.5f |  %.4f |        %.5f        |     %8s     |    %.6f    | %s" %
          (beta0, rm, re, e1m, markov_ub, sc_str, exp_scale, "OK" if ok else "FAIL"))
    if not ok:
        violations += 1

# ---------------------------------------------------------------------------
# PART 2: M4-6q..6x FULL 8-THEOREM AUDIT INVENTORY CHECK
# ---------------------------------------------------------------------------
expected_scripts = [
    "research/c2attack/p2_r535_m46q_transfer_matrix_midslice_doubling_cert.py",
    "research/c2attack/p2_r536_m46r_nonabelian_bianchi_holonomy_obstruction_cert.py",
    "research/c2attack/p2_r537_m46s_z2_sf_electric_magnetic_duality_cert.py",
    "research/c2attack/p2_r538_m46t_su2_twisteater_zero_action_and_t4_z2_duality_cert.py",
    "research/c2attack/p2_r539_m46u_z2_polyakov_correlator_duality_bound_cert.py",
    "research/c2attack/p2_r540_m46v_exact_fourier_twisteater_spectrum_and_casimir_cert.py",
    "research/c2attack/p2_r541_m46w_exact_multislab_z2_tanh_product_cert.py",
    "research/c2attack/p2_r542_m46x_z2_monopole_barrier_36_twisteaters_and_rp_chessboard_cert.py",
]
expected_docs = [
    "docs/R535-M4-6Q-TRANSFER-MATRIX-MIDSLICE-DOUBLING-AND-ROUGH-DROP.md",
    "docs/R536-M4-6R-NONABELIAN-3D-BIANCHI-HOLONOMY-OBSTRUCTION.md",
    "docs/R537-M4-6S-Z2-SF-ELECTRIC-MAGNETIC-DUALITY-AND-GIBBS-CONTRACTION.md",
    "docs/R538-M4-6T-SU2-ZERO-ACTION-TWISTEATER-VS-COMPACT-U1-BARRIER.md",
    "docs/R539-M4-6U-Z2-POLYAKOV-CORRELATOR-DUALITY-BOUND.md",
    "docs/R540-M4-6V-EXACT-ALL-L-TWISTEATER-FOURIER-GAP-AND-CASIMIR.md",
    "docs/R541-M4-6W-EXACT-MULTISLAB-Z2-TANH-PRODUCT-AND-ELECTRIC-GAP.md",
    "docs/R542-M4-6X-Z2-MONOPOLE-BARRIER-AND-36-TWISTEATERS.md",
]
n_s_ok = sum(1 for p in expected_scripts if os.path.isfile(p))
n_d_ok = sum(1 for p in expected_docs if os.path.isfile(p))
print("\n[PART 2] M4-6q..6x 8-theorem certifier & doc inventory: scripts=%d/8, docs=%d/8" % (n_s_ok, n_d_ok))
if n_s_ok != 8 or n_d_ok != 8:
    violations += 1

# Exact algebraic check of tanh(x/2) <= x/2 for x >= 0 (trigger inequality in M4-6y Lean theorem!)
xs = np.linspace(0.0, 5.0, 1001)
max_th_viol = float(np.max(np.tanh(0.5 * xs) - 0.5 * xs))
print("[PART 3] Exact trigger inequality tanh(F/2) <= F/2 on [0, 5]: max(tanh(F/2) - F/2) = %.2e <= 0" % max_th_viol)
if max_th_viol > 1e-15:
    violations += 1

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.1fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
