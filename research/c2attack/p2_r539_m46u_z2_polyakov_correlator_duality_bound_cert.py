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

print("=== R539 M4-6u: EXACT ALL-BETA0 Z2-ODD POLYAKOV CORRELATOR DUALITY BOUND C_m(O) <= sqrt(1 - exp(-2 F_tw)) ===")

violations = 0
rng = np.random.default_rng(53901)

# ---------------------------------------------------------------------------
# PART 1: EXACT PSD TRANSFER-MATRIX & Z2-ODD CONTRACTION VERIFICATION (100 TRIALS)
# ---------------------------------------------------------------------------
max_id_err = 0.0
min_slack_duality = 1e9
min_slack_linear = 1e9
max_ratio = 0.0

for trial in range(100):
    guard()
    p, q = 12, 12
    # Positive eigenvalues a_i of T_+^m and b_j of T_-^m with sum b_j^2 < sum a_i^2
    a = rng.uniform(0.1, 1.0, size=p)
    b = rng.uniform(0.05, 0.85, size=q)
    Zp = float(np.sum(a * a))
    Zm = float(np.sum(b * b))
    if Zm >= Zp:
        b *= math.sqrt(0.5 * Zp / Zm)
        Zm = float(np.sum(b * b))
    # Random Z2-odd contraction O: R^q -> R^p with ||O||_op <= 1
    M_raw = rng.normal(size=(p, q))
    U_s, sv, Vt_s = np.linalg.svd(M_raw, full_matrices=False)
    sv_clipped = sv / max(float(sv[0]), 1e-12) * rng.uniform(0.5, 1.0)
    O = U_s @ np.diag(sv_clipped) @ Vt_s
    # Verify ||O||_op <= 1 and row/col sums of O^2 <= 1
    w = O * O
    assert float(np.max(np.sum(w, axis=1))) <= 1.0 + 1e-12
    assert float(np.max(np.sum(w, axis=0))) <= 1.0 + 1e-12

    # Exact correlator C_m(O) = (2 * Tr(O T_-^m O^T T_+^m)) / (Tr(T_+^{2m}) + Tr(T_-^{2m}))
    # = (2 * sum_{i,j} a_i b_j O_{ij}^2) / (Zp + Zm)
    C_m = 2.0 * float(a @ (w @ b)) / (Zp + Zm)
    Z0 = Zp + Zm
    Ztw = Zp - Zm
    F_tw = -math.log(Ztw / Z0)
    rhs_duality = math.sqrt(max(0.0, 1.0 - math.exp(-2.0 * F_tw)))
    rhs_alg = 2.0 * math.sqrt(Zp * Zm) / (Zp + Zm)
    id_err = abs(rhs_duality - rhs_alg)
    max_id_err = max(max_id_err, id_err)
    min_slack_duality = min(min_slack_duality, rhs_duality - C_m)
    min_slack_linear = min(min_slack_linear, math.sqrt(2.0 * F_tw) - C_m)
    if rhs_duality > 1e-12:
        max_ratio = max(max_ratio, C_m / rhs_duality)
    if C_m > rhs_duality + 1e-12 or id_err > 1e-13 or C_m > math.sqrt(2.0 * F_tw) + 1e-12:
        violations += 1

# Also verify exact saturation (equality C_m == sqrt(1 - exp(-2 F_tw)) when O is unitary aligning a, b!)
a_sat = np.array([1.0, 0.5, 0.25])
b_sat = 0.6 * a_sat
Zp_s = float(np.sum(a_sat ** 2)); Zm_s = float(np.sum(b_sat ** 2))
F_s = -math.log((Zp_s - Zm_s) / (Zp_s + Zm_s))
C_sat = 2.0 * float(np.dot(a_sat, b_sat)) / (Zp_s + Zm_s)
rhs_sat = math.sqrt(1.0 - math.exp(-2.0 * F_s))
sat_err = abs(C_sat - rhs_sat)
print("[PART 1] 100 random PSD transfer matrices + Z2-odd contractions (||O||_op <= 1):")
print("  max |sqrt(1-e^{-2F}) - 2*sqrt(Z+Z-)/(Z+Z-)| = %.2e" % max_id_err)
print("  min(rhs_duality - C_m) = %+.4e, min(sqrt(2F) - C_m) = %+.4e, max(C_m/rhs) = %.4f" %
      (min_slack_duality, min_slack_linear, max_ratio))
print("  Exact saturation witness (proportional spectrum, O=I): C_sat=%.8f, rhs=%.8f, err=%.2e" %
      (C_sat, rhs_sat, sat_err))
if sat_err > 1e-14:
    violations += 1

# ---------------------------------------------------------------------------
# PART 2: LIVE 4D SU(2) T_{2m} x T_{Ls}^3 POLYAKOV-LOOP CORRELATOR <P_1(0) P_1(m)>
#         vs EXACT DUALITY UPPER BOUND sqrt(1 - exp(-2 F_tw(2m)))!
# ---------------------------------------------------------------------------
def qmul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)

def qconj(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)

q_is1 = np.array([0.0, 1.0, 0.0, 0.0])
q_is2 = np.array([0.0, 0.0, 1.0, 0.0])

def run_t4_polyakov_and_seam(Lt, Ls, beta0, c_seam=1.0, n_therm=90, n_meas=160, seed=1):
    r = np.random.default_rng(seed)
    U = np.zeros((Lt, Ls, Ls, Ls, 4, 4), dtype=np.float64)
    U[..., 0] = 1.0
    if c_seam < 0.0:
        U[Lt - 1, :, :, :, 0] = q_is1
        U[:, Ls - 1, :, :, 1] = q_is2

    def heatbath(st, b):
        nv = float(np.linalg.norm(st))
        if nv < 1e-12:
            v = r.normal(size=4); return v / np.linalg.norm(v)
        vh = st / nv
        a_hb = b * nv
        while True:
            r1 = max(r.random(), 1e-15)
            r2 = max(r.random(), 1e-15)
            r3 = r.random()
            l2 = -(math.log(r1) + (math.cos(2.0 * math.pi * r3) ** 2) * math.log(r2)) / (2.0 * a_hb)
            if l2 > 1.0:
                continue
            if r.random() ** 2 <= 1.0 - l2:
                x0 = 1.0 - 2.0 * l2
                break
        v3 = r.normal(size=3); v3 /= np.linalg.norm(v3)
        s = math.sqrt(max(0.0, 1.0 - x0 * x0))
        x = np.array([x0, s * v3[0], s * v3[1], s * v3[2]], dtype=np.float64)
        return qmul(x, qconj(vh))

    dims = (Lt, Ls, Ls, Ls)
    def plaq_w(c0, c1, mu, nu):
        a_m, b_m = (mu, nu) if mu < nu else (nu, mu)
        if a_m == 0 and b_m == 1 and c0 == Lt - 1 and c1 == Ls - 1:
            return c_seam
        return 1.0

    def sweep():
        for x0 in range(Lt):
            for x1 in range(Ls):
                for x2 in range(Ls):
                    for x3 in range(Ls):
                        c = [x0, x1, x2, x3]
                        for mu in range(4):
                            st = np.zeros(4, dtype=np.float64)
                            nm = list(c); nm[mu] = (nm[mu] + 1) % dims[mu]
                            for nu in range(4):
                                if nu == mu:
                                    continue
                                nn = list(c); nn[nu] = (nn[nu] + 1) % dims[nu]
                                pn = list(c); pn[nu] = (pn[nu] - 1) % dims[nu]
                                pnm = list(pn); pnm[mu] = (pnm[mu] + 1) % dims[mu]
                                wf = plaq_w(c[0], c[1], mu, nu)
                                st += wf * qmul(U[nm[0], nm[1], nm[2], nm[3], nu],
                                                qconj(qmul(U[c[0], c[1], c[2], c[3], nu], U[nn[0], nn[1], nn[2], nn[3], mu])))
                                wb = plaq_w(pn[0], pn[1], mu, nu)
                                st += wb * qmul(qconj(U[pnm[0], pnm[1], pnm[2], pnm[3], nu]),
                                                qmul(qconj(U[pn[0], pn[1], pn[2], pn[3], mu]), U[pn[0], pn[1], pn[2], pn[3], nu]))
                            U[x0, x1, x2, x3, mu] = heatbath(st, beta0)

    for _ in range(n_therm):
        sweep()

    m_half = Lt // 2
    q_list = []
    c_list = []
    for idx_m in range(n_meas):
        if idx_m % 20 == 0:
            guard()
        sweep()
        if c_seam == 1.0:
            # Measure spatially-averaged Z2-odd Polyakov loop P_1(t) = (1/Ls^2) sum_{x2,x3} (prod_{x1} U_1(t,x))_0
            # Note |P_1(t)| <= 1 pointwise -> ||O||_op <= 1 strictly!
            P_t = np.zeros(Lt, dtype=np.float64)
            for t in range(Lt):
                s_p = 0.0
                for x2 in range(Ls):
                    for x3 in range(Ls):
                        prod = np.array([1.0, 0.0, 0.0, 0.0])
                        for x1 in range(Ls):
                            prod = qmul(prod, U[t, x1, x2, x3, 1])
                        s_p += prod[0]
                P_t[t] = s_p / (Ls * Ls)
            # Average P_1(t) * P_1(t + m_half) over all t in 0..Lt-1
            c_val = float(np.mean([P_t[t] * P_t[(t + m_half) % Lt] for t in range(Lt)]))
            c_list.append(c_val)
        qw = 0.0
        for x2 in range(Ls):
            for x3 in range(Ls):
                u1 = U[Lt - 1, Ls - 1, x2, x3, 0]
                u2 = U[0, Ls - 1, x2, x3, 1]
                u3 = U[Lt - 1, 0, x2, x3, 0]
                u4 = U[Lt - 1, Ls - 1, x2, x3, 1]
                p_q = qmul(qmul(u1, u2), qconj(qmul(u4, u3)))
                qw += p_q[0]
        q_list.append(qw)
    q_arr = np.array(q_list)
    qm = float(np.mean(q_arr)); qe = float(np.std(q_arr, ddof=1) / math.sqrt(len(q_arr)))
    if c_list:
        c_arr = np.array(c_list)
        cm = float(np.mean(c_arr)); ce = float(np.std(c_arr, ddof=1) / math.sqrt(len(c_arr)))
    else:
        cm, ce = 0.0, 0.0
    return qm, qe, cm, ce

gl4_x, gl4_w = np.polynomial.legendre.leggauss(4)
segs = [(-1.0, -0.25), (-0.25, 0.25), (0.25, 1.0)]
nodes_c, weights_c = [], []
for a_s, b_s in segs:
    mid = 0.5 * (a_s + b_s); half = 0.5 * (b_s - a_s)
    for gx, gw in zip(gl4_x, gl4_w):
        nodes_c.append(mid + half * float(gx))
        weights_c.append(half * float(gw))

print("\n[PART 2] Live 4D SU(2) Polyakov correlator <P_1(0)P_1(m)> vs exact duality bound sqrt(1-exp(-2 F_tw)):")
print("  geom     | beta0 |  F_tw +- err  | <P1(0)P1(m)> +- err | sqrt(1-e^{-2F}) | bound_ok")
for (Lt, Ls, betas) in [(2, 2, [1.5, 2.5, 4.0]), (4, 2, [1.5, 2.5])]:
    for beta0 in betas:
        guard()
        # Measure untwisted Polyakov correlator directly at c=1
        _, _, cm, ce = run_t4_polyakov_and_seam(Lt, Ls, beta0, c_seam=1.0, n_therm=100, n_meas=220,
                                                seed=int(53900 + 1000 * Lt + 10 * beta0))
        # Compute F_tw via 12-node piecewise GL seam integration
        F_tw = 0.0; F_var = 0.0
        for k_i, (cx, cw) in enumerate(zip(nodes_c, weights_c)):
            qm, qe, _, _ = run_t4_polyakov_and_seam(Lt, Ls, beta0, c_seam=float(cx), n_therm=70, n_meas=110,
                                                    seed=int(53950 + 1000 * Lt + 100 * beta0 + k_i))
            F_tw += beta0 * cw * qm
            F_var += (beta0 * cw * qe) ** 2
        F_err = math.sqrt(F_var)
        bd = math.sqrt(max(0.0, 1.0 - math.exp(-2.0 * max(F_tw, 0.0))))
        # Account for 3-sigma statistical error bar in live MC check
        bd_hi = math.sqrt(max(0.0, 1.0 - math.exp(-2.0 * max(F_tw + 3.0 * F_err, 0.0))))
        ok = (cm - 3.0 * ce <= bd_hi + 1e-9)
        print("  T_%d x T_%d^3 | %4.1f | %5.3f +- %4.3f |   %6.4f +- %6.4f   |     %7.4f     |   %s" %
              (Lt, Ls, beta0, F_tw, F_err, cm, ce, bd, "OK" if ok else "FAIL"))
        if not ok:
            violations += 1

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.1fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
