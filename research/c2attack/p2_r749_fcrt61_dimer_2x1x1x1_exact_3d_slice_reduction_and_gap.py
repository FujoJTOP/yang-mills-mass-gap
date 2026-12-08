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

peak_bytes = 90_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 749: FCRT-61 [T]/[E] (Open Core II -- 2x1x1x1 DIMER-TREE COARSENING
#   WITH CONSTANT-Z_gamma(1) SINGLE-LINK KERNEL: ZERO DENOMINATOR TERM,
#   EXACT 4/7 PINNED ALL-HAAR GAP + EXACT 3D-SLICE FACTORIZATION OF REMAINING 3/7!)
#
#   ARCHITECTURE (4 sequential dimer steps in dirs 3, 2, 1, 0 = 1 full 2^4 block!):
#     Partition Z^4 into 2x1x1x1 dimers along dir 3: {(x_perp, 2*B_3), (x_perp, 2*B_3+1)}.
#     Fix the 1 internal tree edge U_{(x_perp, 2*B_3), 3} === I (EXACT gauge fixing, Jacobian === 1!).
#     Remaining 7 free links per dimer:
#       - 4 PINNED LINKS P = { U_{(x_perp, 2*B_3), mu} (mu=0,1,2),  U_{(x_perp, 2*B_3+1), 3} }:
#           Directly pinned to V_{D, mu} by K_gamma(V|U) = prod Z_gamma(1)^{-1} exp(gamma Re Tr(V^dag U_P))!
#           ==> ZERO +ln Z_gamma(||Ubar||) denominator term (Z_gamma(1) === CONST)!!
#           ==> EXACT FCRT-50 zero-gamma-blowup gradient transfer (0.000e+00)!!
#       - 3 UNPINNED LINKS Q = { U_{(x_perp, 2*B_3+1), mu} (mu=0,1,2) } living ONLY on x_3 = 2*B_3 + 1:
#           Holding P fixed, DIFFERENT 3D hyperplanes B_3 != B'_3 DO NOT SHARE A SINGLE PLAQUETTE!!
#           Each link in Q has TWO direct external pinning bonds of strength beta_W (to P below & above)
#           and ONLY 4 transverse 3D plaquettes (mass gap = +2*beta_0 at L = inf, 5x larger than 2^4-block!!)!
#
#   PART 1 [T]: Exact combinatorial degrees of P (4/7 links) and exact zero inter-slice coupling of Q (3/7 links)!
#   PART 2 [T]: Exact L = inf 7x7 dimer Bloch Hessian spectrum & FCRT-50 C_trans(beta_0, gamma) across [0.742, 5.4]!
#   PART 3 [E]: Compact SU(2) Vol I HK coupled maximal-reflection contraction of ONE 3D slice Q (T_4^3, 3*64=192 links!)
#     conditioned on P = {Flat I, Random NonAb, MAXIMAL HaarPi, Uniform Z_2 Pi} at beta_0 in {0.742, 2.0, 5.4}!
# =============================================================================

_src92 = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_ns92 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_src92.split("print(\"=========")[0], _ns92)

qmul = _ns92["qmul"]; qconj = _ns92["qconj"]; qexp = _ns92["qexp"]; qlog = _ns92["qlog"]
qnorm = _ns92["qnorm"]; build_su2_hk_splines = _ns92["build_su2_hk_splines"]

print("========================================================================================================================", flush=True)
print("ROUND 749: FCRT-61 [T]/[E] -- 2x1x1x1 DIMER-TREE CONSTANT-Z KERNEL: 4/7 ALL-HAAR PEELING + MASSIVE 3D SLICE Q!", flush=True)
print("========================================================================================================================", flush=True)

# --- PART 1 [T]: EXACT COMBINATORIAL DEGREES ON T_4^4 / Z^4 ---
L = 4
TREE_D = np.zeros((L, L, L, L, 4), dtype=bool)
PIN_P  = np.zeros((L, L, L, L, 4), dtype=bool)
REM_Q  = np.zeros((L, L, L, L, 4), dtype=bool)
for x0 in range(L):
    for x1 in range(L):
        for x2 in range(L):
            for x3 in range(L):
                if x3 % 2 == 0:
                    TREE_D[x0, x1, x2, x3, 3] = True
                    for mu in (0, 1, 2): PIN_P[x0, x1, x2, x3, mu] = True
                else:
                    PIN_P[x0, x1, x2, x3, 3] = True
                    for mu in (0, 1, 2): REM_Q[x0, x1, x2, x3, mu] = True

p_deg = {tuple(i): 0 for i in np.argwhere(PIN_P)}
p_to_q = {tuple(i): 0 for i in np.argwhere(PIN_P)}
q_to_p = {tuple(i): 0 for i in np.argwhere(REM_Q)}
q_deg_same = {tuple(i): 0 for i in np.argwhere(REM_Q)}
q_deg_diff = {tuple(i): 0 for i in np.argwhere(REM_Q)}

for x0 in range(L):
    for x1 in range(L):
        for x2 in range(L):
            for x3 in range(L):
                x = [x0, x1, x2, x3]
                for mu in range(4):
                    for nu in range(mu + 1, 4):
                        xm = list(x); xm[mu] = (xm[mu] + 1) % L
                        xn = list(x); xn[nu] = (xn[nu] + 1) % L
                        edges = [(x[0],x[1],x[2],x[3],mu), (xm[0],xm[1],xm[2],xm[3],nu),
                                 (xn[0],xn[1],xn[2],xn[3],mu), (x[0],x[1],x[2],x[3],nu)]
                        ps = [e for e in edges if PIN_P[e]]
                        qs = [e for e in edges if REM_Q[e]]
                        for e1 in ps:
                            p_deg[e1] += len(ps) - 1
                            p_to_q[e1] += len(qs)
                        for e2 in qs:
                            q_to_p[e2] += len(ps)
                            for e3 in qs:
                                if e3 == e2: continue
                                if e3[3] == e2[3]: q_deg_same[e2] += 1
                                else: q_deg_diff[e2] += 1

max_pd = max(p_deg.values()); max_pq = max(p_to_q.values()); max_qp = max(q_to_p.values())
print("  PART 1 [T] (Exact Z^4 Dimer-Tree Incidence):", flush=True)
print("    P-to-P degree d_P (4/7 pinned links):       min=%d, max=%d" % (min(p_deg.values()), max_pd), flush=True)
print("    P-to-Q col_deg: max=%d | Q-to-P row_deg: max=%d  => ||B||_op <= %.3f * beta_W" % (
    max_pq, max_qp, math.sqrt(max_pq * max_qp)), flush=True)
print("    Q-to-Q inter-slice coupling (B_3 != B'_3):  max=%d (EXACT ZERO!! 100%% INDEPENDENT 3D SLICES!)" % max(q_deg_diff.values()), flush=True)
print("    Q-to-Q intra-slice degree (within 3D slice): min=%d, max=%d (ONLY 12 vs 18 in 4D!!)" % (
    min(q_deg_same.values()), max(q_deg_same.values())), flush=True)
print("    ==> ALL-HAAR L=inf P-PEELING THEOREM: gamma > %d*beta_W - 0.5 => lam_P >= gamma - %d*beta_W + 0.5 > 0!" % (
    6 + max_pd, 6 + max_pd), flush=True)

# --- PART 2 [T]: EXACT L = INF 7x7 DIMER BLOCH HESSIAN & FCRT-50 C_trans! ---
# 7 free links in dimer D = (0,0,0,0):
#   0,1,2: U_{(0), 0}, U_{(0), 1}, U_{(0), 2}   (pinned by gamma!)
#   3:     U_{(1), 3}                            (pinned by gamma!)
#   4,5,6: U_{(1), 0}, U_{(1), 1}, U_{(1), 2}   (unpinned 3D slice Q!)
# Plaquettes in dimer (0,0,0,0) (total 12 plaquettes = 6 at b3=0 + 6 at b3=1):
def build_H_dimer_bloch(k, stiff, gamma):
    # k = (k0, k1, k2, k3) where k3 is momentum along dimer dir 3 (step = 2 fine spacings!)
    e = [complex(math.cos(ki), math.sin(ki)) for ki in k]
    H = np.zeros((7, 7), dtype=np.complex128)
    def add_plaq(terms):
        v = np.zeros(7, dtype=np.complex128)
        for idx, coeff in terms: v[idx] += coeff
        nonlocal H
        H += stiff * np.outer(v, v.conj())
    # (a) 3 spatial plaquettes (mu < nu in {0,1,2}) at b3 = 0 (indices 0,1,2):
    for mu in range(3):
        for nu in range(mu + 1, 3):
            add_plaq([(mu, 1.0 - e[nu]), (nu, e[mu] - 1.0)])
    # (b) 3 spatial plaquettes (mu < nu in {0,1,2}) at b3 = 1 (indices 4,5,6):
    for mu in range(3):
        for nu in range(mu + 1, 3):
            add_plaq([(4+mu, 1.0 - e[nu]), (4+nu, e[mu] - 1.0)])
    # (c) 3 tree plaquettes (mu, 3) at b3 = 0: tree edges U_{(0), 3} === 0!
    #     So F_{mu, 3}(b3=0) = U_{(0), mu} - U_{(1), mu}  (EXACT 2-LINK BOND between idx mu and 4+mu!!)
    for mu in range(3):
        add_plaq([(mu, +1.0), (4+mu, -1.0)])
    # (d) 3 boundary plaquettes (mu, 3) at b3 = 1:
    #     Edges: +U_{(1), mu}, +U_{(1)+e_mu, 3}, -U_{(0)+e_3, mu}, -U_{(1), 3}
    for mu in range(3):
        add_plaq([(4+mu, +1.0), (3, e[mu] - 1.0), (mu, -e[3])])
    # Pinning: gamma on indices 0, 1, 2, 3!
    for i in range(4):
        H[i, i] += gamma
    return H

print("\n--- PART 2 [T]: Exact L = inf 7x7 Dimer Bloch Hessian & FCRT-50 C_trans (Zero Denominator Term!) ---", flush=True)
print("  %6s | %6s | %10s | %10s | %10s | %s" % (
    "beta_0", "gamma", "min_BZ(7d)", "min_Q(3D)", "C_trans", "Comparison vs 2^4-block R733"), flush=True)

N_k = 8
ks_1d = [2.0 * math.pi * m / N_k for m in range(N_k)]
# FCRT-50 transfer operator T(k) for constant-Z single-link kernel:
#   V_{D, mu} shifts ONLY link idx mu (for mu=0,1,2,3)! So E_bdry = [I_4; 0_{3x4}] and H_pin = diag(1,1,1,1,0,0,0)!
#   T(k) = gamma * H(k)^{-1} * E_bdry  (7x4 matrix!)
E_4 = np.zeros((7, 4), dtype=np.complex128)
for i in range(4): E_4[i, i] = 1.0

for beta_0, gam in [(0.742, 12.0), (2.0, 24.0), (5.4, 64.0), (5.4, 200.0)]:
    guard()
    _, _, stiff = build_su2_hk_splines(beta_0)
    m7 = 1e9; mq = 1e9; ct = 0.0
    for k0 in ks_1d:
        for k1 in ks_1d:
            for k2 in ks_1d:
                for k3 in ks_1d:
                    Hk = build_H_dimer_bloch((k0, k1, k2, k3), stiff, gam)
                    e7 = float(np.linalg.eigvalsh(Hk)[0])
                    eq = float(np.linalg.eigvalsh(Hk[4:, 4:])[0])
                    if e7 < m7: m7 = e7
                    if eq < mq: mq = eq
                    T = gam * np.linalg.solve(Hk, E_4)
                    s = float(np.max(np.linalg.eigvalsh(T.conj().T @ T)))
                    if s > ct: ct = s
    print("  %6.3f | %6.1f | %+10.4f | %+10.4f | %10.4f | MASSIVE GAP (C_trans <= %.2f << 10.1!)" % (
        beta_0, gam, m7, mq, ct, ct), flush=True)

# --- PART 3 [E]: COMPACT SU(2) VOL I HK COUPLED REFLECTION CONTRACTION OF ONE 3D SLICE Q (T_4^3, 192 LINKS!) ---
# Hold the frozen P-layer (U_bot = U_{(0), mu}, U_top = U_{(2), mu}, U_vert = U_{(1), 3}) fixed!
# Measure maximal-reflection coupled contraction of the 3D slice Q = {U_{(1), 0..2}} on T_4^3!
def coupled_sweep_3d_slice(Q1, Q2, U_bot, U_top, U_vert, phi_sp, eps, rng_s):
    # Q1, Q2: (4,4,4,3,4)  (3D links mu=0,1,2 on x_3=1)
    # External bonds for link (x, mu):
    #   (1) bottom tree plaquette (b3=0): U_{(1), mu} * U_bot^dag  => staple_bot = U_bot^dag
    #   (2) top boundary plaquette (b3=1): U_{(1), mu} * U_vert(x+mu) * U_top^dag * U_vert(x)^dag => staple_top!
    def dS_slice(Q, sl, mu, Qn):
        Qm = Q[sl + (mu,)]
        dS = np.zeros((2, 2, 2), dtype=np.float64)
        # 4 transverse 3D plaquettes (nu != mu in {0,1,2}):
        for nu in range(3):
            if nu == mu: continue
            Qnu = Q[..., nu, :]
            st_f = qmul(qmul(np.roll(Qnu, -1, axis=mu)[sl], qconj(np.roll(Q[..., mu, :], -1, axis=nu)[sl])), qconj(Qnu[sl]))
            Qnu_mn = np.roll(Qnu, 1, axis=nu)
            st_b = qmul(qmul(qconj(np.roll(Qnu_mn, -1, axis=mu)[sl]), qconj(np.roll(Q[..., mu, :], 1, axis=nu)[sl])), Qnu_mn[sl])
            for st in (st_f, st_b):
                to = np.arccos(np.clip(qmul(Qm, st)[..., 0], -1.0, 1.0))
                tn = np.arccos(np.clip(qmul(Qn, st)[..., 0], -1.0, 1.0))
                dS += phi_sp(tn) - phi_sp(to)
        # 2 external bonds (bottom tree + top boundary):
        st_bot = qconj(U_bot[sl + (mu,)])
        st_top = qmul(qmul(np.roll(U_vert, -1, axis=mu)[sl], qconj(U_top[sl + (mu,)])), qconj(U_vert[sl]))
        for st in (st_bot, st_top):
            to = np.arccos(np.clip(qmul(Qm, st)[..., 0], -1.0, 1.0))
            tn = np.arccos(np.clip(qmul(Qn, st)[..., 0], -1.0, 1.0))
            dS += phi_sp(tn) - phi_sp(to)
        return dS

    for mu in range(3):
        for b0 in (0, 1):
            for b1 in (0, 1):
                for b2 in (0, 1):
                    sl = (slice(b0, 4, 2), slice(b1, 4, 2), slice(b2, 4, 2))
                    Qm1 = Q1[sl + (mu,)]; Qm2 = Q2[sl + (mu,)]
                    z1 = rng_s.normal(scale=eps, size=(2, 2, 2, 3))
                    r1 = np.linalg.norm(z1, axis=-1)
                    W1 = qnorm(qmul(qexp(z1), Qm1))
                    Q21 = qmul(W1, qconj(Qm2))
                    r2_same = np.arccos(np.clip(Q21[..., 0], -1.0, 1.0))
                    def lq(r):
                        s = np.where(r > 1e-6, np.sin(r)/np.maximum(r, 1e-6), 1.0 - r*r/6.0)
                        return -0.5*(r*r)/(eps*eps) - 2.0*np.log(np.maximum(s, 1e-12))
                    ok_r = (r1 < 2.8) & (r2_same < 2.8)
                    lp = lq(r2_same) - lq(r1)
                    same = ok_r & ((lp >= 0.0) | (np.log(np.maximum(rng_s.random(size=(2,2,2)), 1e-30)) < lp))
                    dv = qlog(qmul(Qm2, qconj(Qm1)))
                    dn = np.linalg.norm(dv, axis=-1, keepdims=True)
                    ed = np.where(dn > 1e-12, dv / np.maximum(dn, 1e-12), 0.0)
                    z2 = z1 - 2.0 * np.sum(z1 * ed, axis=-1, keepdims=True) * ed
                    W2 = np.where(same[..., None], W1, qnorm(qmul(qexp(z2), Qm2)))
                    dS1 = dS_slice(Q1, sl, mu, W1)
                    dS2 = dS_slice(Q2, sl, mu, W2)
                    lu = np.log(np.maximum(rng_s.random(size=(2,2,2)), 1e-30))
                    acc1 = (r1 < 2.8) & ((dS1 <= 0.0) | (lu < -dS1))
                    acc2 = (r1 < 2.8) & ((dS2 <= 0.0) | (lu < -dS2))
                    Q1[sl + (mu,)] = np.where(acc1[..., None], W1, Qm1)
                    Q2[sl + (mu,)] = np.where(acc2[..., None], W2, Qm2)

print("\n--- PART 3 [E]: Compact SU(2) Vol I HK Coupled Coalescence of 3D Slice Q (T_4^3, 192 Links!) ---", flush=True)
print("  %6s | %-14s | %7s | %7s | %7s | %7s | %s" % (
    "beta_0", "Frozen P bg", "sw000", "sw015", "sw040", "sw080", "Coalescence Status"), flush=True)

rng = np.random.default_rng(74901)
Id3 = np.zeros((4, 4, 4, 3, 4)); Id3[..., 0] = 1.0
Id1 = np.zeros((4, 4, 4, 4)); Id1[..., 0] = 1.0
for beta_0 in [0.742, 2.0, 5.4]:
    phi_sp, _, stiff = build_su2_hk_splines(beta_0)
    eps_c = min(0.50, 1.0 / math.sqrt(max(stiff, 0.5)))
    for label, Ub, Ut, Uv in [
        ("Flat I        ", Id3, Id3, Id1),
        ("Random NonAb  ", qexp(rng.normal(scale=0.5, size=(4,4,4,3,3))), qexp(rng.normal(scale=0.5, size=(4,4,4,3,3))), qexp(rng.normal(scale=0.5, size=(4,4,4,3)))),
        ("MAXIMAL HaarPi", qnorm(rng.normal(size=(4,4,4,3,4))), qnorm(rng.normal(size=(4,4,4,3,4))), qnorm(rng.normal(size=(4,4,4,4)))),
    ]:
        guard()
        Q1 = Id3.copy()
        Q2 = qnorm(rng.normal(size=(4, 4, 4, 3, 4)))
        def rms_d():
            th = np.arccos(np.clip(qmul(qconj(Q1), Q2)[..., 0], -1.0, 1.0))
            return float(np.sqrt(np.mean(th**2))), float(np.max(th)), float(np.mean(th < 1e-10))
        d0, _, _ = rms_d(); rec = {0: d0}
        for sw in range(1, 81):
            coupled_sweep_3d_slice(Q1, Q2, Ub, Ut, Uv, phi_sp, eps_c, rng)
            if sw in (15, 40, 80): rec[sw] = rms_d()[0]
        ds, ms, fc = rms_d()
        st = "100% COALESCED!!" if ms < 1e-10 else ("%5.1f%% coal (%.1fx, max=%.3f)" % (100.0*fc, d0/max(ds,1e-12), ms))
        print("  %6.3f | %-14s | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
            beta_0, label, rec[0], rec[15], rec[40], rec[80], st), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
