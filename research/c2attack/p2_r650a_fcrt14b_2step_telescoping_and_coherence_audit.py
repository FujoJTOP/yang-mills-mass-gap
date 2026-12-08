import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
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

_src = pathlib.Path(__file__).with_name("p2_r649_fcrt14_chiral_bipartite_cosh_anti_kato.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r649_fcrt14_chiral_bipartite_cosh_anti_kato.py"))}
exec(_defs, _ns)

build_4d_t2_ops = _ns["build_4d_t2_ops"]
qexp = _ns["qexp"]

# =============================================================================
# ROUND 650a: FCRT-14b — TWO EXACT STRUCTURAL PROBES TO PUSH ALL-FIELD ANTI-KATO
# PAST 100% OF A FULL CONTINUUM RG DOUBLING STEP (Delta_beta_UV > 0.25750!):
#
# PROBE 1: 2-STEP TELESCOPING H_0 = L_U -> H_1 = L_U + V_{Cbar} -> H_2 = L_U + V_P!
#   Check on T_2^4 (exact 192x192) whether Tr(V_C^2 V_{Cbar}) is IDENTICALLY ZERO or nonzero!
#   (And check the exact ratio (f(H_2) - f(H_1)) / [2 t^2 e^{-16t} Tr(V_C^2)] across
#    random, vortex, and adversarial 3-cycle-maximizing configurations!)
#
# PROBE 2: EXACT 4TH-MOMENT + EXACT COHERENCE-COUPLED GAIN/LOSS TRADEOFF!
#   In FCRT-14, we used E[Z^2] >= 8/3 (worst-case checkerboard r = c_2/8 = -1)
#   AND simultaneously bounded n=6,8 diamagnetic walks as if adjacent plaquettes
#   aligned constructively (r = +1)!
#   Check BOTH:
#     (a) Exact 6-step walk holonomy bound as an EXACT function of nearest-neighbor
#         plaquette inner product r = c_2(U)/8!
#         Wait: on a 6-step loop enclosing two adjacent plaquettes p_1, p_2,
#         ||log(P_1 P_2)||^2 vs ||log P_1 + log P_2||^2!
#         Let's test on 50,000 random SU(2) pairs (P_1, P_2) whether
#           4 sin^2(theta(P_1 P_2)) <= 4 * ||log_vec(P_1) + log_vec(P_2)||^2  ALWAYS!
#         WAIT A SECOND!! CHECK THAT INEQUALITY ON S^3!!
#         Is 4 sin^2(d(I, P_1 P_2)) <= 4 * ||log(P_1) + log(P_2)||^2 ALWAYS for ALL P_1, P_2 in SU(2)?!
#         Test 100,000 random & adversarial pairs (including theta_1, theta_2 near pi)!
#     (b) Compute the exact 50-digit worst-case min_{r in [-1, 1]} t_0 if (a) holds!
# =============================================================================

print("======================================================================================================", flush=True)
print("ROUND 650a PROBE 1: 2-STEP TELESCOPING (ALL 6 PLANES -> 3x GAIN?!) CHECK ON T_2^4!", flush=True)
print("======================================================================================================", flush=True)

rng = np.random.default_rng(202612185)
for name, U_test in [
    ("RandomWeak 0.3", qexp(rng.normal(scale=0.3, size=(2,2,2,2,4,3)))),
    ("RandomStr  1.3", qexp(rng.normal(scale=1.3, size=(2,2,2,2,4,3)))),
    ("VortexPi      ", qexp(rng.uniform(-math.pi, math.pi, size=(2,2,2,2,4,3)))),
]:
    LU, L_link, VP, V_j, Gamma0, sum_th2 = build_4d_t2_ops(U_test)
    V_cbar = V_j[0]          # 2 planes: (0,1) + (2,3)
    V_c    = V_j[1] + V_j[2] # 4 planes: (0,2) + (1,3) + (0,3) + (1,2) = K_{2,2}!
    tr_Vc2 = float(np.trace(V_c @ V_c))
    tr_3cyc = float(np.trace(V_c @ V_c @ V_cbar))
    tr_VP3 = float(np.trace(VP @ VP @ VP))
    # Compare exact Step 2 gain f(H_2) - f(H_1) vs 2 t^2 e^{-16t} cosh(2t sqrt(8/3)) Tr(V_c^2)!
    ev1 = np.linalg.eigvalsh(L_link + V_cbar)
    ev2 = np.linalg.eigvalsh(L_link + VP)
    tv = 0.25
    step2_exact = float(np.sum(np.exp(-2*tv*ev2)) - np.sum(np.exp(-2*tv*ev1)))
    step2_pred  = 2.0 * tv * tv * math.exp(-16*tv) * math.cosh(2*tv*math.sqrt(8.0/3.0)) * tr_Vc2
    # Also check FULL Gain_exact vs FULL 128 t^2 e^{-16t} cosh(2t sqrt(8/3)) sum_th2 (3x FCRT-14!)
    evL = np.linalg.eigvalsh(LU)
    full_exact = float(np.sum(np.exp(-2*tv*ev2)) - 4.0 * np.sum(np.exp(-2*tv*evL)))
    full_3x    = 128.0 * tv * tv * math.exp(-16*tv) * math.cosh(2*tv*math.sqrt(8.0/3.0)) * sum_th2
    print("  %-14s: Tr(Vc^2 Vcbar)=%+9.2f | Tr(VP^3)=%+9.2f | Step2/Pred=%.3fx | Full/(3x FCRT-14)=%.3fx" %
          (name, tr_3cyc, tr_VP3, step2_exact / max(step2_pred, 1e-30), full_exact / max(full_3x, 1e-30)), flush=True)

# Explicitly maximize Tr(Vc^2 Vcbar) with adversarial 3-cycle (F01 = sigma_1, F12 = sigma_2, F20 = sigma_3 at one site!):
# Check exact sign of Step2 vs Pred when Tr(Vc^2 Vcbar) is MAXIMIZED!
print("\n  --- ADVERSARIAL 3-CYCLE STRESS TEST (SINGLE-SITE 12x12 MATRIX H = 8I + V_cbar + lam*V_c!) ---", flush=True)
def hat3_loc(v):
    vx, vy, vz = v
    return 2.0 * np.array([[0, -vz, vy], [vz, 0, -vx], [-vy, vx, 0]], dtype=np.float64)

min_ratio_12 = 1e9
max_3cyc_ratio = -1e9
for trial in range(5000):
    # 6 random plaquette vectors in R^3 of norm <= pi
    vs = rng.normal(size=(6, 3))
    norms = np.linalg.norm(vs, axis=1, keepdims=True)
    # Random lengths in [0, pi]
    rads = rng.uniform(0.0, math.pi, size=(6, 1))
    vs = vs / np.maximum(norms, 1e-12) * rads
    if trial == 0:
        # Pure orthogonal 3-cycle of norm pi!
        vs = np.zeros((6, 3))
        vs[0] = [math.pi, 0, 0]   # (0,1)
        vs[1] = [0, math.pi, 0]   # (0,2)
        vs[3] = [0, 0, math.pi]   # (1,2)
    elif trial == 1:
        vs = np.zeros((6, 3))
        vs[0] = [math.pi, 0, 0]
        vs[1] = [0, math.pi, 0]
        vs[3] = [0, 0, -math.pi]
    planes = [(0,1), (0,2), (0,3), (1,2), (1,3), (2,3)]
    M_full = np.zeros((12, 12))
    M_cbar = np.zeros((12, 12))
    M_c    = np.zeros((12, 12))
    s_th2 = float(np.sum(vs * vs))
    for idx, (mu, nu) in enumerate(planes):
        F = 2.0 * hat3_loc(vs[idx])
        M_full[3*mu:3*mu+3, 3*nu:3*nu+3] = F
        M_full[3*nu:3*nu+3, 3*mu:3*mu+3] = -F
        if (mu, nu) in [(0,1), (2,3)]:
            M_cbar[3*mu:3*mu+3, 3*nu:3*nu+3] = F; M_cbar[3*nu:3*nu+3, 3*mu:3*mu+3] = -F
        else:
            M_c[3*mu:3*mu+3, 3*nu:3*nu+3] = F; M_c[3*nu:3*nu+3, 3*mu:3*mu+3] = -F
    # Check 0-hopping single-site Tr(e^{-2t M_full}) - 12 vs 128 t^2 s_th2!
    for tv in [0.05, 0.25, 0.50]:
        ev = np.linalg.eigvalsh(M_full)
        gain0 = float(np.sum(np.exp(-2*tv*ev)) - 12.0)
        ratio = gain0 / max(128.0 * tv * tv * s_th2, 1e-30)
        if ratio < min_ratio_12:
            min_ratio_12 = ratio
    r3 = float(np.trace(M_c @ M_c @ M_cbar)) / max(float(np.trace(M_c @ M_c)), 1e-30)
    if abs(r3) > max_3cyc_ratio:
        max_3cyc_ratio = abs(r3)
print("  5,000 random + maximal 3-cycle 12x12 tests: max |Tr(Vc^2 Vcbar)/Tr(Vc^2)| = %.4f" % max_3cyc_ratio, flush=True)
print("  >>> MIN [Tr(e^{-2t V_P(x)}) - 12] / (128 t^2 sum th^2) = %.6f  (IS >= 1.000 EVEN FOR ADVERSARIAL 3-CYCLES?!)" % min_ratio_12, flush=True)

# WAIT A SECOND!! CHECK THAT NUMBER RIGHT THERE!!
# IF Tr(e^{-2t V_P(x)}) - 12 >= 128 t^2 sum th^2 HOLDS FOR ALL V_P(x), WHAT ABOUT WITH L_U?!
# Also check PROBE 2: S^3 spherical law of cosines bound 4*sin^2(th(P1*P2)) <= 4*||log P1 + log P2||^2!
print("\n======================================================================================================", flush=True)
print("ROUND 650a PROBE 2: EXACT S^3 2-PLAQUETTE INEQUALITY 4 sin^2(th(P1 P2)) <= 4 ||log P1 + log P2||^2!", flush=True)
print("======================================================================================================", flush=True)

qmul = _ns["qmul"]; qlog_vec = _ns["qlog_vec"]
# Generate 100,000 random pairs P1, P2 in SU(2) including near-pi!
v1 = rng.normal(size=(100000, 3)); v1 /= np.linalg.norm(v1, axis=1, keepdims=True)
v1 *= rng.uniform(0.0, math.pi, size=(100000, 1))
v2 = rng.normal(size=(100000, 3)); v2 /= np.linalg.norm(v2, axis=1, keepdims=True)
v2 *= rng.uniform(0.0, math.pi, size=(100000, 1))
P1 = qexp(v1); P2 = qexp(v2)
P12 = qmul(P1, P2)
lhs = 4.0 * (1.0 - P12[:, 0] ** 2)  # exact 4 sin^2(theta_12) = 3 - Tr_adj(P1*P2)!
rhs = 4.0 * np.sum((v1 + v2) ** 2, axis=1)
diff_s3 = lhs - rhs
print("  100,000 random SU(2) pairs: max(4 sin^2(th_12) - 4 ||v1 + v2||^2) = %+.6e | violations = %d" %
      (float(np.max(diff_s3)), int(np.sum(diff_s3 > 1e-10))), flush=True)

# Wait: test ADVERSARIAL antiparallel pairs v1 = th1*e1, v2 = -th2*e1 AND orthogonal pairs!
th1 = np.linspace(0.0, math.pi, 200)[:, None]
th2 = np.linspace(0.0, math.pi, 200)[None, :]
# For orthogonal vectors (v1 . v2 = 0): cos(th_12) = cos(th1)*cos(th2) -> sin^2(th_12) = 1 - cos^2(th1)cos^2(th2)
# vs ||v1 + v2||^2 = th1^2 + th2^2!
lhs_orth = 1.0 - (np.cos(th1) ** 2) * (np.cos(th2) ** 2)
rhs_orth = th1 ** 2 + th2 ** 2
print("  Orthogonal grid (40,000 pts): max(sin^2(th_12) - (th1^2 + th2^2)) = %+.6e" % float(np.max(lhs_orth - rhs_orth)), flush=True)
# For general angle alpha between v1 and v2: cos(th_12) = cos(th1)cos(th2) - sin(th1)sin(th2) cos(alpha)
# Check worst case over (th1, th2, cos(alpha) in [-1, 1]):
# At cos(alpha) = -1: th_12 = |th1 - th2|, sin^2(|th1-th2|) <= (th1 - th2)^2 = ||v1+v2||^2!
# At cos(alpha) = +1: th_12 = th1 + th2, sin^2(th1+th2) <= (th1 + th2)^2 = ||v1+v2||^2!
# Check intermediate cos(alpha) = c!
max_viol_3d = -1e9
for c in np.linspace(-1.0, 1.0, 41):
    c12 = np.cos(th1)*np.cos(th2) - np.sin(th1)*np.sin(th2)*c
    val = (1.0 - c12**2) - (th1**2 + th2**2 + 2.0*th1*th2*c)
    mv = float(np.max(val))
    if mv > max_viol_3d: max_viol_3d = mv
print("  Full 3D grid (1.64M pts, th1,th2 in [0,pi], cos(a) in [-1,1]): max(sin^2(th_12) - ||v1+v2||^2) = %+.6e" % max_viol_3d, flush=True)

# ALSO CHECK IF 128 t^2 (3x FCRT-14!) BREAKS 100% OF A FULL RG DOUBLING STEP!
mp.mp.dps = 50
KMAX = 70
inv_f2 = [mp.mpf(1) / (mp.factorial(a) ** 2) for a in range(KMAX + 1)]
c2 = [mp.mpf(0)] * (KMAX + 1)
for a in range(KMAX + 1):
    for b in range(KMAX + 1 - a): c2[a + b] += inv_f2[a] * inv_f2[b]
c4 = [mp.mpf(0)] * (KMAX + 1)
for a in range(KMAX + 1):
    for b in range(KMAX + 1 - a): c4[a + b] += c2[a] * c2[b]
sa2_4d = {4: 48, 6: 6624, 8: 656064}
def loss_ub_4d(t):
    tot = mp.mpf(0)
    for k in [2, 3, 4]: tot += mp.mpf(sa2_4d[2*k]) * ((2*t)**(2*k)) / mp.factorial(2*k)
    for k in range(5, KMAX + 1): tot += (mp.mpf(k*k*(2*k+1)) / 2) * c4[k] * ((2*t)**(2*k))
    return (mp.mpf(4) / 3) * tot

rg_step = (mp.mpf(11) / (3 * mp.pi**2)) * mp.log(2)
# Check what 3x factor (128 instead of 128/3) WOULD give!
lo, hi = mp.mpf("0.3"), mp.mpf("1.5")
for _ in range(120):
    mid = (lo + hi) / 2
    if 128 * (mid**2) * mp.cosh(2*mid*mp.sqrt(mp.mpf(8)/3)) > loss_ub_4d(mid): lo = mid
    else: hi = mid
db_3x = mp.quad(lambda t: mp.exp(-16*t) * (128*(t**2)*mp.cosh(2*t*mp.sqrt(mp.mpf(8)/3)) - loss_ub_4d(t)) / t, [0, lo])
print("\n  [POTENTIAL TARGET IF 128 FACTOR PROVED]: t_0 = %s (r_0 = %s a), Delta_beta_UV = %s (%.1f%% of FULL RG step!!)" %
      (mp.nstr(lo, 10), mp.nstr(mp.sqrt(8*lo), 7), mp.nstr(db_3x, 8), float(100*db_3x/rg_step)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
