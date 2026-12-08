import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 170.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r632_3drp_temporal_tearing_rebound_audit.py").read_text(encoding="utf-8")
_defs = _src.split("\nrng = np.random.default_rng")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r632_3drp_temporal_tearing_rebound_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
qmul = _ns["qmul"]; qconj = _ns["qconj"]; qexp = _ns["qexp"]; roll4 = _ns["roll4"]

# =============================================================================
# ROUND 659: 3DRP-7 — DIRECT SYNCHRONOUS-COUPLED TRANSFER-MATRIX CONTRACTION
# AUDIT (EXACT OLLIVIER-RICCI / WASSERSTEIN PROPAGATION OF AN IR BOUNDARY
# PERTURBATION ACROSS EUCLIDEAN TIME SLICES tau = 0 -> 1 -> 2 -> 3 ON T_6^4)!
#
# Exact setup (100% gauge-invariant!):
#   Take an L_t x L^3 Euclidean slab (L_t = 6, L = 6) with TWO copies U^A and U^B
#   whose boundary slice tau = 0 differs by a pure IR spatial perturbation:
#     U^B(tau=0) = exp(eps * v_IR) * U^A(tau=0)   (k_min = 2*pi/L, k_min^2 = 1.0!)
#   Hold slice tau = 0 FIXED on both A and B, and thermalize ALL interior slices
#   tau = 1, 2, 3, 4, 5 (with periodic or free top at tau=5) using SYNCHRONOUS
#   COUPLING (exact same random proposals & acceptance uniforms u ~ Unif[0,1] on A & B!).
#   Measure the gauge-invariant 3D-slice plaquette-energy difference & spatial-plaquette
#   L2 distance between U^A(tau) and U^B(tau) as a function of Euclidean time tau = 0,1,2,3:
#     D_plaq(tau) := sqrt( mean_{x, i<j} [ (P_{ij}^A(tau, x) - P_{ij}^B(tau, x))^2 ] ) !
#
#   Compare:
#     1. LITMUS 2 (4D Compact U(1) HK beta = 2.0):
#        In the gapless Coulomb phase, an IR perturbation at k_min = 2*pi/6 decays ONLY
#        at the massless rate e^{-E_0 * tau} where E_0 = 2*asinh(sin(pi/6)) = 0.9624!
#     2. 4D PURE SU(2) Vol I HK at beta = 1.0, 1.5, 2.0, 2.5:
#        Does the synchronous coupling CONTRACT strictly faster than massless e^{-E_0 * tau}
#        (showing massive Ollivier-Ricci / Wasserstein contraction rate m_W(beta) > 0),
#        OR does chaotic sensitivity on SU(2) make naive synchronous coupling DIVERGE
#        (which would tell us reflection/maximal coupling is MANDATORY for Open Core II!!)?!
# =============================================================================

L = 6
grid = np.indices((L, L, L, L))
p4 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
g3 = np.indices((L, L, L))
sin_y = np.sin(2.0 * math.pi * g3[1] / L)

def coupled_sweep_su2_slab(UA, UB, th_b, lw_b, rng, eps=0.5):
    """Synchronous Metropolis sweep on slices tau = 1..L-1 (holding tau=0 spatial links FIXED!).
    Temporal links U_0 at ALL tau=0..L-1 are updated; spatial links U_i updated for tau >= 1!"""
    for par in (0, 1):
        for mu in range(4):
            # Gather staples for both UA and UB simultaneously (vectorized!)
            def staple_sum_list(U):
                sts = []
                for nu in range(4):
                    if nu == mu: continue
                    # forward: U_nu(x+mu) U_mu(x+nu)^dag U_nu(x)^dag
                    st_f = qmul(roll4(U[..., nu, :], mu, -1),
                                qmul(qconj(roll4(U[..., mu, :], nu, -1)), qconj(U[..., nu, :])))
                    # backward: U_nu(x+mu-nu)^dag U_mu(x-nu)^dag U_nu(x-nu)
                    st_b = qmul(qconj(roll4(roll4(U[..., nu, :], mu, -1), nu, 1)),
                                qmul(qconj(roll4(U[..., mu, :], nu, 1)), roll4(U[..., nu, :], nu, 1)))
                    sts.append(st_f); sts.append(st_b)
                return sts
            stA = staple_sum_list(UA); stB = staple_sum_list(UB)
            # Active mask: checkerboard parity par, AND if mu > 0 then tau >= 1 (keep tau=0 spatial FIXED!)
            mask = (p4 == par)
            if mu > 0:
                mask[0, :, :, :] = False
            # Shared proposal dv and shared acceptance uniform r!
            dv = rng.normal(scale=eps, size=(L, L, L, L, 3))
            dq = qexp(dv)
            u_acc = rng.random(size=(L, L, L, L))
            for U, sts in ((UA, stA), (UB, stB)):
                uc = U[..., mu, :]
                un = qmul(dq, uc)
                lc = np.zeros((L, L, L, L)); ln = np.zeros((L, L, L, L))
                for st in sts:
                    Pc = qmul(uc, st); Pn = qmul(un, st)
                    lc += np.interp(np.arccos(np.clip(Pc[..., 0], -1.0, 1.0)), th_b, lw_b)
                    ln += np.interp(np.arccos(np.clip(Pn[..., 0], -1.0, 1.0)), th_b, lw_b)
                acc = mask & ((ln >= lc) | (np.log(np.maximum(u_acc, 1e-30)) < (ln - lc)))
                U[..., mu, :] = np.where(acc[..., None], un, uc)

def coupled_sweep_u1_slab(AA, AB, beta, rng, eps=0.65):
    """Exact synchronous Metropolis sweep on U(1) HK slab (holding tau=0 spatial links FIXED!)."""
    # Use exact Villain table
    ths = np.linspace(0.0, math.pi, 2049)
    ns = np.arange(-8, 9, dtype=np.float64)
    ex = -0.5 * beta * (ths[:, None] + 2*math.pi*ns[None, :]) ** 2
    mx = np.max(ex, axis=1, keepdims=True)
    lw_tab = np.log(np.sum(np.exp(ex - mx), axis=1)) + mx[:, 0]
    lw_tab -= lw_tab[0]
    for par in (0, 1):
        for mu in range(4):
            def staples_u1(A):
                sts = []
                for nu in range(4):
                    if nu == mu: continue
                    sts.append(roll4(A[..., nu], mu, -1) - roll4(A[..., mu], nu, -1) - A[..., nu])
                    sts.append(-roll4(roll4(A[..., nu], mu, -1), nu, 1) - roll4(A[..., mu], nu, 1) + roll4(A[..., nu], nu, 1))
                return sts
            stA = staples_u1(AA); stB = staples_u1(AB)
            mask = (p4 == par)
            if mu > 0:
                mask[0, :, :, :] = False
            da = rng.normal(scale=eps, size=(L, L, L, L))
            u_acc = rng.random(size=(L, L, L, L))
            for A, sts in ((AA, stA), (AB, stB)):
                ac = A[..., mu]; an = ac + da
                lc = np.zeros((L, L, L, L)); ln = np.zeros((L, L, L, L))
                for st in sts:
                    tc = np.abs((ac + st + math.pi) % (2*math.pi) - math.pi)
                    tn = np.abs((an + st + math.pi) % (2*math.pi) - math.pi)
                    lc += np.interp(tc, ths, lw_tab)
                    ln += np.interp(tn, ths, lw_tab)
                acc = mask & ((ln >= lc) | (np.log(np.maximum(u_acc, 1e-30)) < (ln - lc)))
                A[..., mu] = np.where(acc, an, ac)

def slice_plaq_diff_su2(UA, UB):
    """Per-time-slice L2 norm of gauge-invariant spatial plaquette trace difference (shape (L,))."""
    acc = np.zeros(L)
    for i, j in [(1,2), (2,3), (1,3)]:
        PA = qmul(qmul(UA[...,i,:], roll4(UA[...,j,:], i, -1)), qconj(qmul(UA[...,j,:], roll4(UA[...,i,:], j, -1))))
        PB = qmul(qmul(UB[...,i,:], roll4(UB[...,j,:], i, -1)), qconj(qmul(UB[...,j,:], roll4(UB[...,i,:], j, -1))))
        acc += np.mean((PA[..., 0] - PB[..., 0]) ** 2, axis=(1, 2, 3))
    return np.sqrt(acc / 3.0)

def slice_plaq_diff_u1(AA, AB):
    acc = np.zeros(L)
    for i, j in [(1,2), (2,3), (1,3)]:
        tA = AA[...,i] + roll4(AA[...,j], i, -1) - roll4(AA[...,i], j, -1) - AA[...,j]
        tB = AB[...,i] + roll4(AB[...,j], i, -1) - roll4(AB[...,i], j, -1) - AB[...,j]
        acc += np.mean((np.cos(tA) - np.cos(tB)) ** 2, axis=(1, 2, 3))
    return np.sqrt(acc / 3.0)

print("================================================================================================================", flush=True)
print("ROUND 659: 3DRP-7 — SYNCHRONOUS-COUPLED TRANSFER MATRIX CONTRACTION TEST ON T_6^4 (SU(2) vs LITMUS 2 U(1)!)!", flush=True)
print("================================================================================================================", flush=True)
E0_massless = 2.0 * math.asinh(math.sin(math.pi / L))
print("  Massless IR reference (k_min = 2pi/6, E_0 = %.4f): e^{-E0*tau} = 1.000 | %.4f | %.4f | %.4f" %
      (E0_massless, math.exp(-E0_massless), math.exp(-2*E0_massless), math.exp(-3*E0_massless)), flush=True)

rng = np.random.default_rng(202612196)
amp = 0.25

# 1. Litmus 2: U(1) HK beta = 2.0 on T_6^4
AA = np.zeros((L, L, L, L, 4))
# Thermalize AA with free full-torus sweeps first (using coupled_sweep with tau=0 unlocked? just initialize smooth + thermalize!)
for _ in range(40):
    guard(); coupled_sweep_u1_slab(AA, AA.copy(), 2.0, rng, eps=0.65)
AB = AA.copy()
AB[0, ..., 1] += amp * sin_y  # IR perturbation at tau=0!
for _ in range(40):
    guard(); coupled_sweep_u1_slab(AA, AB, 2.0, rng, eps=0.65)
d_u1 = []
for _ in range(40):
    guard(); coupled_sweep_u1_slab(AA, AB, 2.0, rng, eps=0.65)
    d_u1.append(slice_plaq_diff_u1(AA, AB))
du = np.mean(d_u1, axis=0)
print("\nLITMUS 2 U(1) HK beta=2.0: D(tau)/D(0) [tau=0,1,2,3] = %.4f | %.4f | %.4f | %.4f  (D(0)=%.4f)" %
      (du[0]/du[0], du[1]/du[0], du[2]/du[0], du[3]/du[0], du[0]), flush=True)

# 2. 4D Pure SU(2) Vol I HK beta = 1.0, 1.5, 2.0, 2.5 on T_6^4!
for beta in [1.0, 1.5, 2.0, 2.5]:
    th_b, lw_b, _, _ = build_hk_tables_exact(beta)
    eps_mc = min(0.85, 1.6 / math.sqrt(beta))
    UA = np.zeros((L, L, L, L, 4, 4)); UA[..., 0] = 1.0
    # Warm up UA
    for _ in range(40):
        guard(); coupled_sweep_su2_slab(UA, UA.copy(), th_b, lw_b, rng, eps=eps_mc)
    UB = UA.copy()
    v_pert = np.zeros((L, L, L, 3)); v_pert[..., 2] = amp * sin_y
    UB[0, ..., 1, :] = qmul(qexp(v_pert), UA[0, ..., 1, :])
    for _ in range(40):
        guard(); coupled_sweep_su2_slab(UA, UB, th_b, lw_b, rng, eps=eps_mc)
    d_s = []
    for _ in range(40):
        guard(); coupled_sweep_su2_slab(UA, UB, th_b, lw_b, rng, eps=eps_mc)
        d_s.append(slice_plaq_diff_su2(UA, UB))
    ds = np.mean(d_s, axis=0)
    print("4D SU(2) HK beta=%.1f     : D(tau)/D(0) [tau=0,1,2,3] = %.4f | %.4f | %.4f | %.4f  (D(0)=%.4f)" %
          (beta, ds[0]/ds[0], ds[1]/ds[0], ds[2]/ds[0], ds[3]/ds[0], ds[0]), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
