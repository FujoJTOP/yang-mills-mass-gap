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
# ROUND 717: FCRT-44 [E] — WAVELENGTH k-DISPERSION (IR vs UV OPERATOR SPLIT)
#   & EXACT TRANSLATION-INVARIANT NON-ABELIAN COMMUTATOR BACKGROUND PROBE!
#
#   Measure exact FCRT-29f / FCRT-38 anti-screening lower bound dBeta/beta on T_4^4
#   (literal smooth Vol I HK, m_0^2 === 0, m_blk^2 = 8.0, ZERO ghosts!) across:
#     1) IR Abelian Wave (k = pi/2, smooth long-wavelength F_{01}^2 -> continuum beta_eff!)
#     2) UV Checkerboard Wave (k = pi, short-wavelength -> probes a^2 (DF)^2!)
#     3) Translation-Invariant Constant Non-Abelian Commutator Background:
#          V_{x,0} = exp(i*c*sigma_1), V_{x,1} = exp(i*c*sigma_2), V_{x,2}=V_{x,3}=I
#          => EVERY (0,1)-plaquette has IDENTICAL holonomy P_{01} = exp(i*th(c)*sigma_3)
#             with cos(th(c)) = 1 - 2*sin^4(c)!
#          - At c = 0.50: th = 0.691 rad (moderate pure non-Abelian!)
#          - At c = 0.90: th = 1.500 rad (strong pure non-Abelian!)
#          - At c = 1.30: th = 2.416 rad (deep vortex!)
#          - At c = pi/2: P_{01} === -I (th === pi: EXACT STATIONARY UNIFORM Z_2 VORTEX!)
#          NOTE: On U(1) / Free Maxwell, constant links commute => th(c) === 0 IDENTICALLY!
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_defs, _ns)

L4 = _ns["L"]; grid4 = _ns["grid"]
qmul = _ns["qmul"]; qconj = _ns["qconj"]; qexp = _ns["qexp"]; qlog = _ns["qlog"]
qsqrt = _ns["qsqrt"]; qnorm = _ns["qnorm"]; build_R = _ns["build_R"]
apply_I_V_sigma = _ns["apply_I_V_sigma"]
build_su2_hk_splines = _ns["build_su2_hk_splines"]
hk_plaq_action = _ns["hk_plaq_action"]
eval_S_even_hk_balaban = _ns["eval_S_even_hk_balaban"]
eval_S_savg_hk_balaban = _ns["eval_S_savg_hk_balaban"]
build_exact_covariant_xi_hk = _ns["build_exact_covariant_xi_hk"]
sweep_savg_hk_balaban = _ns["sweep_savg_hk_balaban"]

def make_const_nonab_V(c_amp):
    V = np.zeros((L4, L4, L4, L4, 4, 4), dtype=np.float64)
    V[..., 0] = 1.0
    V[..., 0, :] = qexp(np.array([c_amp, 0.0, 0.0]))
    V[..., 1, :] = qexp(np.array([0.0, c_amp, 0.0]))
    return V

def make_wave_k(k_mode, amp):
    A = np.zeros((L4, L4, L4, L4, 4, 3), dtype=np.float64)
    if k_mode == 1:
        A[..., 1, 2] = amp * np.sin(2.0 * math.pi * grid4[0] / L4) # k = pi/2
    else:
        A[..., 1, 2] = amp * ((-1.0) ** grid4[0]) # k = pi (checkerboard)
    return qexp(A)

print("========================================================================================================================", flush=True)
print("ROUND 717: FCRT-44 [E] -- WAVELENGTH k-DISPERSION & TRANSLATION-INVARIANT CONSTANT NON-ABELIAN / Z_2 VORTEX PROBES!", flush=True)
print("  (Literal smooth Vol I HK, m_0^2 === 0, m_blk^2 = 8.0, ZERO ghosts, T_4^4, beta = 0.742 & 2.000)", flush=True)
print("========================================================================================================================", flush=True)

sub4 = [[1,1,1,1], [1,1,-1,-1], [1,-1,1,-1], [1,-1,-1,1]]
eps_grid = [0.0, 0.04, 0.08, 0.14, 0.20]
rng = np.random.default_rng(71701)

for beta in [0.742, 2.000]:
    phi_sp, dphi_sp, stiff = build_su2_hk_splines(beta)
    print("\n=== beta = %.3f (stiff = %.4f, continuum 1-loop doubling step dBeta/beta ~ %.4f) ===" % (
        beta, stiff, (11.0 / (12.0 * math.pi**2) * math.log(2.0)) / beta), flush=True)
    print("  %-32s | %6s | %8s | %18s | %8s | %s" % (
        "Background Probe", "th_01", "S_HK(V)", "PEAK LB (+/-se)", "sig", "dBeta/beta"), flush=True)
    probes = [
        ("IR Wave (k=pi/2, amp=0.50)",     make_wave_k(1, 0.50)),
        ("UV Wave (k=pi,   amp=0.25)",     make_wave_k(2, 0.25)),
        ("ConstNonAb c=0.50 (th=0.69)",    make_const_nonab_V(0.50)),
        ("ConstNonAb c=0.90 (th=1.50)",    make_const_nonab_V(0.90)),
        ("ConstNonAb c=1.30 (th=2.42)",    make_const_nonab_V(1.30)),
        ("UNIFORM Z2 VORTEX c=pi/2 (pi!)", make_const_nonab_V(0.5 * math.pi)),
    ]
    for label, V in probes:
        guard()
        Vh = qsqrt(V); Rh = build_R(Vh)
        # Measure (0,1) plaquette angle:
        P01 = qmul(qmul(V[...,0,:], np.roll(V[...,1,:], -1, axis=0)),
                   qmul(qconj(np.roll(V[...,0,:], -1, axis=1)), qconj(V[...,1,:])))
        th_mean = float(np.mean(np.arccos(np.clip(P01[..., 0], -1.0, 1.0))))
        S_bg = hk_plaq_action(V, phi_sp)

        U_pos = V.copy()
        for _ in range(25):
            guard(); sweep_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, 8.0, rng, u1_only=False)
        lb_acc = {e: [] for e in eps_grid}
        for _ in range(20):
            guard(); sweep_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, 8.0, rng, u1_only=False)
            S_base = eval_S_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, 8.0)
            pairs = []
            for sig in sub4:
                Us = apply_I_V_sigma(V, U_pos, sig)
                for mu in (0, 1):
                    xi = build_exact_covariant_xi_hk(Us, V, Vh, Rh, dphi_sp, stiff, mu)
                    pairs.append((Us, mu, xi))
            for e in eps_grid:
                tot_e = 0.0
                for Us, mu, xi in pairs:
                    U_sh = Us.copy()
                    U_sh[..., mu, :] = qnorm(qmul(qexp(e * xi), Us[..., mu, :]))
                    tot_e += -(eval_S_even_hk_balaban(U_sh, V, Vh, Rh, phi_sp, stiff, 8.0) - S_base)
                lb_acc[e].append(tot_e / len(pairs))
        best_e, best_val, best_se = 0.0, -1e9, 0.0
        for e in eps_grid:
            m = float(np.mean(lb_acc[e])); se = float(np.std(lb_acc[e], ddof=1)) / math.sqrt(len(lb_acc[e]))
            if m > best_val: best_val, best_e, best_se = m, e, se
        print("  %-32s | %6.3f | %8.1f | %+8.2f +/- %5.2f | %+6.1fs | %.4f (eps=%.2f)" % (
            label, th_mean, S_bg, best_val, best_se, best_val / max(best_se, 1e-12), best_val / max(S_bg, 1e-12), best_e), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
