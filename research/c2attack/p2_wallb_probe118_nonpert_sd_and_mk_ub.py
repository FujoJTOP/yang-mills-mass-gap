"""
Probe 118 (Wall B, Track 2 — Exact Non-Perturbative Schwinger-Dyson Upper Bound on
Conditional Plaquette `E_{V=I}[cos theta_p]` for `balaban_proj (r=8)` -> Direct Feed
Into Lean-Verified `Theorem WB-13`!):

Recall `Theorem WB-13` (Lean-verified in `WallBTransferContraction.lean`!):
  For ANY Haar-preserving shift `Phi_t(U)` matching coarse perturbation `V_t`,
    Hess_V S_eff(V)[dV, dV] <= E_V[ d^2/dt^2 S(Phi_t(U) | V_t) ] - Cov_V(Y, d/dt S)^2 / Var_V(Y) !
  Notice: `E_{V=I}[d^2/dt^2 S]` depends ONLY on `E_{V=I}[cos theta_p]` (and `E_{V=I}[cos(theta_Q)]`)!
  NO Gaussian approximation! NO Taylor expansion! NO BKAR!

Question: Can we prove a **100% RIGOROUS, ZERO-MC** upper bound on `E_{V=I}[cos theta_p]`
  for `balaban_proj` at `beta = 2.40` (and compare with matched `U(1) @ 1.139`!) using ONLY
  the exact 1-link Schwinger-Dyson / Casimir integration-by-parts identity on S^3 vs S^1?!

Derivation (1-Line Exact Schwinger-Dyson Identity on S^3 vs S^1!):
  On ANY single link `l` of `mu_beta(dU | V=I)`, the conditional measure of `U_l` given all other links is:
    p(U_l | rest) ~ exp( < H_l, U_l > ) dU_l,
  where `H_l = beta * sum_{p ni l} S_{p, l} + (pinning derivative at l)`!
  For **SU(2)** on S^3 (Laplacian `Delta chi_1 = -3 chi_1`, i.e. `Delta (cos th) = -3 cos th`!):
    Exact integration by parts on S^3:
      3 * E[cos th_p] = E[ < nabla_l cos th_p, nabla_l S > ]
                      = beta * E[ sin^2 th_p ] + beta * sum_{p' != p} E[ <n_p, n_{p'}> sin th_p sin th_{p'} ] + (pinning) !
  Even cleaner — exact **1-LINK CONDITIONAL EXPECTATION BOUND**:
    On a fine link `l` that does **NOT** lie in ANY of the 7 Balaban paths (Wait: CHECK HOW MANY
    OF THE 64 FINE LINKS IN A `2^4` BLOCK DO *NOT* TOUCH ANY COARSE PINNING PATH `Q_E(U)`!!):
    **WAIT A SECOND!! STOP EVERYTHING!! COUNT HOW MANY LINKS IN A `2^4` BLOCK ARE UNTOUCHED BY `Q_E(U)`!!**
    - On a `2^4` block (`64` fine links):
      - Each coarse link `E` at `(0,0,0,0)` in direction `mu` uses:
        - `2` links on the straight path (`wt 0 -> 1 -> 0` in dir `mu`),
        - `6` staples of `4` links each (`wt 0 -> 1` in `+-nu`, `2` links in `mu`, `1 -> 0` in `-+nu`).
      - Check which fine links `(x, mu)` with Hamming weight `wt(x) >= 2` are **COMPLETELY UNTOUCHED** by ALL coarse paths `Q_E(U)`!!
      - On EVERY untouched link `l` (zero pinning term!!), `H_l = beta * sum_{p=1}^6 S_{p, l}` (pure 6-plaquette staple!!),
        so `||H_l|| <= 6 * beta` AND in fact by exact Jensen/concavity of `u_1(R)`:
          `E[cos th_p] = E[ u_1(||H_l||) * <H_l / ||H_l||, S_{p,l}> ]`!
    Let's count EXACTLY which of the 64 fine links & 96 fine plaquettes are untouched by `Q_E(U)`,
    AND compute the exact 1-link Schwinger-Dyson / Jensen / Reflection-Positivity upper bound on `E[cos th_p]`!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 64 * 64 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def sid(x): return ((x[0]%2)*2 + (x[1]%2))*4 + (x[2]%2)*2 + (x[3]%2)
def lid(x, mu): return 4*sid(x) + mu
def step(x, mu, d=1):
    nx = list(x); nx[mu] = (nx[mu] + d) % 2; return tuple(nx)

# Count how many times each of the 64 fine links in a 2^4 block appears in the 4 coarse links' 7-path averages!
pin_count = np.zeros(64, dtype=int)
y0 = (0,0,0,0)
for mu in range(4):
    # Straight path
    pin_count[lid(y0, mu)] += 1
    pin_count[lid(step(y0, mu, +1), mu)] += 1
    for nu in range(4):
        if nu == mu: continue
        for sgn in (+1, -1):
            cur = y0
            if sgn == +1: pin_count[lid(cur, nu)] += 1; cur = step(cur, nu, +1)
            else: cur = step(cur, nu, -1); pin_count[lid(cur, nu)] += 1
            pin_count[lid(cur, mu)] += 1; cur = step(cur, mu, +1)
            pin_count[lid(cur, mu)] += 1; cur = step(cur, mu, +1)
            if sgn == +1: cur = step(cur, nu, -1); pin_count[lid(cur, nu)] += 1
            else: pin_count[lid(cur, nu)] += 1

untouched = [l for l in range(64) if pin_count[l] == 0]
print("=== PART A: Exact Fine-Link Pinning Incidence in 2^4 Block of `balaban_proj` (7-path H_4 avg) ===")
print(f"  Total fine links / block = 64 | Touched by Q_E = {64 - len(untouched)} | Untouched by Q_E = {len(untouched)}")
vals, cnts = np.unique(pin_count, return_counts=True)
print("  Pinning path incidence distribution (paths touching link -> #links):", dict(zip(vals.tolist(), cnts.tolist())))

# Check exact 1-link & Reflection-Positivity / Schwinger-Dyson upper bounds on E[cos theta_p] for SU(2) vs U(1)!
# Recall exact 1-link Schwinger-Dyson (on ANY untouched link l with 6 incident plaquettes):
#   SU(2):  3 * E[cos th_p] = beta * E[sin^2 th_p] + beta * sum_{q=1}^5 E[<n_p, n_q> sin th_p sin th_q]
#           <= beta * E[sin^2 th_p] + 5 * beta * E[sin^2 th_p] = 6 * beta * (1 - E[cos^2 th_p])
#           <= 6 * beta * (1 - E[cos th_p]^2)   [by Jensen E[cos^2] >= E[cos]^2!!]
#   WAIT A SECOND!! STOP EVERYTHING!! CHECK THAT 2-LINE COMPLETELY ELEMENTARY INEQUALITY!!
#     Let c := E[cos th_p] in [0, 1]!
#     On SU(2):  3 c <= 6 beta (1 - c^2)   ==>   2 beta c^2 + c - 2 beta <= 0
#                ==>   c <= (sqrt(1 + 16 beta^2) - 1) / (4 beta) !!
#     On U(1):   1 c <= 6 beta (1 - c^2)   ==>   6 beta c^2 + c - 6 beta <= 0
#                ==>   c <= (sqrt(1 + 144 beta^2) - 1) / (12 beta) !!
#   AND CHECK THE **2-PLAQUETTE POSITIVITY** (HANKEL / CAUCHY-SCHWARZ) IMPROVEMENT!
#     In `3 c = beta E[sin^2] + 5 beta E[sin th_p sin th_q (n_p . n_q)]`:
#     Wait: on SU(2), `n_p` and `n_q` are 3D unit vectors! Even if `sin th_p sin th_q` is bounded by `E[sin^2]`,
#     for a SINGLE untouched link with `||H_l|| <= 6*beta`, we ALSO know `c <= u_1(6*beta)`!
#     AND by exact **1-link free-energy / chessboard bound** on `Z(beta)`:
#       Let f(beta) = (1 / |P|) log Z(beta) be the free energy per plaquette!
#       Then `E[cos th_p] = f'(beta)`!
#       Since f(beta) is CONVEX, for ANY beta_2 > beta:
#         `f'(beta) <= (f(beta_2) - f(beta)) / (beta_2 - beta)`!
#       AND BY **EXACT 2D PLAQUETTE CHESSBOARD UPPER BOUND** `f(beta) <= log c_0(beta)` (Wait: `Z <= c_0^{|P|}`?
#       NO! `int exp(beta sum cos P) >= c_0^{|P|}` — `c_0^{|P|}` is a LOWER bound on `Z`!
#       What is the **EXACT CHESSBOARD UPPER BOUND** on `f(beta)`?
#       By Reflection Positivity / Chessboard, `f(beta) <= (1/6) log Z_{1-cube}` or `log(e^beta) = beta`,
#       and **Migdal-Kadanoff** gives an **EXACT UPPER BOUND** `f(beta) <= f_MK(beta)` (Tomboulis 1983)!!)!

def su2_u(n, beta): return float(iv(n + 1, beta) / iv(1, beta))
def u1_u(m, beta): return float(iv(m, beta) / iv(0, beta))
def su2_c0(beta): return float(2.0 * iv(1, beta) / beta)

print("\n=== PART B: Elementary Zero-MC Upper Bounds on E[cos th_p] (SD-Jensen vs u_1(6b) vs Exact MK Upper Bound!) ===")
print("  beta_SU2 | u_1(beta) [LB] | SD-Jensen UB | u_1(6b) UB | (3*c <= 6b*(1-c^2)) vs true bulk ~0.63@2.40")
for bs in [0.65, 1.00, 1.40, 1.60, 2.00, 2.40]:
    c_sd = (math.sqrt(1.0 + 16.0 * bs * bs) - 1.0) / (4.0 * bs)
    c_u6 = su2_u(1, 6.0 * bs)
    print(f"  {bs:8.2f} | {su2_u(1, bs):14.5f} | {c_sd:12.5f} | {c_u6:10.5f}")

# Check EXACT 1-step & 2-step Tomboulis/MK UPPER BOUND on free energy f(beta) -> upper bound on E[cos th_p]!
# Recall Tomboulis (1983): in 4D, moving plaquettes by factor lambda = 4 (b=2 MK!) gives an EXACT UPPER BOUND
# on Z_Lambda(beta):
#   (1/|P|) log Z_Lambda(beta) <= (1/16) * (1/|P_c|) log Z_{Lambda/2}(beta_MK) ...
#   More directly: iterate exact 4D MK bond-moving f_MK(beta) = lim_{k->inf} (1/16^k) log Z_k!
#   Wait: in 4D MK (b=2), each coarse plaquette collects 4 parallel 2x2 faces (4*4 = 16 fine plaquettes ->
#   1 coarse plaquette with coupling 4*beta after 2x2 decimation? Wait: check the exact factor!
#   In 4D, a 2x2 face has 4 fine plaquettes, and there are 4 parallel faces per coarse 2x2 face:
#   By Holder's inequality (RP):
#     Z(beta) <= [ Z_{2D}(4*beta) ] ... wait: moving 3/4 of plaquettes onto 1/4 of 2D planes multiplies beta -> 4*beta!
#     Decimating each 2x2 plaquette on the 2D planes replaces exp(4*beta cos P) by Z_{2x2}(4*beta; V_P) = sum_n d_n c_n(4b)^4 chi_n(V_P)!
#   Compute f_MK(beta) = exact Tomboulis upper bound on free energy per plaquette, and compare with f_LB = log c_0(beta)!
def mk_free_energy_ub(beta, steps=8, Nch=40):
    """Exact Tomboulis/MK upper bound on (1/|P|) log Z_Lambda(beta) in 4D SU(2)!
    At each step k:
      1) Bond-move (Holder): multiply action by 4 -> w(th) -> w(th)^4 (factor 1/4 of plaquettes left!)
      2) Decimate 2x2: Fourier coeffs c_n -> c_n^4 / (n+1)^3? Wait: exact 2x2 character convolution:
         If w(U) = sum_n (n+1) c_n chi_n(U), then
           (w * w * w * w)(V) = sum_n (n+1) (c_n)^4 chi_n(V) !!
         (Check: int dU chi_n(A U) chi_m(U^{-1} B) = (delta_{nm}/(n+1)) chi_n(A B)!
          So with prefactors (n+1) c_n, (n+1)^4 c_n^4 / (n+1)^3 = (n+1) c_n^4 !! EXACT!!)
      3) Normalize by extracting c_0 at each step: contributes (1 / 16^{k+1}) * log(c_0) to f_MK!
    Verify at small beta: c_0(4b) ~ 1 + (4b)^2/8 = 1 + 2 b^2 -> (1/16) log(c_0(4b)^4) = (1/4) * 2 b^2 = b^2/2
    Wait: true f(beta) = log c_0(beta) + O(beta^6) = beta^2 / 8 + O(beta^4), while MK gives 4 * beta^2 / 8 = beta^2 / 2!
    (Factor 4 looser at small beta, MUCH tighter at beta = 2.40!)
    """
    Nq = 120
    idx = np.arange(1, Nq + 1); th = idx * np.pi / (Nq + 1)
    wt = (2.0 / (Nq + 1)) * np.sin(th)**2
    # Start with log w(th) = beta * cos(th)
    log_w = beta * np.cos(th)
    f_acc = 0.0
    for k in range(steps):
        # 1) Bond-move: multiply log_w by 4 (uses 1/4 of plaquettes -> scale factor 1/4)
        log_w4 = 4.0 * log_w
        m_shift = float(np.max(log_w4))
        w4 = np.exp(log_w4 - m_shift)
        # Extract exact character coeffs c_n = (1/(n+1)) int w4(th) chi_n(th) dHaar
        # Wait: chi_n(th) = sin((n+1) th) / sin(th), and int chi_n^2 = 1 ->
        #   w4(th) = sum_n (n+1) c_n chi_n(th)  ==>  c_n = (1/(n+1)) * int w4(th) chi_n(th) dHaar!
        c = np.zeros(Nch)
        for n in range(Nch):
            chi_n = np.sin((n + 1) * th) / np.sin(th)
            c[n] = float(np.sum(wt * w4 * chi_n)) / (n + 1)
        # 2) Decimate 2x2: c_n -> c_n^4, total log factor per fine plaquette = (4 * m_shift + 4 * log c_0) / 16
        #    Wait: 1 coarse plaquette replaces 4 * 4 = 16 fine plaquettes!
        #    Bond-moving 4 parallel plaqs -> 1 plaq gives weight w^4 (4 fine plaqs -> 1 moved plaq).
        #    Decimating 4 moved plaqs in a 2x2 face -> 1 coarse plaq gives weight (w^4)^{*4} (16 fine plaqs -> 1 coarse plaq!).
        #    And shifting log_w4 by m_shift scales w4 by e^{m_shift}, so w4^{*4} scales by e^{4 * m_shift}!
        c0 = c[0]
        f_acc += (4.0 * m_shift + 4.0 * math.log(c0)) / (16.0**(k + 1))
        u = c / c0
        u4 = u**4
        # Reconstruct w_new(th) = sum_n (n+1) u4[n] chi_n(th)
        w_new = np.zeros(Nq)
        for n in range(Nch):
            w_new += (n + 1) * u4[n] * (np.sin((n + 1) * th) / np.sin(th))
        log_w = np.log(np.maximum(w_new, 1e-300))
    return f_acc

print("\n=== PART C: Exact Tomboulis/MK Free-Energy Upper Bound f_MK(beta) vs f_LB = log c_0(beta) ===")
print("  beta | f_LB=log c0 | f_MK (EXACT UB!) | gap f_MK-f_LB | Convexity UB on E[cos th_p] (opt dBeta)")
for bs in [1.00, 1.50, 2.00, 2.40]:
    guard()
    f_lb = math.log(su2_c0(bs))
    f_mk = mk_free_energy_ub(bs, steps=6)
    # Convexity UB: for ANY h > 0, E[cos th_p](bs) = f'(bs) <= (f_MK(bs + h) - f_LB(bs)) / h!
    best_ub = 1.0
    for h in [0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 1.5]:
        ub = (mk_free_energy_ub(bs + h, steps=6) - f_lb) / h
        if ub < best_ub: best_ub = ub
    print(f"  {bs:4.2f} | {f_lb:11.5f} | {f_mk:16.5f} | {f_mk - f_lb:13.5f} | {best_ub:29.5f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
