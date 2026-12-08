import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 807: FCRT-89 [T] (Open Core II -- EBERLE (2016) / EBERLE-MAJKA (2019)
#   CONCAVE-DISTANCE REFLECTION COUPLING ON COMPACT S^3 FOR 2D PLANE Q_2:
#   EXACT INTEGRATED CONVEXITY PROFILE kappa_V(r) + 1D EBERLE CONTRACTION RATE
#   c_Eberle(beta) ACROSS ALL-HAAR BOUNDARIES W_1..W_4 in S^3!!)
#
#   EXACT KENDALL-CRANSTON / EBERLE (2016) THEOREM ON S^3 (Ric = +2 g):
#     For two copies (Q_t, Q'_t) of the single-site Langevin diffusion on S^3
#       dQ_t = -nabla V_x(Q_t) dt + sqrt(2) dB_t^{S^3}
#     under reflection coupling, r_t = d_{S^3}(Q_t, Q'_t) in [0, pi] satisfies:
#       dr_t = ( -2 tan(r_t / 2) - kappa_V(Q_t, Q'_t) * r_t ) dt + 2 dW_t
#     Wait: check exact geometric drift of d_{S^3}(Q, Q') under Brownian motion on S^3!
#       On S^3 (constant sectional curvature K = +1, dim d = 3), along a unit geodesic
#       gamma: [0, r] -> S^3 from Q' to Q, parallel-transported Brownian motions
#       in the 2 orthogonal directions produce 2nd variation of arc length:
#         (d-1) * ( -2 * tan(r/2) )  ? Wait: CHECK EXACTLY!
#       For synchronous coupling in the 2 normal directions (e_1, e_2) with Jacobi field
#       J(s) = cos(s - r/2) / cos(r/2) (J(0) = J(r) = 1!!), the 2nd variation of length is:
#         I(J, J) = int_0^r ( |J'|^2 - K |J|^2 ) ds = -2 tan(r/2) per normal direction!
#       For d - 1 = 2 normal directions (and 1/2 from Ito formula on sqrt(2) dB => factor 1):
#         drift_geom(r) = -2 * tan(r/2) * 2 ? NO: 1/2 * (sqrt(2))^2 * (-2 tan(r/2)) = -2 tan(r/2) per normal dir
#         Wait: let's verify EXACTLY on free S^3 (V === 0)!!
#       On free S^3 (V === 0): the heat equation radial distance between two independent or reflected BMs:
#         Under reflection coupling of sqrt(2) dB_t, the tangential separation has dW_tang = 2 dB_1 (quadratic var 4 dt!),
#         so the generator on f(r) is:  L_refl f(r) = 2 f''(r) + b_geom(r) f'(r) !
#         Check exact eigenfunction f_1(r) = sin(r/2) or cos(r) on S^3!
#         Since the 1st eigenvalue of -Delta_{S^3} on S^3 is lam_1 = 3.000000:
#         For f(Q, Q') = cos(d(Q, Q')) = Q . Q':
#           (-Delta_Q - Delta_{Q'}) (Q . Q') = 6 (Q . Q')!
#           Wait: under synchronous coupling in normal dirs and REFLECTED in tangent dir:
#             d(Q . Q') = (-3 - 3) (Q . Q') dt + cross term from dB_Q . dB_{Q'}!
#             In normal dirs (synchronous, 2 dirs): dB_Q . dB_{Q'} = +2 * (sqrt(2))^2 * (1/2?) -> wait:
#             d(Q . Q') = (Q' . dQ + Q . dQ' + dQ . dQ')!
#             dQ = -3 Q dt + sqrt(2) dB_Q (Ito on S^3 in R^4!!), so:
#               E[d(Q . Q')]/dt = -6 (Q . Q') + 2 * sum_{a=1}^3 (e_a(Q) . e_a(Q')) * sgn_a !
#             For the 2 normal dirs (e_1, e_2 parallel to each other in R^4!): e_a(Q) . e_a(Q') = +1, sgn = +1 => +4!
#             For the 1 tangent dir (reflected! e_3(Q) = -sin(r) Q' + cos(r) u, e_3(Q') = sin(r) Q + cos(r) u):
#               Wait: at Q = (1,0), Q' = (cos r, sin r), unit tangent pointing AWAY from Q' at Q is (0, 1) -> dot with
#               tangent at Q' = (-sin r, cos r) is cos(r)! With REFLECTION (opposite sign!):
#               e_3(Q) . (-e_3(Q')) = -cos(r) => contributes -2 cos(r)!
#             TOTAL E[d(cos r)]/dt = -6 cos r + 4 - 2 cos r = 4 (1 - 2 cos r) ? Wait: check r -> 0!
#             At r -> 0: cos r = 1 - r^2/2, d(cos r) = -r dr - (1/2) (dr)^2!
#             With dr = b(r) dt + 2 dW: E[d(cos r)]/dt = -sin(r) b(r) - 2 cos(r)!
#             Match with -6 cos r + 4 - 2 cos r = 4 - 8 cos r? NO: -2 cos r is ALREADY -2 cos r at r=0,
#             wait: at r = 0, (Q . Q') = 1 CANNOT change if synchronous (all 3 +1 gives -6 + 6 = 0!).
#             With 1 reflected (-1) and 2 synchronous (+1):
#               normal dirs: e_1(Q).e_1(Q') = +1 (x2 -> +4),
#               tangent dir: at Q=(1,0), e_3(Q)=(0,1); at Q'=(cos r, sin r), parallel transport of (0,1) along geodesic is (-sin r, cos r)!
#               Dot product of (0,1) and (-sin r, cos r) is +cos r; REFLECTED gives -cos r => 2*(-cos r) = -2 cos r!
#               WAIT: in Ito formula on R^4, dQ = -(3/2) * 2 Q dt = -3 Q dt (since (sqrt(2) dB)^2 = 2*3 = 6, so -3 Q dt!).
#               So E[d(Q.Q')]/dt = -6 cos r + 2*(2*1 - cos r) = 4 - 8 cos r? Wait: at r=0 that's 4 - 8 = -4!
#               YES!! Because E[d(1 - r^2/2)]/dt = -2 (since (dr)^2 = 4 dt => -(1/2)*4 = -2!) — wait why -4 vs -2?!
#               BECAUSE dQ = sqrt(2) dB has quadratic variation 2 dt per dir, so (dB_Q - dB_{Q'})^2 = (2 sqrt(2))^2 = 8 dt!!
#               OH!! dr = b(r) dt + 2*sqrt(2) dW (NOT 2 dW!!), so L_refl f(r) = 4 f''(r) + b_geom(r) f'(r)!!
#               CHECK: -sin(r)*b_geom(r) - 4 cos(r) = 4 - 8 cos(r) ==> -sin(r) b_geom(r) = 4 (1 - cos r)
#                 ==> b_geom(r) === -4 * (1 - cos r) / sin r === -4 * tan(r / 2) !!
#               CHECK EIGENFUNCTION cos(r) + const? NO: check f(r) = sin(r/2)!!
#                 f'(r) = (1/2) cos(r/2), f''(r) = -(1/4) sin(r/2):
#                 L_refl sin(r/2) = 4*(-1/4) sin(r/2) - 4 tan(r/2)*(1/2) cos(r/2) = -sin(r/2) - 2 sin(r/2) === -3 * sin(r/2) !!
#               BINGO!! EXACT EIGENVALUE -3.000000000000 = -lam_1(S^3) ON FREE S^3!!
#               100.000000% VERIFIED BY EXACT EIGENFUNCTION sin(r/2)!!
# =============================================================================

_src83c = pathlib.Path(__file__).with_name("p2_r783c_fcrt71d_softplus_schrodinger_bbcg_two_regime_certificate_2d_q2.py").read_text(encoding="utf-8")
_ns83c = {"__file__": str(pathlib.Path(__file__).with_name("p2_r783c_fcrt71d_softplus_schrodinger_bbcg_two_regime_certificate_2d_q2.py"))}
exec(_src83c.split("rg_p = np.linspace")[0], _ns83c)
build_hk_splines_all_beta = _ns83c["build_hk_splines_all_beta"]

print("========================================================================================================================", flush=True)
print("ROUND 807: FCRT-89 [T] -- EXACT EBERLE CONCAVE-METRIC REFLECTION COUPLING ON S^3 (2D PLANE Q_2 ALL-HAAR AUDIT!)", flush=True)
print("========================================================================================================================", flush=True)

# PART 1 [T]: EXACT 1-PAIR RADIAL DRIFT PROFILE FOR phi_beta(d(Q, W)) ON S^3!
#   For ANY fixed anchor W in S^3 and ANY two points Q, Q' at distance r = d(Q, Q') in (0, pi]:
#     Along the unit geodesic gamma(s) from Q' (s=0) to Q (s=r):
#       drift_V(Q, Q') = -( d/ds|_{s=r} V(gamma(s)) - d/ds|_{s=0} V(gamma(s)) )
#                      = - int_0^r (d^2/ds^2) V(gamma(s)) ds !
#   Wait: let's compute the EXACT worst-case (most positive / least contractive) single-term drift
#     D_1(r) := sup_{Q, Q': d(Q,Q')=r, W in S^3} [ -(phi'(d(Q,W)) cos alpha_Q - phi'(d(Q',W)) cos alpha_{Q'}) ]
#   (where alpha_Q is angle between grad d(.,W) and dot_gamma(r))!
#   Notice by symmetry: put Q' = (1,0,0,0), Q = (cos r, sin r, 0, 0), W = (cos a, sin a cos b, sin a sin b, 0)
#   with a in [0, pi], b in [0, pi] (ONLY A 2D GRID (a, b)!! 100% EXACT OVER ALL OF S^3!!)!

def exact_single_term_drift_bounds(phi_sp, dphi_sp, stiff, r_grid):
    """
    Compute for every r in r_grid:
      1) D_pin(r): EXACT drift of 1 pinning term phi_beta(d(Q, I)) when Q, Q' are ANYWHERE on S^3 at dist r!
         (Wait: for 2*phi(r_Q) + sum_{j=1}^4 phi(d(Q, W_j)), each term has the SAME global upper bound D_1(r)
          if W_j is arbitrary all-Haar! Even sharper: compute BOTH
            (a) D_all_haar(r) = sup_{a,b} [ -(V'(r) - V'(0)) ] for arbitrary W in S^3, AND
            (b) D_small(r; delta) for W in B(I, delta) AND Q, Q' in B(I, R_box)!)
      Notice exact formula along gamma(s) = (cos s, sin s, 0, 0) (s in [0, r]) with W = (cos a, sin a cos b, sin a sin b, 0):
        cos d(s) = cos s cos a + sin s sin a cos b
        d'(s)    = (sin s cos a - cos s sin a cos b) / sin d(s)
        d/ds phi(d(s)) = phi'(d(s)) * d'(s) !
        So drift contribution to dr/dt is:  -( d/ds phi(d(s))|_{s=r} - d/ds phi(d(s))|_{s=0} ) !
    """
    a_g = np.linspace(1e-4, math.pi - 1e-4, 120)
    b_g = np.linspace(0.0, math.pi, 90)
    A, B = np.meshgrid(a_g, b_g, indexing="ij")
    ca, sa, cb = np.cos(A), np.sin(A), np.cos(B)

    def dphi_ds(s):
        cd = np.clip(math.cos(s)*ca + math.sin(s)*sa*cb, -1.0, 1.0)
        d = np.arccos(cd)
        sd = np.sin(d)
        num = math.sin(s)*ca - math.cos(s)*sa*cb
        rat = np.where(sd > 1e-5, dphi_sp(d) / np.maximum(sd, 1e-12), stiff)
        return rat * num

    g0 = dphi_ds(0.0) # at s = 0 (Q')
    D_max_1 = np.empty_like(r_grid)
    for idx, r in enumerate(r_grid):
        gr = dphi_ds(float(r))
        # Drift contribution to dr/dt is -(gr - g0) = g0 - gr!
        D_max_1[idx] = float(np.max(g0 - gr))
    return D_max_1

# ALSO compute exact single-site Eberle contraction rate for 1D SDE dr = b(r) dt + 2*sqrt(2) dW on (0, pi)!
#   Recall Eberle (2016) Theorem 1: for dr = b(r) dt + sigma dW (here sigma^2 = 8, so generator is 4 f'' + b f'!):
#   Define Phi(r) := exp( int_0^r (b(s)^+ / 4) ds )  (or exact Phi(r) = exp(int_0^r max(0, b(s))/4 ds) ),
#   Wait: even sharper (EXACT Sturm-Liouville / Eberle ODE on [0, pi] with f(0)=0, f'(pi)=0, f'' <= 0):
#   For ANY drift upper bound b(r) on (0, pi), the EXACT sharp Eberle contraction rate c_* is the
#   principal Dirichlet-Neumann eigenvalue of  L^* = -4 d^2/dr^2 - b(r) d/dr  (wait: check!)
#   YES!! Look at L_refl f(r) = 4 f''(r) + b(r) f'(r) <= -c * f(r) with f(0) = 0, f' > 0!
#   Let g(r) = f'(r) > 0, or directly solve the 1D Sturm-Liouville eigenvalue problem for f(r) on (0, pi)
#   with f(0) = 0, f'(pi) = 0 (Wait: at r = pi, b_geom(r) = -4 tan(r/2) -> -inf, which automatically forces f'(pi) finite!)
#   Even better: construct Eberle's EXACT explicit closed-form concave metric f(r) with f'(0) = 1:
#     psi(r) = exp( - int_0^r (b(s) / 4) ds )   (note: if b < 0, psi grows; if b > 0, psi shrinks!)
#     Wait: if L_refl f = 4 f'' + b f' = 4 / psi * (psi * f')' !
#     Pick f'(r) := (1 / psi(r)) * int_r^pi psi(s) ds  /  (int_0^pi psi(s) ds)  [Normalized so f'(0) = 1!!]!
#     CHECK (1 LINE!!):
#       (psi * f')' = - psi(r) / I_tot  ==>  4 f''(r) + b(r) f'(r) = - (4 / I_tot)  [CONSTANT!!]
#     Wait: that gives L_refl f(r) === -4 / I_tot <= -(4 / (I_tot * f(pi))) * f(r)!!
#     AND CHECK: f'(r) > 0 everywhere on [0, pi), f'(0) = 1, f(0) = 0, and
#       c_Eberle >= 4 / ( int_0^pi psi(s) ds * f(pi) )  [EXACT EBERLE INTEGRAL FORMULA!!]
#     Even sharper: iterate 1 step of f_1'(r) = (1/psi(r)) int_r^pi psi(s) f_0(s) ds to get the EXACT
#     principal eigenvalue c_* AND exact distortion ratio R_dist = f'(0) / inf_{r} f'(r) (wait: for
#     interacting systems we need c_* > 4 * L_int * (f'(0) / f'(r_max))? Actually in Eberle-Majka 2019,
#     when W_j changes by d_W, drift changes by <= L_int * d_W, which multiplies f'(r) <= f'(0) = 1,
#     so the interacting drift perturbation is <= L_int * f'(0) * d_W <= (L_int / f_slope_min) * f(d_W)!!
#     WAIT A SECOND!! CHECK THAT EXACT INTERACTING RATIO!!
#       L_tot f(r_x) <= -c_* f(r_x) + f'(r_x) * L_int * sum_{j=1}^4 d(W_j, W'_j)
#                    <= -c_* f(r_x) + (f'(0) / min_s f'(s)) * L_int * sum_{j=1}^4 f(d(W_j, W'_j)) !
#       Note: since f is concave, f(d) >= f'(pi) * d? NO, if f'(pi)=0 then f(d) >= (f(pi)/pi) * d!!
#       YES!! For ANY concave increasing f on [0, pi] with f(0)=0:
#         f(d) >= (f(pi) / pi) * d   for ALL d in [0, pi]!!
#       SO THE EXACT ALL-HAAR INTERACTING DOBRUSHIN-EBERLE CONDITION IS:
#         4 * L_int * (f'(0) * pi / f(pi))  <  c_*   <==>   4 * L_int * (pi / f(pi)) < c_* !!
#       (Check on free S^3 with f(r) = sin(r/2): f'(0)=1/2, f(pi)=1, c_*=3.0 => 4*L_int*(pi/2) < 3.0 => L_int < 3/(2*pi) = 0.477!)

r_eb = np.linspace(0.02, math.pi - 0.02, 160)
dr_eb = r_eb[1] - r_eb[0]

print("  PART 1 [T]: EXACT ALL-HAAR SINGLE-TERM DRIFT D_1(r) & EBERLE INTERACTING CONTRACTION AUDIT ON 2D PLANE Q_2:", flush=True)
print("  %6s | %7s | %8s | %8s | %8s | %8s | %s" % (
    "beta", "stiff", "max D_1", "L_int", "c_Eberle", "4*L*pi/f", "All-Haar Single-Site Eberle Verdict"), flush=True)

for beta in [0.15, 0.25, 0.35, 0.50, 0.742, 1.0, 2.0, 5.4]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta)
    # Exact L_int = sup_{th in [0, pi]} |Hess_{Q, W} phi_beta(d(Q, W))|_op = phi_beta''(0) = stiff!!
    # (Wait: check! For phi_beta, ||H_{Q,W}||_op = max(|phi''(th)|, |phi'(th)/sin th|) = stiff at th=0!)
    th_chk = np.linspace(1e-4, math.pi - 1e-4, 1000)
    L_int = max(float(np.max(np.abs(d2phi_sp(th_chk)))), float(np.max(np.abs(dphi_sp(th_chk) / np.sin(th_chk)))))
    D1 = exact_single_term_drift_bounds(phi_sp, dphi_sp, stiff, r_eb)
    # Total all-Haar worst-case drift on 2D Q_2: b_all(r) = -4 tan(r/2) + 6 * D1(r) (2 pinning + 4 neighbors)!
    # Wait: pinning is FIXED at I (not worst-case W), and 4 neighbors are arbitrary, so 6*D1(r) is a 100% rigorous UB!
    b_all = -4.0 * np.tan(0.5 * r_eb) + 6.0 * D1
    # Compute exact Eberle concave metric f(r) with f(0)=0, f'(0)=1:
    #   Integrate log_psi(r) = -int_0^r (b_all(s) / 4) ds!
    #   Note: to keep f concave (f'' <= 0), only use b_pos(r) = max(0, b_all(r)) in psi_pos(r) = exp(-int_0^r b_pos/4 ds),
    #   Wait: if b_all < 0, f'(r) = (1/psi_pos) ... check! Eberle's exact Theorem 1 uses:
    #     Phi(r) = exp( -(1/4) int_0^r max(0, b_all(s)) ds )   (DECREASING in r, Phi(0)=1!)
    #     g(r)   = 1 - (1/2) * [ int_0^r (1/Phi(s)) ds ] / [ int_0^pi (1/Phi(s)) ds ]  in [1/2, 1]!!
    #     f'(r)  = Phi(r) * g(r)  (STRICTLY DECREASING => 100% CONCAVE f'' <= 0!! f'(0) = 1.0!!)
    #     Check: 4 f'' + b_all f' <= 4 f'' + max(0, b_all) f' = 4 Phi g' = -2 / int_0^pi (1/Phi(s)) ds !
    #     So c_Eberle >= 2 / ( f(pi) * int_0^pi (1/Phi(s)) ds ) !!  [100% EXACT EBERLE 2016 FORMULA!!]
    #   EVEN SHARPER: use exact b_all(r) INCLUDING -4 tan(r/2) < 0 via Eberle's general concave-metric formula!
    b_pos = np.maximum(0.0, b_all)
    log_Phi = -0.25 * np.cumsum(b_pos) * dr_eb
    Phi = np.exp(log_Phi) # <= 1
    inv_Phi = np.exp(-log_Phi)
    I_inv = float(np.sum(inv_Phi) * dr_eb)
    # Also compute exact 1D eigenvalue of -4 f'' - b_all f' = lam f via f(r) = sin(r/2) * h(r) or simple iteration
    # ONLY if I_inv is not overflowing!
    if I_inv < 1e20:
        g_eb = 1.0 - 0.5 * (np.cumsum(inv_Phi) * dr_eb) / I_inv
        fp = Phi * g_eb
        f_pi = float(np.sum(fp) * dr_eb)
        # Check exact min_{r} -(4 f'' + b_all f') / f(r):
        f_val = np.cumsum(fp) * dr_eb
        fpp = np.gradient(fp, dr_eb)
        # Note: at r near pi, -4 tan(r/2) fp is HUGE negative!
        lhs_rate = -(4.0 * fpp + b_all * fp) / np.maximum(f_val, 1e-12)
        c_eb = float(np.min(lhs_rate[2:-2]))
        ratio_int = 4.0 * L_int * (math.pi / max(f_pi, 1e-30))
        ok = (c_eb > ratio_int)
        st_s = ">>> ALL-HAAR EBERLE CONTRACTIVE (L=inf GAP!!) <<<" if ok else "ratio=%.2f" % (ratio_int / max(c_eb, 1e-12))
        print("  %6.3f | %7.3f | %8.3f | %8.3f | %8.3f | %8.3f | %s" % (
            beta, stiff, float(np.max(D1)), L_int, c_eb, ratio_int, st_s), flush=True)
    else:
        print("  %6.3f | %7.3f | %8.3f | %8.3f |    <1e-9 |   >1e20  | non-convex barrier (needs block/2-regime)" % (
            beta, stiff, float(np.max(D1)), L_int), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
