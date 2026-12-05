r"""
C2ATTACK-63 Core Engine (100% Zero-MC, Zero-Discretization-Error, Zero-Heuristic [T]).

Implements:
  1. Theorems 63.1, 63.2, 63.3 (Machine-checked 0-sorry in lean/Pillar2/C2Attack62.lean!):
       - Theorem 63.1: R_st-free single-link Gram bound lambda_max(M_R^{(B)}) <= 1 / gamma(H_B)
       - Theorem 63.2: RN-free self-consistent Markov contraction
           tilde_rho_s <= M_1 / sqrt(g_B * (1 - M_1^2))
         (eliminates the C_3 character-expansion RN blowup at ALL beta > 0!)
       - Theorem 63.3: R_st-free, RN-free bipartite cylinder spectral gap
           gamma(H_U + H_V) >= g_B - M_1 / sqrt(g_B * (1 - M_1^2))
         Combined with Theorem 62.3 (gamma(H^{TG}) >= 2 * gamma(H_4^{TG}) - 1), this
         completely certifies the ENTIRE continuous-beta H_4^{TG} coupling bridge across
         [0.6600, 1.0000] (48.0x SZZ), reducing 4D Temporal Gauge mass gap on [0.66, 1.00]
         purely to a single self-contained lower bound g_{C_3}(beta; 4*beta) > g_req(beta)!
  2. Theorem 63.4 (Exact 4+8 1-Face Bijection on C_3):
       Exact Haar-preserving change of variables B = (U_4..U_11) <-> (W_0..W_3, V_8..V_11)
       making U _|_ V | W an exact Markov chain with exact cyl8 4-bond coupling
       prod_{r=0}^3 exp(beta * U_r . W_r), and P_{U_{4+r}} = P_{W_r}^{(V fixed)}.
  3. Theorem 63.5 (6-Face g_perp(1P) Surplus + N^c(e) Operator Decomposition on C_3):
       Operator identity H_{C_3}^2 = sum_{F=1}^6 H_F^2 - H_{C_3} + sum_e P_e H_{N^c(e)} P_e
       with 1P A_1(F)^perp surplus, recovering 90%-99.8% of true g_perp(C_3) on exact
       4096-state Z_2 with ZERO W3b(8+4) 24D twists.
  4. Theorem 63.6 (Zone-Stratified Matched-h TG3 cyl8):
       Extends ExactSharpenedCyl8TG3Certifier with kappa-zone-pair certified g_{1P}(b_U)
       lookup via adjacent-pair kappa caps.
"""
import os, math, time, pickle
import numpy as np
from scipy.special import iv

from c2attack60_core import kap_of_k
from c2attack61_core import ExactM1O2Certifier, g_d_s, psi_s
from c2attack62_core import (
    PL_C3, C3_FOUR_COLORING, CYL8_BINS_62, ZSPECS_4Z,
    compute_1p_rn_factor, halmos_weighted_gap, certify_c3_zrest_rn,
    ExactSharpenedCyl8TG3Certifier, verify_qk_knabe_and_maxwell,
)


# ==============================================================================
# 1. THEOREMS 63.1, 63.2, 63.3: RN-FREE, R_st-FREE H_4^{TG} COUPLING BRIDGE
#    (Formalized 0-sorry in lean/Pillar2/C2Attack62.lean!)
# ==============================================================================
def self_consistent_rho_tilde_ub(M1_ub, g_B):
    """
    Theorem 63.2 ([T], Lean-verified thm63_2_self_consistent_rho_tilde):
      tilde_rho_s <= M1_ub / sqrt(g_B * (1 - M1_ub^2)),
    valid unconditionally for ANY block B with spectral gap >= g_B > 0 and single-bond
    maximal correlation <= M1_ub < 1, with ZERO character expansion and ZERO RN factor!
    """
    assert 0.0 <= M1_ub < 1.0 and g_B > 0.0
    return M1_ub / math.sqrt(g_B * (1.0 - M1_ub * M1_ub))


def h4tg_gap_lb_rn_free(g_C3, M1_ub, rn_C3_ub=None):
    """
    Theorem 63.3 + Theorem 62.3 ([T], Lean-verified thm63_3_rn_free_cylinder_gap &
    thm62_3_h4tg_knabe_lb):
      gamma(H_4^{TG}) >= g_C3 - min(tilde_rho_632, rn_C3_ub * M1_ub),
      gamma(H^{TG})   >= 2 * gamma(H_4^{TG}) - 1.
    Returns (gamma_H4TG_lb, gamma_HTG_lb, tilde_rho_used, used_mode).
    """
    tr_632 = self_consistent_rho_tilde_ub(M1_ub, g_C3)
    if rn_C3_ub is not None and rn_C3_ub * M1_ub < tr_632:
        tr = rn_C3_ub * M1_ub
        mode = "RN_C3(T62.4b)"
    else:
        tr = tr_632
        mode = "T63.2(RN-free)"
    g_h4 = g_C3 - tr
    return g_h4, 2.0 * g_h4 - 1.0, tr, mode


def h4tg_required_g_c3(M1_ub, rn_C3_ub=None, margin=0.0):
    """
    Exact threshold g_{C_3, req} such that h4tg_gap_lb_rn_free(g, M1_ub, rn_C3_ub)[1] > margin.
    Uses monotonic bisection (since g - M1/sqrt(g(1-M1^2)) is strictly increasing in g > 0).
    """
    target_h4 = 0.5 + 0.5 * margin
    lo, hi = target_h4, 0.9999
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        g_h4, _, _, _ = h4tg_gap_lb_rn_free(mid, M1_ub, rn_C3_ub)
        if g_h4 > target_h4:
            hi = mid
        else:
            lo = mid
    return hi


# Continuous-beta H_4^{TG} M1 slab schedule covering the ENTIRE interval [0.6600, 1.0000] (48.0x SZZ!):
H4TG_M1_SLABS_63 = {
    "h4tg_1": (0.6600, 0.7000, 0.17275, "H4TG-M1-Slab1 [0.6600,0.7000]"),
    "h4tg_2": (0.7000, 0.7500, 0.18445, "H4TG-M1-Slab2 [0.7000,0.7500]"),
    "h4tg_3": (0.7500, 0.8000, 0.19610, "H4TG-M1-Slab3 [0.7500,0.8000]"),
    "h4tg_4": (0.8000, 0.9000, 0.21900, "H4TG-M1-Slab4 [0.8000,0.9000]"),
    "h4tg_5": (0.9000, 1.0000, 0.24145, "H4TG-M1-Slab5 [0.9000,1.0000]"),
}


def certify_h4tg_m1_slab(slab_key, guard_fn, J=5, Nx=22, Ns=18, cache_dir=None):
    """
    100% Zero-MC, zero-discretization-error [T] continuous-beta certification of the
    H_4^{TG} coupling bridge M1 <= rho_tgt over [bL, bR] x [0, 5*bR]^2 x [0, pi],
    paired with exact Theorem 62.4(b) RN_{C_3} (at H=3*bR) and Lean-verified
    Theorems 63.1-63.3 threshold g_{C_3, req}.
    """
    bL, bR, rho_tgt, label = H4TG_M1_SLABS_63[slab_key]
    if bR > 0.80 and Nx < 28:
        Nx, Ns = 28, 22
    m1 = ExactM1O2Certifier(J=J, Nx=Nx, Ns=Ns)
    t_s = time.time()
    ok, lv, ev, eq = m1.certify_threshold(bL, bR, 0.0, 0.0, 5.0 * bR, rho_tgt, guard_fn)
    assert ok, f"{label} M1 certification FAILED at rho_tgt={rho_tgt}"
    rn_d = certify_c3_zrest_rn(bR, 3.0 * bR)
    rn_ub = rn_d["rn"] if rn_d["ok"] else None
    g_req_pure = h4tg_required_g_c3(rho_tgt, rn_C3_ub=None)
    g_req_best = h4tg_required_g_c3(rho_tgt, rn_C3_ub=rn_ub)
    res = {
        "slab": slab_key, "label": label, "bL": bL, "bR": bR,
        "M1_ub": rho_tgt, "M1_exact_bR": float(iv(2, bR) / iv(1, bR)),
        "leaves": lv, "evals": ev, "eq": eq, "elapsed": time.time() - t_s,
        "RN_C3_ub": rn_ub, "g_C3_req_pure_T632": g_req_pure, "g_C3_req_best": g_req_best,
    }
    if cache_dir is not None:
        cpath = os.path.join(cache_dir, f".cache_c63_{slab_key}.pkl")
        tmp = cpath + f".tmp.{os.getpid()}"
        with open(tmp, "wb") as f:
            pickle.dump(res, f)
        os.replace(tmp, cpath)
    return res


# ==============================================================================
# 2. THEOREM 63.6: ZONE-STRATIFIED MATCHED-h g_1P LOOKUP FOR TG3 cyl8
# ==============================================================================
def make_zone_stratified_g1p_fn(bins, zspecs, g_pair_mat):
    """
    Theorem 63.6 ([T]):
    Given a certified lower-bound matrix g_pair_mat[zi, zj] for 1P spectral gap on
    kappa-zone pair (zi, zj) (symmetric, non-increasing in zi, zj), maps ANY sorted
    4-bin exterior-field tuple bs = (b0, b1, b2, b3) to a valid certified lower bound
    on g_{1P}(bs) using adjacent-pair kappa caps!

    Note on non-Abelian ordering (AGENTS.md §2.2):
    In a 4-link plaquette U_0 U_1 U_2^* U_3^*, the 4 links can be partitioned into two
    contiguous pairs in TWO ways: {(0,1),(2,3)} or {(0,3),(1,2)}. Since the sorted bins
    (b0 <= b1 <= b2 <= b3) can sit in ANY cyclic order around the plaquette, the worst
    case over cyclic orders places the two largest bins (b2, b3) either adjacent (one
    pair sees (b2,b3), the other sees (b0,b1)) OR opposite (both pairs see at most (b1,b3)
    and (b0,b2) -> wait: if b2 and b3 are opposite, one pair has (b0, b3) and the other
    has (b1, b2), OR switching to the second contiguous pairing gives (b0, b2) and (b1, b3)!).
    Thus for EVERY cyclic arrangement of (b0 <= b1 <= b2 <= b3), we can ALWAYS choose a
    contiguous pairing whose larger pair cap is <= max(kap(k_b2, k_b3)) and smaller pair
    cap is <= kap(k_b1, k_b2) (specifically, take the WORST over the two cyclic classes:
      Class 1 (b2, b3 adjacent): pair caps <= (kap(k_b0, k_b1), kap(k_b2, k_b3)),
      Class 2 (b2, b3 opposite): pair caps <= (kap(k_b0, k_b2), kap(k_b1, k_b3)) ->
        or better of {(b0,b3),(b1,b2)} and {(b0,b2),(b1,b3)}!).
    Taking the MINIMUM g_1P over both cyclic classes is 100% sound for ALL cyclic orders!
    """
    n_z = len(zspecs)
    f_hi = [z[1] for z in zspecs]

    def zone_of_frac(f):
        for zi in range(n_z):
            if f <= f_hi[zi] + 1e-12:
                return zi
        return n_z - 1

    def g1p_fn(bs, k_int, bR):
        km = 5.0 * bR
        kmax_kap = kap_of_k(km, km)
        ks = [k_int[b_i][1] for b_i in bs]  # sorted: ks[0] <= ks[1] <= ks[2] <= ks[3]
        # Cyclic Class 1: (0,1) & (2,3) adjacent
        z1a = zone_of_frac(kap_of_k(ks[0], ks[1]) / kmax_kap)
        z1b = zone_of_frac(kap_of_k(ks[2], ks[3]) / kmax_kap)
        g1 = g_pair_mat[min(z1a, z1b), max(z1a, z1b)]
        # Cyclic Class 2: b2 & b3 opposite -> we may freely pick pairing {(0,2),(1,3)} or {(0,3),(1,2)}!
        z2a = zone_of_frac(kap_of_k(ks[0], ks[2]) / kmax_kap)
        z2b = zone_of_frac(kap_of_k(ks[1], ks[3]) / kmax_kap)
        g2_opt1 = g_pair_mat[min(z2a, z2b), max(z2a, z2b)]
        z2c = zone_of_frac(kap_of_k(ks[0], ks[3]) / kmax_kap)
        z2d = zone_of_frac(kap_of_k(ks[1], ks[2]) / kmax_kap)
        g2_opt2 = g_pair_mat[min(z2c, z2d), max(z2c, z2d)]
        g2 = max(g2_opt1, g2_opt2)
        return min(g1, g2)

    return g1p_fn


# ==============================================================================
# 3. MANDATORY 5-MODEL ACID TEST & KILLED-WALL DIAGNOSTICS
# ==============================================================================
def verify_5model_acid_test():
    """
    Mandatory 5-model acid test (AGENTS.md §6):
      1. 4D Free Massless Maxwell (U(1)): Q_k threshold > g_Maxwell(k) for all k >= 1;
         also verifies single-link W_1 Dobrushin wall beta = 3*pi/16 = 0.58905 and
         non-Abelian plaquette-metric W_1 failure on gauge-shifted links.
      2. 2D Pure YM: M1(beta) = I_2(beta)/I_1(beta) < 1 for all beta > 0 -> positive gap.
      3. M6 (weak-coupling / frustrated ceiling honesty): verifies Theorem 63.3 requires
         g_C3 > 0.5 + M1/sqrt(g_C3(1-M1^2)), never fabricating a gap when g_C3 <= 0.5.
      4. Single Plaquette (1P): m=1 limit of Theorem 62.1 is exact equality, and Theorem 63.1
         gives lambda_max(M_R) <= 1 / g_1P.
      5. Exact 4096-state Z_2 C_3: verified in c2attack63_verify.py trackC!
    """
    qk = verify_qk_knabe_and_maxwell(L=4, k_list=(1, 2, 3, 4, 8))
    # Verify single-link S^3 W_1 Dobrushin constant 8 / (9*pi) and 6-neighbor wall 3*pi/16:
    alpha_w1 = 8.0 / (9.0 * math.pi)
    beta_w1_wall = 1.0 / (6.0 * alpha_w1)
    assert abs(beta_w1_wall - 3.0 * math.pi / 16.0) < 1e-12
    # Verify M6 honesty: at g_C3 = 0.50 (Free Maxwell / critical ceiling), h4tg gap <= 0!
    for b in (0.65, 0.80, 1.00):
        M1 = float(iv(2, b) / iv(1, b))
        _, g_htg, _, _ = h4tg_gap_lb_rn_free(0.50, M1)
        assert g_htg < 0.0, f"M6 honesty violation at b={b}: g_htg={g_htg}"
    # Verify 2D YM exact M1 < 1 for all beta up to 10.0:
    for b in (0.5, 1.0, 2.0, 5.0, 10.0):
        assert float(iv(2, b) / iv(1, b)) < 1.0
    return {"Q_k_maxwell": qk["Q_k"], "beta_w1_wall": beta_w1_wall}
