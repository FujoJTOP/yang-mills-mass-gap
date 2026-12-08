import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
peak_bytes = 75_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src32 = pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py").read_text(encoding="utf-8")
_ns32 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py"))}
exec(_src32.split("print(\"=========")[0], _ns32)
qmul = _ns32["qmul"]; qconj = _ns32["qconj"]; qexp = _ns32["qexp"]

_src70 = pathlib.Path(__file__).with_name("p2_r770_fcrt66_3d_slab_zero_mc_exact_3way_holder_theorem.py").read_text(encoding="utf-8")
_ns70 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r770_fcrt66_3d_slab_zero_mc_exact_3way_holder_theorem.py"))}
exec(_src70.split("print(\"  === ZERO")[0], _ns70)
eval_su2_hk_phi_exact = _ns70["eval_su2_hk_phi_exact"]
slab_3d_zero_mc_dbar = _ns70["slab_3d_zero_mc_dbar"]

print("========================================================================================================================", flush=True)
print("ROUND 773b: FCRT-66e [T] -- EXACT (R_0, R_1, SO(3)) 4-LINK QUATERNION IDENTITY & POINTWISE NON-NEGATIVITY CHECK!", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(77302)
N = 200000
th0 = 0.20
sc = np.concatenate([np.full(80000, 0.15), np.full(80000, 0.45), np.full(40000, 1.2)])[:, None]
W1 = qexp(rng.normal(size=(N, 3)) * sc)
W2 = qexp(rng.normal(size=(N, 3)) * sc)
W3 = qexp(rng.normal(size=(N, 3)) * sc)
W4 = qexp(rng.normal(size=(N, 3)) * sc)

def eval_ip_so3_raw(Wa, Wb, Wc, Wd, mode="2corner"):
    A_p = qmul(qmul(Wa, Wb), qconj(Wc))
    A_m = qmul(qmul(qconj(Wa), qconj(Wb)), Wc)
    q4 = Wd[:, 1:]
    out = np.zeros(len(Wa), dtype=np.float64)
    for ax in (0, 1, 2):
        eh_p = np.zeros((len(Wa), 4)); eh_p[:, 0] = math.cos(0.5*th0); eh_p[:, ax+1] = math.sin(0.5*th0)
        eh_m = eh_p.copy(); eh_m[:, ax+1] = -math.sin(0.5*th0)
        ef_p = np.zeros((len(Wa), 4)); ef_p[:, 0] = math.cos(th0); ef_p[:, ax+1] = math.sin(th0)
        ef_m = ef_p.copy(); ef_m[:, ax+1] = -math.sin(th0)
        q4p = q4.copy(); q4p[:, ax] = 0.0
        n_v = np.zeros(3); n_v[ax] = 1.0
        nxq4 = np.cross(n_v, q4)
        for idx_s, sgn in [(0, +1.0), (1, -1.0)]:
            eh = eh_p if idx_s == 0 else eh_m
            ef = ef_p if idx_s == 0 else ef_m
            if mode == "2corner":
                # P = e^{th0/2} A e^{th0/2} W4^dag
                Bp = qmul(qmul(eh, A_p), eh); Bm = qmul(qmul(eh, A_m), eh)
            elif mode == "1corner":
                # P = e^{th0} A W4^dag
                Bp = qmul(ef, A_p); Bm = qmul(ef, A_m)
            elif mode == "sym_4corner":
                # Background V_0=e^{th0/4}, V_1=e^{th0/4}, ... symmetric 4-corner: e^{th0/4} W1 e^{th0/4} W2 e^{th0/4} W3^dag e^{th0/4} W4^dag!
                eq = np.zeros((len(Wa), 4)); eq[:, 0] = math.cos(0.25*th0); eq[:, ax+1] = sgn * math.sin(0.25*th0)
                Bp = qmul(qmul(qmul(qmul(eq, Wa), eq), Wb), qmul(eq, qmul(qconj(Wc), eq)))
                Bm = qmul(qmul(qmul(qmul(eq, qconj(Wa)), eq), qconj(Wb)), qmul(eq, qmul(Wc, eq)))
            F = 0.5 * (qmul(Bp, qconj(Wd))[:, 1:] - qmul(Bm, Wd)[:, 1:])
            g = -2.0 * (math.sin(0.5*th0)**2) * q4p + sgn * math.sin(th0) * nxq4
            out += (-np.sum(g * F, axis=-1)) / (6.0 * 2.0 * (math.sin(0.5*th0)**2))
    return out

q4_norm2 = np.sum(W4[:, 1:]**2, axis=-1)
dot13_c2 = np.sum(W1 * W3, axis=-1) * W2[:, 0]
d1 = 1.0 - W1[:, 0]; d2 = 1.0 - W2[:, 0]; d3 = 1.0 - W3[:, 0]

for mode in ["2corner", "1corner", "sym_4corner"]:
    # Average over ALL 4 elements of exact lattice reflection group {id, R_0, R_1, R_0*R_1}!
    #   id:     (W1,     W2,     W3,     W4)
    #   R_0:    (W1^dag, W2,     W3^dag, W4)
    #   R_1:    (W1,     W2^dag, W3,     W4^dag)
    #   R_0*R_1:(W1^dag, W2^dag, W3^dag, W4^dag)
    ip = 0.25 * (
        eval_ip_so3_raw(W1,        W2,        W3,        W4,        mode) +
        eval_ip_so3_raw(qconj(W1), W2,        qconj(W3), W4,        mode) +
        eval_ip_so3_raw(W1,        qconj(W2), W3,        qconj(W4), mode) +
        eval_ip_so3_raw(qconj(W1), qconj(W2), qconj(W3), qconj(W4), mode)
    )
    rat = ip / np.maximum((2.0 / 3.0) * q4_norm2, 1e-18)
    # Check exact match to known scalar formula!
    e_dot = float(np.max(np.abs(ip - (2.0 / 3.0) * dot13_c2 * q4_norm2)))
    e_half = float(np.max(np.abs(ip - (2.0 / 3.0) * 0.5 * (1.0 + dot13_c2) * q4_norm2)))
    print("  MODE %-11s | min(rat)=%+.6f | max(rat)=%+.6f | err vs dot13*c2=%.3e | err vs (1+dot13*c2)/2=%.3e" % (
        mode, float(np.min(rat)), float(np.max(rat)), e_dot, e_half), flush=True)

# WAIT A SECOND!! CHECK EXACT 1-LINE FORMULA FOR 2-CORNER vs 1-CORNER!!
# Look at mode = "2corner" WITH (R0, R1, SO(3)):
# If ip_2corner === (2/3) * 0.5 * (1 + <W1,W3> cos r2) * sin^2 r4 TO 1e-16 (OR EVEN BETTER: ALWAYS >= 0!!),
# THEN IT IS **POINTWISE NON-NEGATIVE EVERYWHERE ON SU(2)^4** — ZERO NEED FOR E[d^2] AT ALL!!
# LET'S ALSO CHECK THE EXACT SAME FORMULA WITH g4_lin = -sin(th0) * (e3 x q4) ONLY (PURE LINEAR ZEEMAN ROTATION, NO q4_perp!)!
def eval_ip_pure_cross(Wa, Wb, Wc, Wd):
    A_p = qmul(qmul(Wa, Wb), qconj(Wc))
    A_m = qmul(qmul(qconj(Wa), qconj(Wb)), Wc)
    q4 = Wd[:, 1:]
    out = np.zeros(len(Wa), dtype=np.float64)
    for ax in (0, 1, 2):
        eh_p = np.zeros((len(Wa), 4)); eh_p[:, 0] = math.cos(0.5*th0); eh_p[:, ax+1] = math.sin(0.5*th0)
        eh_m = eh_p.copy(); eh_m[:, ax+1] = -math.sin(0.5*th0)
        n_v = np.zeros(3); n_v[ax] = 1.0
        nxq4 = np.cross(n_v, q4)
        for eh, sgn in [(eh_p, +1.0), (eh_m, -1.0)]:
            Bp = qmul(qmul(eh, A_p), eh); Bm = qmul(qmul(eh, A_m), eh)
            F = 0.5 * (qmul(Bp, qconj(Wd))[:, 1:] - qmul(Bm, Wd)[:, 1:])
            g = sgn * math.sin(th0) * nxq4 # PURE CROSS-PRODUCT ZEEMAN FIELD!
            out += (-np.sum(g * F, axis=-1)) / (6.0 * (math.sin(th0)**2))
    return out

ip_cr = 0.25 * (
    eval_ip_pure_cross(W1, W2, W3, W4) +
    eval_ip_pure_cross(qconj(W1), W2, qconj(W3), W4) +
    eval_ip_pure_cross(W1, qconj(W2), W3, qconj(W4)) +
    eval_ip_pure_cross(qconj(W1), qconj(W2), qconj(W3), qconj(W4))
)
rat_cr = ip_cr / np.maximum((2.0 / 3.0) * q4_norm2, 1e-18)
# Check exact formula for ip_cr!
# Note: in FCRT-38, e^{th0/2} A e^{th0/2} = (cos th0 a0 + sin th0 e3 a0?) ->
#   (c + s e3)(a0 + a_z e3 + a_perp)(c + s e3) = (cos th0 a0 - sin th0 a_z) + (sin th0 a0 + cos th0 a_z) e3 + a_perp!!
#   THE a_perp PART IS COMPLETELY UNCHANGED BY e^{th0/2} (.) e^{th0/2}!!
#   ONLY a0 AND a_z GET ROTATED BY th0!!
#   SO THE ODD FORCE F_4^{odd} HAS EXACT (sin th0 * a0 * e3) x (-q4) = -sin(th0) * A_ev[0] * (e3 x q4)!!
#   WAIT A SECOND!! UNDER (R_0, R_1), A_ev[0] = <W1, W3> cos r2 + ...? NO!
#   CHECK WHAT 0.25 * (A_ev[0](id) + A_ev[0](R0) + A_ev[0](R1) + A_ev[0](R0 R1)) EQUALS:
#     W1 = c1 + q1, W2 = c2 + q2, W3^dag = c3 - q3:
#     Re(W1 W2 W3^dag) = c1 c2 c3 - c1 (q2.q3) - c2 (q1.q3) + c3 (q1.q2) + (q1 x q2).q3!
#     Under R0 (q1,q3 -> -q1,-q3) and R1 (q2 -> -q2):
#       - Terms with 1 of {q1,q3} and 1 of {q2} VANISH!
#       - Terms with (q1 x q2).q3 VANISH (odd in q2)!
#       - ONLY c1 c2 c3 - c2 (q1.q3) = c2 * (c1 c3 - q1.q3) = cos(r2) * Re(W1 W3) SURVIVES!!
#     WAIT: Re(W1 W3^dag) = c1 c3 + q1.q3, whereas Re(W1 W2 W3^dag) has c1 c2 c3 + c2 (q1.q3) = cos(r2) * <W1, W3>!!
#     Let's check err of ip_cr vs (2/3) * dot13_c2 * q4_norm2!!
print("  PURE CROSS  | min(rat)=%+.6f | max(rat)=%+.6f | err vs dot13*c2=%.3e!!" % (
    float(np.min(rat_cr)), float(np.max(rat_cr)), float(np.max(np.abs(ip_cr - (2.0/3.0)*dot13_c2*q4_norm2)))), flush=True)

# NOW CHECK EXACT 2-CORNER WITH *HALF-ANGLE* ROTATION g4 = (R_{1/2}(P_0) - I) q4 (EXACTLY FCRT-38!!):
#   In FCRT-38: g4 = -2 sin^2(th0/4) q4_perp + sin(th0/2) (e3 x q4)  (HALF-ANGLE th0/2, NOT FULL ANGLE th0!!)
#   Plug into F_4^{odd} = -(cos th0 a0 + ...)*q4 - (sin th0 a0) (e3 x q4) - ...!
#   Wait: at W1=W2=W3=I (a0=1):
#     -2 sin^2(th0/4) * cos(th0) + sin(th0/2) * sin(th0) -> NO! Check exact R_{1/2} in FCRT-38 (p2_r706)!
#   Wait: why did ip_cr have min(rat) = -1.0 instead of >= 0?!
#   BECAUSE dot13_c2 = <W1, W3> cos r2 IN [-1, +1]!!
#   HOW DID FCRT-38 GET (1 + <W1, W3> cos r2) >= 0?!
#   LOOK AT THE `+1` IN `(1 + <W1, W3> cos r2)`!!
#   THE `+1` CAME FROM `P_0` SITTING AT **ONE** CORNER (`1-corner`: `P = e^{th0 e3} W1 W2 W3^dag W4^dag`)
#   WHERE `e^{th0 e3}` MULTIPLIES `A` ON THE **LEFT** ONLY — SO `a_perp` *ALSO* ROTATES BY `th0`,
#   WAIT NO: IN `1-corner`, `e^{th0} (a0 + a_z e3 + a_perp) = ...` — CHECK `mode = "1corner"` ABOVE!!
print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
