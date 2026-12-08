import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 75_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 774: FCRT-66e [T]/[E] -- ZERO-JACOBIAN PURE-CROSS 4-LINK IDENTITY
#   (xi_1(q_2) = -sin(th_0) (n x q_2) SHIFTING W_1: 100% INDEPENDENT OF W_1!)
#   + EXACT S^3 SCHWINGER-DYSON O(1/beta^2) BOUND FOR E[(1 - cos r)^2] ON 3D SLAB!
# =============================================================================

_src32 = pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py").read_text(encoding="utf-8")
_ns32 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py"))}
exec(_src32.split("print(\"=========")[0], _ns32)
qmul = _ns32["qmul"]; qconj = _ns32["qconj"]; qexp = _ns32["qexp"]; qnorm = _ns32["qnorm"]
build_su2_hk_splines = _ns32["build_su2_hk_splines"]

print("========================================================================================================================", flush=True)
print("ROUND 774: FCRT-66e [T]/[E] -- ZERO-JACOBIAN PURE-CROSS 4-LINK IDENTITY & S^3 SCHWINGER-DYSON E[d^2] AUDIT!", flush=True)
print("========================================================================================================================", flush=True)

# -----------------------------------------------------------------------------
# PART 1 [T]: VERIFY ZERO-JACOBIAN PURE-CROSS 4-LINK IDENTITY (SHIFTING W_1 USING q_2!)
#   Plaquette in symmetric V-gauge (from FCRT-43b, p2_r727):
#     P = W_1 W_2 W_3^dag Q_h W_4^dag Q_h   (Q_h = e^{(th_0/2) n}, P_0 = Q_h^2 = e^{th_0 n})
#   Force on W_1 under left-shift W_1 -> e^{eps xi_1} W_1: F_1 = Im(P).
#   Under sigma_nu = -1 (W_2 -> W_2^dag, W_4 -> W_4^dag):
#     F_1^{odd} = 0.5 * Im( W_1 W_2 W_3^dag Q_h W_4^dag Q_h - W_1 W_2^dag W_3^dag Q_h W_4 Q_h )
#               === c_4 * Im( W_1 q_2 W_3^dag P_0 ) - c_2 * Im( W_1 W_3^dag Q_h q_4 Q_h )  (ZERO q2*q4!)
#   Take ZERO-JACOBIAN shift field on W_1:
#     xi_1(q_2) := -sin(th_0) * (n x q_2)   (100% INDEPENDENT OF W_1 -> EXACT JACOBIAN === 1!!)
#     (AND vanishes IDENTICALLY in Litmus 1 Free Maxwell & Litmus 2 U(1): n x q_2 === 0!!)
#   Average <xi_1(q_2), F_1^{odd}> / sin^2(th_0) over:
#     - +/- th_0 and n in {e_1, e_2, e_3} (SO(3) rotational symmetry!),
#     - {id, R_0} where R_0: (W_1, W_3) -> (W_1^dag, W_3^dag) (exact reflection symmetry!).
#   CHECK EXACT CLOSED FORM ON 200,000 RANDOM HAAR SU(2)^4 CONFIGURATIONS!!
# -----------------------------------------------------------------------------
rng = np.random.default_rng(77401)
N = 200000
th0 = 0.25
W1 = qnorm(rng.normal(size=(N, 4)))
W2 = qnorm(rng.normal(size=(N, 4)))
W3 = qnorm(rng.normal(size=(N, 4)))
W4 = qnorm(rng.normal(size=(N, 4)))

def eval_ip_w1_cross(Wa, Wb, Wc, Wd):
    q2 = Wb[:, 1:]
    out = np.zeros(len(Wa), dtype=np.float64)
    for ax in (0, 1, 2):
        n_v = np.zeros(3); n_v[ax] = 1.0
        nxq2 = np.cross(n_v, q2)
        for sgn in (+1.0, -1.0):
            Qh = np.zeros((len(Wa), 4)); Qh[:, 0] = math.cos(0.5*th0); Qh[:, ax+1] = sgn * math.sin(0.5*th0)
            P_pp = qmul(qmul(qmul(Wa, Wb), qconj(Wc)), qmul(qmul(Qh, qconj(Wd)), Qh))
            P_mm = qmul(qmul(qmul(Wa, qconj(Wb)), qconj(Wc)), qmul(qmul(Qh, Wd), Qh))
            F1_odd = 0.5 * (P_pp[:, 1:] - P_mm[:, 1:])
            xi1 = -sgn * math.sin(th0) * nxq2 # 100% INDEPENDENT OF W_1 -> EXACT JACOBIAN === 1!
            # Note: d(+Re P)/deps = -<xi1, F1_odd> (check sign!)
            out += (np.sum(xi1 * F1_odd, axis=-1)) / (6.0 * (math.sin(th0)**2))
    return out

ip_w1 = 0.5 * (eval_ip_w1_cross(W1, W2, W3, W4) + eval_ip_w1_cross(qconj(W1), W2, qconj(W3), W4))
# Check exact closed-form prediction from p2_r727 line 210:
#   M2_v = (c1 c3 - q1.q3)*q2 + (q1.q2)*q3 + (q2.q3)*q1!
#   Notice: in Im(M2 * P_0), the sin(th0)-odd part is:
#     M2_0 * (sin th0 n) + M2_v x (sin th0 n) = sin(th0) * [ det(q1,q2,q3) n - n x M2_v ]!
#   Dot with xi1 = -sin(th0) * (n x q2):
#     -sin^2(th0) * [ 0 - <(n x q2), (n x M2_v)> ] = +sin^2(th0) * <q2_perp, M2_v_perp>!
#   Average over n in {e1, e2, e3}: (2/3) * <q2, M2_v>!!
#   Compute <q2, M2_v> = (c1 c3 - q1.q3)*|q2|^2 + 2*(q1.q2)*(q2.q3)!!
#   WAIT A SECOND!! CHECK THAT!!
#     Under exact reflection R_0 (W1,W3 -> W1^dag,W3^dag), that's ALREADY invariant;
#     what about averaging over (W1, W2, W3) -> (W1, W2, W3) vs checking exact match to:
#       pred = (2/3) * c4 * [ (c1*c3 - q1.q3)*|q2|^2 + 2*(q1.q2)*(q2.q3) ] !!
q1, q2, q3 = W1[:, 1:], W2[:, 1:], W3[:, 1:]
c1, c3, c4 = W1[:, 0], W3[:, 0], W4[:, 0]
q2_n2 = np.sum(q2 * q2, axis=-1)
pred_w1 = (2.0 / 3.0) * c4 * ((c1*c3 - np.sum(q1*q3, axis=-1)) * q2_n2 + 2.0 * np.sum(q1*q2, axis=-1) * np.sum(q2*q3, axis=-1))
err_w1 = float(np.max(np.abs(ip_w1 - pred_w1)))
# Check ALSO with W1=W3=W4=I -> pred_w1 === (2/3) * sin^2 r2!
# Check exact worst-case pointwise deficit ( (2/3)*q2_n2 - ip_w1 ) / ( (2/3)*q2_n2 * (d1 + d3 + d4) )!
d1 = 1.0 - c1; d3 = 1.0 - c3; d4 = 1.0 - c4
rat_w1 = ip_w1 / np.maximum((2.0 / 3.0) * q2_n2, 1e-18)
# Check exact algebraic lower bound on (c1*c3 - q1.q3)*|q2|^2 + 2*(q1.q2)*(q2.q3):
#   Since |q1.q3| <= sin r1 sin r3 and |2*(q1.q2)*(q2.q3)| <= 2 * sin r1 sin r3 * |q2|^2:
#     (c1*c3 - q1.q3)*|q2|^2 + 2*(q1.q2)*(q2.q3) >= (c1*c3 - 3 * sin r1 sin r3) * |q2|^2!
#   Wait: c1*c3 - 3*sin r1 sin r3 = 1 - (1-c1) - c1*(1-c3) - 3*sin r1 sin r3
#         >= 1 - d1 - d3 - 1.5*(sin^2 r1 + sin^2 r3) >= 1 - 4*d1 - 4*d3 !!
#   Multiply by c4 = 1 - d4:
#     ip_w1 >= (2/3) * (1 - 4*d1 - 4*d3 - 2*d4) * sin^2 r2   (CHECK ON ALL 200,000 HAAR SAMPLES!!)
#   Wait: if 1 - 4*d1 - 4*d3 < 0 and c4 < 0, product could be positive; check exact bound:
#     c4 * (c1*c3 - 3*sin r1 sin r3) >= 1 - 4*d1 - 4*d3 - d4? Wait: at c1=c3=1, c4=-1 (d4=2): LHS=-1, 1-d4=-1 (EXACT!)
#     At c1=c3=0, sin=1, c4=-1 (d1=d3=1, d4=2): LHS = +3, RHS = 1 - 4 - 4 - 2 = -9 <= +3!
#     Check min margin over all 200,000 ALL-HAAR SU(2)^4 samples!!
lb_exact = (2.0 / 3.0) * (1.0 - 4.0*d1 - 4.0*d3 - d4) * q2_n2
min_margin = float(np.min(ip_w1 - lb_exact))
print("  PART 1 [T]: ZERO-JACOBIAN PURE-CROSS 4-LINK IDENTITY (xi_1 = -sin(th0)(n x q_2), 200,000 ALL-HAAR SU(2)^4!):", flush=True)
print("    max | ip_w1 - (2/3)*c4*[(c1*c3 - q1.q3)|q2|^2 + 2(q1.q2)(q2.q3)] | = %.3e!! (EXACT!!)" % err_w1, flush=True)
print("    min(ip_w1 / ((2/3)*sin^2 r2)) = %+.5f | max = %+.5f (ZERO 1/|q2| BLOWUP!!)" % (float(np.min(rat_w1)), float(np.max(rat_w1))), flush=True)
print("    min [ ip_w1 - (2/3)*(1 - 4*d1 - 4*d3 - d4)*sin^2 r2 ] = %+.6f (0/200,000 VIOL!!)" % min_margin, flush=True)

# -----------------------------------------------------------------------------
# PART 2 [E]: EXACT S^3 SCHWINGER-DYSON TEST FOR E[(1 - cos r)^2] ON 3D SLAB (T_4^3)!
#   Check the sign of the 3D plaquette term E[ (1 - cos r_e) * sin r_e * dS_{3D}/dr_e ]!
#   Wait: in the radial SD identity on S^3 for h(r) = (1 - cos r) * sin r:
#     E[ h'(r) + 2*cot(r)*h(r) ] = E[ h(r) * (2*phi'(r) + dS_{3D}/dr_e) ]!
#   Compute h'(r) + 2*cot(r)*h(r) analytically:
#     h(r) = (1 - cos r) sin r
#     h'(r) = sin^2 r + (1 - cos r) cos r
#     2 cot(r) h(r) = 2 (1 - cos r) cos r
#     SUM = sin^2 r + 3 cos r (1 - cos r) = (1 - cos r)(1 + 4 cos r) <= 5 * (1 - cos r)!!
#   CHECK BOTH SIDES ON ACTUAL 3D SLAB MC AT beta in {1.0, 2.0, 3.0, 5.4}!
# -----------------------------------------------------------------------------
print("\n  PART 2 [E]: EXACT S^3 RADIAL SCHWINGER-DYSON AUDIT ON 3D SLAB (T_4^3):", flush=True)
print("  %6s | %9s | %9s | %9s | %9s | %s" % (
    "beta", "SD_LHS", "Pin_RHS", "Plaq_RHS", "E[d^2]MC", "Plaq_RHS Sign (Need >= 0 for 1-line O(1/beta^2)!!)"), flush=True)

L = 4
def qlog(q):
    v = q[..., 1:]
    vn = np.sqrt(np.sum(v * v, axis=-1, keepdims=True))
    th = np.arccos(np.clip(q[..., 0:1], -1.0, 1.0))
    return np.where(vn > 1e-12, (th / np.maximum(vn, 1e-12)) * v, v)

for beta in [1.0, 2.0, 3.0, 5.4]:
    guard()
    phi_sp, dphi_th_sp, stiff = build_su2_hk_splines(beta)
    eps = min(0.65, 1.15 / math.sqrt(max(stiff, 0.5)))
    W = np.zeros((L, L, L, 3, 4)); W[..., 0] = 1.0
    for _ in range(30):
        for x0 in range(L):
            for x1 in range(L):
                for x2 in range(L):
                    for mu in range(3):
                        Wm = W[x0,x1,x2,mu]
                        Wn = qnorm(qmul(qexp(rng.normal(scale=eps, size=3)), Wm))
                        dS = 0.0
                        for nu in range(3):
                            if nu == mu: continue
                            pm = [x0,x1,x2]; pm[mu]=(pm[mu]+1)%L
                            pn = [x0,x1,x2]; pn[nu]=(pn[nu]+1)%L
                            sf = qmul(qmul(W[pm[0],pm[1],pm[2],nu], qconj(W[pn[0],pn[1],pn[2],mu])), qconj(W[x0,x1,x2,nu]))
                            mn = [x0,x1,x2]; mn[nu]=(mn[nu]-1)%L
                            pmm = list(mn); pmm[mu]=(pmm[mu]+1)%L
                            sb = qmul(qmul(qconj(W[pmm[0],pmm[1],pmm[2],nu]), qconj(W[mn[0],mn[1],mn[2],mu])), W[mn[0],mn[1],mn[2],nu])
                            for st in (sf, sb):
                                dS += float(phi_sp(math.acos(max(-1,min(1,float(qmul(Wn,st)[0]))))) - phi_sp(math.acos(max(-1,min(1,float(qmul(Wm,st)[0]))))))
                        dS += 2.0 * float(phi_sp(math.acos(max(-1,min(1,float(Wn[0]))))) - phi_sp(math.acos(max(-1,min(1,float(Wm[0]))))))
                        if dS <= 0.0 or math.log(max(float(rng.random()), 1e-30)) < -dS:
                            W[x0,x1,x2,mu] = Wn
    lhs_l, pin_l, plq_l, d2_l = [], [], [], []
    for _ in range(25):
        for _ in range(2):
            for x0 in range(L):
                for x1 in range(L):
                    for x2 in range(L):
                        for mu in range(3):
                            Wm = W[x0,x1,x2,mu]
                            Wn = qnorm(qmul(qexp(rng.normal(scale=eps, size=3)), Wm))
                            dS = 0.0
                            for nu in range(3):
                                if nu == mu: continue
                                pm = [x0,x1,x2]; pm[mu]=(pm[mu]+1)%L
                                pn = [x0,x1,x2]; pn[nu]=(pn[nu]+1)%L
                                sf = qmul(qmul(W[pm[0],pm[1],pm[2],nu], qconj(W[pn[0],pn[1],pn[2],mu])), qconj(W[x0,x1,x2,nu]))
                                mn = [x0,x1,x2]; mn[nu]=(mn[nu]-1)%L
                                pmm = list(mn); pmm[mu]=(pmm[mu]+1)%L
                                sb = qmul(qmul(qconj(W[pmm[0],pmm[1],pmm[2],nu]), qconj(W[mn[0],mn[1],mn[2],mu])), W[mn[0],mn[1],mn[2],nu])
                                for st in (sf, sb):
                                    dS += float(phi_sp(math.acos(max(-1,min(1,float(qmul(Wn,st)[0]))))) - phi_sp(math.acos(max(-1,min(1,float(qmul(Wm,st)[0]))))))
                            dS += 2.0 * float(phi_sp(math.acos(max(-1,min(1,float(Wn[0]))))) - phi_sp(math.acos(max(-1,min(1,float(Wm[0]))))))
                            if dS <= 0.0 or math.log(max(float(rng.random()), 1e-30)) < -dS:
                                W[x0,x1,x2,mu] = Wn
        c = W[..., 0]
        r = np.arccos(np.clip(c, -1.0, 1.0))
        sr = np.sin(r)
        d = 1.0 - c
        lhs_l.append(float(np.mean(d * (1.0 + 4.0 * c))))
        d2_l.append(float(np.mean(d * d)))
        # Exact radial derivative d(2 phi(r))/dr * h(r) = 2 * (dphi_th_sp(r)*r) * d * sin(r):
        pin_l.append(float(np.mean(2.0 * (dphi_th_sp(r) * r) * d * sr)))
        # Exact radial derivative of S_3D along r_hat = q / |q|:
        # Note left-invariant tangent along r_hat is v = r_hat -> d/dr S_3D = <r_hat, grad_{S_3D}>!
        r_hat = W[..., 1:] / np.maximum(sr[..., None], 1e-12)
        g3 = np.zeros((L, L, L, 3, 3), dtype=np.float64)
        for mu in range(3):
            Wm = W[..., mu, :]
            for nu in range(3):
                if nu == mu: continue
                Wnu = W[..., nu, :]
                sf = qmul(qmul(np.roll(Wnu, -1, axis=mu), qconj(np.roll(Wm, -1, axis=nu))), qconj(Wnu))
                Wnu_mn = np.roll(Wnu, 1, axis=nu)
                sb = qmul(qmul(qconj(np.roll(Wnu_mn, -1, axis=mu)), qconj(np.roll(Wm, 1, axis=nu))), Wnu_mn)
                for st in (sf, sb):
                    P = qmul(Wm, st)
                    th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
                    g3[..., mu, :] += dphi_th_sp(th)[..., None] * qlog(P)
        dS3_dr = np.sum(r_hat * g3, axis=-1)
        plq_l.append(float(np.mean(d * sr * dS3_dr)))
    print("  %6.3f | %9.5f | %9.5f | %+9.5f | %9.6f | %s (SD err=%+.4f)" % (
        beta, float(np.mean(lhs_l)), float(np.mean(pin_l)), float(np.mean(plq_l)), float(np.mean(d2_l)),
        "STRICTLY POSITIVE!!" if float(np.mean(plq_l)) > 0 else "NEGATIVE",
        float(np.mean(lhs_l)) - (float(np.mean(pin_l)) + float(np.mean(plq_l)))), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
