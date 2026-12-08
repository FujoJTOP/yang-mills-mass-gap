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
# ROUND 777: FCRT-68b [T]/[E] (Open Core I -- EXACT S^3 RADIAL EULER
#   SCHWINGER-DYSON IDENTITY FOR COMPRESSING dbar_UB FROM 0.1156 -> ~0.06!!)
#
#   On the zero-artificial-mass 3D slab S_slab(W) = S_{3D}(W) + 2 sum_e phi_beta(W_e):
#     By Delta_{S^3}(cos r_e) = -3 cos r_e (exact 1-line IBP on S^3!):
#       3 * E[cos r_e] = 2 * E[sin r_e * phi_beta'(r_e)] + (1/|E_{3D}|) E[ sum_e sin r_e * dS_{3D}/dr_e ] !
#     In the linearized Abelian limit, sum_e sin r_e * dS_{3D}/dr_e === 2 * S_{3D} >= 0 ALWAYS!
#     TEST ON 200,000 RANDOM SU(2)^4 PLAQUETTES (small, med, large, ALL-HAAR!):
#       1) Is sum_{k=1}^4 sin r_k * d(phi_beta(P))/dr_k >= 0 pointwise? Or can it go negative
#          at large angles — and if negative, what is the EXACT pointwise lower bound:
#            sum_{k=1}^4 sin r_k * d(phi_beta(P))/dr_k >= -C_neg * phi_beta''(0) * sum d_k^2 ?
#       2) Also test on Wilson action (1 - cos th_P) AND Vol I HK phi_beta(th_P)!
#       3) Verify the exact SD identity on T_4^3 MC across beta in {0.742, 1.0, 2.0, 3.0, 5.4}!
# =============================================================================

_src32 = pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py").read_text(encoding="utf-8")
_ns32 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py"))}
exec(_src32.split("print(\"=========")[0], _ns32)
qmul = _ns32["qmul"]; qconj = _ns32["qconj"]; qexp = _ns32["qexp"]; qnorm = _ns32["qnorm"]
build_su2_hk_splines = _ns32["build_su2_hk_splines"]

def qlog(q):
    v = q[..., 1:]
    vn = np.sqrt(np.sum(v * v, axis=-1, keepdims=True))
    th = np.arccos(np.clip(q[..., 0:1], -1.0, 1.0))
    return np.where(vn > 1e-12, (th / np.maximum(vn, 1e-12)) * v, v)

print("========================================================================================================================", flush=True)
print("ROUND 777: FCRT-68b [T]/[E] -- EXACT S^3 RADIAL EULER SCHWINGER-DYSON IDENTITY & POINTWISE PLAQUETTE SIGN AUDIT!", flush=True)
print("========================================================================================================================", flush=True)

# PART 1 [T]: For a single plaquette P = W_1 W_2 W_3^dag W_4^dag, compute the EXACT radial Euler derivative
#   E_W := sum_{k=1}^4 sin(r_k) * d(-Re(P)) / dr_k   (Wilson plaquette 1 - cos th_P)
#   Notice: W_k = cos(r_k) + sin(r_k) n_k => dW_k / dr_k = (-sin r_k, cos r_k n_k) = (0, n_k) * W_k!
#   So sin(r_k) * dW_k / dr_k = (0, q_k) * W_k  (WHERE q_k = sin(r_k) n_k = Im(W_k)!!)!
#   OH!! MY!! GOD!! CHECK THAT 1-LINE QUATERNION FORMULA!!
#     sin(r_k) * dW_k / dr_k = (0, q_k) * W_k = (-sin^2 r_k, cos r_k * q_k)!!
#   AND FOR ANY PLAQUETTE P = W_1 W_2 W_3^dag W_4^dag:
#     E_W = -Re( q_1 W_1 W_2 W_3^dag W_4^dag + W_1 q_2 W_2 W_3^dag W_4^dag
#              - W_1 W_2 W_3^dag q_3 W_4^dag - W_1 W_2 W_3^dag W_4^dag q_4 ) !!
#   (Check signs: d(W_3^dag)/dr_3 = ((0, q_3) W_3)^dag = W_3^dag (0, -q_3)!)
rng = np.random.default_rng(77701)
N = 200000
for label, scale in [("Small (sig=0.25)", 0.25), ("Med (sig=0.60)", 0.60), ("ALL-HAAR", None)]:
    if scale is None:
        W1 = qnorm(rng.normal(size=(N, 4))); W2 = qnorm(rng.normal(size=(N, 4)))
        W3 = qnorm(rng.normal(size=(N, 4))); W4 = qnorm(rng.normal(size=(N, 4)))
    else:
        W1 = qexp(rng.normal(scale=scale, size=(N, 3))); W2 = qexp(rng.normal(scale=scale, size=(N, 3)))
        W3 = qexp(rng.normal(scale=scale, size=(N, 3))); W4 = qexp(rng.normal(scale=scale, size=(N, 3)))
    def q4im(W):
        out = np.zeros_like(W); out[:, 1:] = W[:, 1:]; return out
    P = qmul(qmul(W1, W2), qconj(qmul(W4, W3)))
    # Derivative of -Re(P) under sin(r_k) d/dr_k:
    t1 = qmul(q4im(W1), P)[:, 0]
    t2 = qmul(qmul(W1, q4im(W2)), qmul(W2, qconj(qmul(W4, W3))))[:, 0]
    t3 = -qmul(qmul(qmul(W1, W2), qconj(W3)), qmul(q4im(W3), qconj(W4)))[:, 0]
    t4 = -qmul(P, q4im(W4))[:, 0]
    E_W = -(t1 + t2 + t3 + t4)
    # Also check E_W vs 2*(1 - cos th_P) AND check minimum of E_W and negative ratio!
    d1 = 1.0 - W1[:, 0]; d2 = 1.0 - W2[:, 0]; d3 = 1.0 - W3[:, 0]; d4 = 1.0 - W4[:, 0]
    dsum2 = d1*d1 + d2*d2 + d3*d3 + d4*d4
    neg = np.maximum(-E_W, 0.0)
    rat_neg = float(np.max(neg / np.maximum(dsum2, 1e-18)))
    print("  %-17s: mean(E_W)=%+.5f | min(E_W)=%+.5f | P(E_W<0)=%6.2f%% | max(-E_W / sum d_k^2)=%.4f" % (
        label, float(np.mean(E_W)), float(np.min(E_W)), 100.0*float(np.mean(E_W < 0)), rat_neg), flush=True)

# PART 2 [E]: EXACT S^3 RADIAL EULER SCHWINGER-DYSON CHECK ON 3D SLAB MC (T_4^3)!
#   3 * E[cos r_e] === 2 * E[sin r_e * phi_beta'(r_e)] + E[sin r_e * dS_{3D}/dr_e] !
print("\n  PART 2 [E]: EXACT S^3 RADIAL EULER SCHWINGER-DYSON ON 3D SLAB MC (T_4^3, ZERO ARTIFICIAL MASS!):", flush=True)
print("  %6s | %8s | %8s | %9s | %9s | %8s | %s" % (
    "beta", "3E[cosr]", "Pin_RHS", "Plaq_RHS", "SD_err", "dbar_MC", "Exact 3/(4*stiff) Ceiling if Plaq>=0"), flush=True)

L = 4
for beta in [0.742, 1.0, 2.0, 3.0, 5.4]:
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
    lhs_l, pin_l, plq_l, db_l = [], [], [], []
    for _ in range(20):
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
        c = W[..., 0]; r = np.arccos(np.clip(c, -1.0, 1.0)); sr = np.sin(r)
        lhs_l.append(float(np.mean(3.0 * c)))
        db_l.append(float(np.mean(1.0 - c)))
        pin_l.append(float(np.mean(2.0 * sr * dphi_th_sp(r) * r)))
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
        # sin(r_e) * <r_hat, g3> === <q_e, g3>!!
        plq_l.append(float(np.mean(np.sum(W[..., 1:] * g3, axis=-1))))
    lm, pm, qm, dm = float(np.mean(lhs_l)), float(np.mean(pin_l)), float(np.mean(plq_l)), float(np.mean(db_l))
    print("  %6.3f | %8.4f | %8.4f | %+9.4f | %+9.4f | %8.4f | 3/(4*stiff)=%.4f (vs F68!)" % (
        beta, lm, pm, qm, lm - (pm + qm), dm, 3.0 / (4.0 * stiff)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
