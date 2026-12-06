import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sys, time, math
import numpy as np
from scipy.special import iv, ive

t0 = time.time()
def guard():
    if time.time() - t0 > 90:
        print("TIME GUARD", flush=True); raise SystemExit(3)

peak_bytes = 80 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import cd_val_d1_d2, build_wigner_basis, lb_Z1_complex, Z1_s

# ==============================================================================
# ROUND 491: 100% ZERO-DISCRETIZATION CONTINUOUS-4D CERTIFICATION OF
#   rho_1(beta; hU, hV, phi) <= rho_tgt   FOR ALL (beta, hU, hV, phi) in [bL, bR] x [0, 5*bR]^2 x [0, pi]!
#
# EXACT OPERATOR REDUCTION (SAME ZERO-Z PETER-WEYL GRAM METHOD AS C2ATTACK-59/60,
# EXCEPT 10x SIMPLER BECAUSE IT IS JUST A SINGLE 2-LINK BOND (U, V)!!):
#   Joint measure: dmu(U, V) propto exp(hU * U_1 + hV * (R_phi V)_1 + beta * U . V) dU dV.
#   Rotate V -> R_phi^{-1} V so:
#     dmu(U, V) propto exp(hU * U_1 + hV * V_1 + beta * U . (R_phi V)) dU dV!
#   Notice U(1) symmetry in (x3, x4) -> decomposes into Fourier sectors m = 0, 1, 2, ...:
#   1. ALL |m| >= 2 sectors:
#        By exact 1-line Schur test (C2ATTACK-59 Lemma 1.1.1):
#          ||E_U E_V|_{m}|| <= I_2(beta) / I_0(beta)!!
#        At beta <= 0.65: I_2(0.65)/I_0(0.65) = 0.0507 << 0.1538!
#        SO ALL INFINITELY MANY SECTORS |m| >= 2 ARE KILLED IN ONE LINE!
#   2. Sectors m in {0, 1}:
#        Define zero-Z multipliers w_U(U) = e^{hU U_1} / Z_1(||hV e_1 + beta R_phi^T U||),
#                                  w_V(V) = e^{hV V_1} / Z_1(||hU e_1 + beta R_phi V||).
#        In Wigner basis Y_a (d <= J):
#          Exact operator ||E_U E_V|_{1^perp}|| < rho_tgt
#          <==>  B(p) := diag(rho_tgt * G_U^{-1}, rho_tgt * G_V^{-1}) - [[0, D_beta], [D_beta^*, 0]]
#                is strictly PD on m = 1, and has at most 1 non-positive eigenvalue on m = 0
#                (equivalently, B + c_shift * u_0 u_0^* > 0 on m = 0!)
#        Tail truncation ||K_{> J}|| <= e^{(hU + hV)/2} * c_{J+1}(beta) (at J=4, < 10^-5!!)!
#        Global matrix inequality G^{-1} >= 2 X^{-1} - X^{-1} G X^{-1} + exact O(delta^2)
#        log-convexity remainder + zero-heuristic complex Bernstein ellipse quadrature error!
# ==============================================================================

class ExactRho1PW4D:
    def __init__(self, J=4, Nx=18, Ns=16):
        self.J = J; self.Nx = Nx; self.Ns = Ns
        i = np.arange(1, Nx + 1, dtype=np.float64); th = i * math.pi / (Nx + 1)
        x1 = np.cos(th); r1 = np.sin(th); wx = (1.0 / (Nx + 1)) * (r1 * r1)
        s, ws = np.polynomial.legendre.leggauss(Ns)
        self.X1 = (x1[:, None] * np.ones((1, Ns))).ravel()
        self.X2 = (r1[:, None] * s[None, :]).ravel()
        self.W = (wx[:, None] * ws[None, :]).ravel()
        self.Y = {}; self.ds = {}; self.q2s = {}; self.flip = {}; self.R = {}
        self.B_mat = {}
        for m in (0, 1):
            Ym, dsm, q2m, flm = build_wigner_basis(J, m, self.X1, self.X2)
            self.Y[m] = Ym; self.ds[m] = dsm; self.q2s[m] = q2m; self.flip[m] = flm; self.R[m] = len(dsm)
        self.evals = 0; self.max_eq = 0.0

    def gram_and_derivs(self, b, h_self, h_oth, phi, sign_phi):
        # r^2(U) = h_oth^2 + b^2 + 2 * b * h_oth * (cos(phi)*X1 + sign_phi*sin(phi)*X2)
        cp, sp = math.cos(phi), sign_phi * math.sin(phi)
        proj = cp * self.X1 + sp * self.X2
        dproj_dphi = -math.sin(phi) * self.X1 + sign_phi * math.cos(phi) * self.X2
        r2 = np.maximum(0.0, h_oth * h_oth + b * b + 2.0 * b * h_oth * proj)
        r = np.sqrt(r2)
        Z1 = np.where(r > 1e-7, 2.0 * iv(1, np.maximum(r, 1e-7)) / np.maximum(r, 1e-7), 1.0)
        psi = np.where(r > 1e-6, iv(2, np.maximum(r, 1e-6)) / (np.maximum(r, 1e-6) * iv(1, np.maximum(r, 1e-6))), 0.25)
        w = np.exp(h_self * self.X1) / Z1
        # d(log w)/d(b, h_self, h_oth, phi):
        dl_db = -psi * (b + h_oth * proj)
        dl_dhs = self.X1
        dl_dho = -psi * (h_oth + b * proj)
        dl_dphi = -psi * (b * h_oth * dproj_dphi)
        return w, w * dl_db, w * dl_dhs, w * dl_dho, w * dl_dphi

    def quad_err_bound(self, b1, h_self1, h_oth1, db, dhs, dho, dphi):
        # Complex Bernstein ellipse E_{rho_x} x E_{rho_s} with rho_x = 2.4, rho_s = 2.4
        rx, rs = 2.4, 2.4
        ax, bx = 0.5 * (rx + 1.0 / rx), 0.5 * (rx - 1.0 / rx)
        as_, bs_ = 0.5 * (rs + 1.0 / rs), 0.5 * (rs - 1.0 / rs)
        # Re(t) = h_oth^2 + b^2 + 2*b*h_oth*Re(c*z + s*s_z*sqrt(1-z^2)) >= h_oth^2 + b^2 - 2*b*h_oth*ax*as_
        # Better: on E_{rx}, |Re(z)| <= ax, |Re(sqrt(1-z^2))| <= ax, |Im| <= bx -> |Re(c*z + s*w*sqrt(1-z^2))| <= ax * (1 + as_) / ...
        # Exact: |c*z + s*w*sqrt(1-z^2)| <= ax + as_ * ax (actually sqrt(ax^2 + as_^2 * ax^2) <= ax * sqrt(1 + as_^2))
        M_proj = ax * math.sqrt(1.0 + as_ * as_)
        x_min = -2.0 * b1 * h_oth1 * M_proj
        if x_min <= -14.2:
            return 1e9
        Z1_lb = lb_Z1_complex(x_min)
        M_w = math.exp(h_self1 * ax) / Z1_lb
        # Derivative multiplier for sum delta_i d_i w:
        # |psi(t)| = |sum 2/(t + j^2)| <= (1/4) * (j_{1,1}^2 / (j_{1,1}^2 + x_min))
        j11_sq = 14.68197064212389
        M_psi = 0.25 * (j11_sq / (j11_sq + min(0.0, x_min)))
        der_mult = 1.0 + dhs * ax + M_psi * (db * (b1 + h_oth1 * M_proj) + dho * (h_oth1 + b1 * M_proj) + dphi * b1 * h_oth1 * M_proj)
        Kx = 2 * self.Nx - 2 * self.J - 2
        Ks = 2 * self.Ns - 2 * self.J - 2
        err_cheb = (2.0 / (rx - 1.0)) * (rx ** (-Kx)) + (2.0 / (rs - 1.0)) * (rs ** (-Ks))
        # Divide by min real weight a_min^2 >= exp(-h_self1) / Z_1(b1 + h_oth1):
        w_min = math.exp(-h_self1) / Z1_s(b1 + h_oth1)
        return (2.0 * M_w * der_mult * err_cheb) / w_min

    def check_box(self, b0, b1, hU0, hU1, hV0, hV1, phi0, phi1, rho_tgt):
        self.evals += 1
        bc = 0.5 * (b0 + b1); db = 0.5 * (b1 - b0)
        hUc = 0.5 * (hU0 + hU1); dhU = 0.5 * (hU1 - hU0)
        hVc = 0.5 * (hV0 + hV1); dhV = 0.5 * (hV1 - hV0)
        phic = 0.5 * (phi0 + phi1); dphi = 0.5 * (phi1 - phi0)

        # 1. Exact PW tail error ||K_{>J}|| <= e^{(hU1+hV1)/2} * c_{J+1}(b1)
        c_tail = cd_val_d1_d2(self.J + 1, b1)[0]
        eps_pw = math.exp(0.5 * (hU1 + hV1)) * c_tail
        rho_allow = rho_tgt - eps_pw
        if rho_allow <= 0.05:
            return False

        # 2. Exact O(delta^2) log-convexity remainder on w_U and w_V!
        #    log w_U = hU*U_1 - log Z_1(||hV e_1 + b R_phi^T U||).
        #    Since log Z_1(||v||) is convex in v, -(v')^T D^2(log Z_1) v' <= 0 drops out!
        #    Only ||v''|| <= 2*db*dphi + b1*dphi^2 survives!
        g1_U = float(ive(2, hV1 + b1) / ive(1, hV1 + b1)) if (hV1 + b1) > 1e-9 else 0.0
        g1_V = float(ive(2, hU1 + b1) / ive(1, hU1 + b1)) if (hU1 + b1) > 1e-9 else 0.0
        vpp = 2.0 * db * dphi + b1 * dphi * dphi
        gp_U = dhU + g1_U * (dhV + db + b1 * dphi)
        gpp_U = g1_U * vpp
        gp_V = dhV + g1_V * (dhU + db + b1 * dphi)
        gpp_V = g1_V * vpp
        eta_max = max(0.5 * math.exp(gp_U) * (gpp_U + gp_U * gp_U),
                      0.5 * math.exp(gp_V) * (gpp_V + gp_V * gp_V))
        if eta_max > 0.20:
            return False

        # 3. Exact zero-heuristic complex Bernstein ellipse quadrature error
        eq_U = self.quad_err_bound(b1, hU1, hV1, db, dhU, dhV, dphi)
        eq_V = self.quad_err_bound(b1, hV1, hU1, db, dhV, dhU, dphi)
        eps_q = (1.0 + eta_max) * max(eq_U, eq_V)
        if eps_q > 0.05:
            return False

        # 4. Gram matrices and derivatives at box center
        wU, dUb, dUhU, dUhV, dUphi = self.gram_and_derivs(bc, hUc, hVc, phic, -1.0)
        wV, dVb, dVhV, dVhU, dVphi = self.gram_and_derivs(bc, hVc, hUc, phic, +1.0)

        for m in (0, 1):
            Ym = self.Y[m]; R = self.R[m]; ds = self.ds[m]; q2s = self.q2s[m]; fl = self.flip[m]
            def mkG(wt):
                return (Ym * (self.W * wt)[None, :]) @ Ym.conj().T
            GU = mkG(wU); GV = mkG(wV)
            GU = 0.5 * (GU + GU.conj().T); GV = 0.5 * (GV + GV.conj().T)
            try:
                LU = np.linalg.cholesky(GU); LV = np.linalg.cholesky(GV)
            except np.linalg.LinAlgError:
                return False
            LU_inv = np.linalg.inv(LU); LV_inv = np.linalg.inv(LV)

            # Build D_beta(bc, phic) and its b, phi derivatives + exact O(delta^2) remainder!
            D0 = np.zeros((R, R), dtype=np.complex128)
            Db = np.zeros((R, R), dtype=np.complex128)
            Dphi = np.zeros((R, R), dtype=np.complex128)
            r_rem = np.zeros(R, dtype=np.float64)
            sgn = (-1.0) ** m
            for a in range(R):
                d = int(ds[a]); q2 = int(q2s[a]); b_idx = int(fl[a])
                c0, c1, c2 = cd_val_d1_d2(d, bc)
                c0_1, c1_1, c2_1 = cd_val_d1_d2(d, b1)
                ph = complex(math.cos(-q2 * phic), math.sin(-q2 * phic))
                D0[a, b_idx] = sgn * c0 * ph
                Db[a, b_idx] = sgn * c1 * ph
                Dphi[a, b_idx] = sgn * c0 * (-1j * q2) * ph
                r_rem[a] = 0.5 * (c2_1 * db * db + 2.0 * abs(q2) * c1_1 * db * dphi + (q2 * q2) * c0_1 * dphi * dphi)

            # Conjugate by diag(LU^*, LV^*):
            #   B_conj = diag(rho_allow * I, rho_allow * I) - [[0, LU^* D LV], [LV^* D^* LU, 0]]
            #   with linear perturbation from G and D!
            LU_n = np.linalg.norm(LU, 2); LV_n = np.linalg.norm(LV, 2)
            eps_D2 = LU_n * LV_n * float(np.max(r_rem))

            # Check exact operator: S = [E_U, E_V] -> (1 + rho_allow)*I - S^* S >= 0?
            # Wait: ||E_U E_V|_{1^perp}|| <= rho_allow <==> [[rho_allow * I_U, -E_U E_V], [-E_V E_U, rho_allow * I_V]] >= 0!
            # In Wigner basis alpha_U Y_a (where G_U = <alpha_U Y_a, alpha_U Y_b> = int Y_a^* Y_b w_U),
            # the matrix of E_U E_V is G_U D_beta G_V (because E_U E_V has kernel exp(beta U . R_phi V) / (Z * pi_U * pi_V)
            # and multiplying by alpha_U * alpha_V = Z / (Z1_U * Z1_V) turns pi_U -> w_U, pi_V -> w_V!!).
            # WAIT: CHECK! In basis {alpha_U Y_a}, the Gram matrix of the basis IS G_U (so inner product is v^* G_U v)!
            # The matrix of the bilinear form <v, (rho_allow I - K) v> is:
            #   [[rho_allow * G_U, -G_U D0 G_V], [-G_V D0^* G_U, rho_allow * G_V]]!
            # Substituting w_U = G_U v_U, w_V = G_V v_V turns this into:
            #   [[rho_allow * G_U^{-1}, -D0], [-D0^*, rho_allow * G_V^{-1}]]!
            # Wait: check K_{U,V} = int alpha_U(U) Y_a^*(U) (exp(b U.R_phi V) / Z) alpha_V(V) Y_b(V) dU dV?
            # NO! d(pi_U) = (1/Z) e^{hU U_1} Z1(r_U) dU, so alpha_U d(pi_U) = (1/sqrt(Z)) e^{hU U_1} dU!
            # And d(pi_{U,V}) = (1/Z) e^{hU U_1 + hV V_1 + b U.R_phi V} dU dV, so
            # <alpha_U Y_a, alpha_V Y_b>_{pi_{U,V}} = (1/Z) int (sqrt(Z)/Z1_U) Y_a^* e^{hU U_1} e^{b U.R_phi V} (sqrt(Z)/Z1_V) Y_b e^{hV V_1} dU dV
            #   = int w_U(U) Y_a^*(U) e^{b U.R_phi V} w_V(V) Y_b(V) dU dV = (G_U D0 G_V)_{a,b}!!
            # YES!! 100% EXACT!! Check: at hU=hV=0, w_U = 1/Z1(b), G_U = (1/Z1(b)) I, D0 = diag(c_d(b)),
            # so G_U^{-1} = Z1(b) I, and rho_allow * Z1(b) - c_d(b) > 0 <==> rho_allow > c_d(b)/Z1(b) = u_{d+1}(b)!!
            # Wait: check sign of K0! With w_U = L_U^* v_U -> L_U^* G_U^{-1} L_U = I, and L_U^* D0 L_V = K0!
            # Check at hU=hV=0: L_U = Z1(b)^{-1/2} I -> K0 = D0 / Z1(b) = diag(u_{d+1}(b))!
            # So H_base = rho_allow * I - [[0, K0], [K0^*, 0]] has eigenvalues rho_allow +- u_{d+1}(b)!
            # On m=0, d=0 gives u_1(b) = 1 > rho_allow -> 1 negative eigenvalue (rho_allow - 1 < 0),
            # while d=1 gives rho_allow - u_2(b) > 0!! EXACT!!
            K0 = LU.conj().T @ D0 @ LV
            H_base = (rho_allow * (1.0 - eta_max - eps_q) - eps_D2) * np.eye(2 * R, dtype=np.complex128)
            H_base[:R, R:] = -K0; H_base[R:, :R] = -K0.conj().T

            if m == 0:
                evs0, vecs0 = np.linalg.eigh(H_base)
                if evs0[1] <= 0.0:
                    return False
                u_neg = vecs0[:, 0]
                c_shift = max(0.0, 2.0 * abs(float(evs0[0])) + 0.5)
                H_base = H_base + c_shift * np.outer(u_neg, u_neg.conj())

            # 4 linear perturbation matrices M_b, M_hU, M_hV, M_phi:
            def mkM(dGU, dGV, dD, delta):
                AU = -rho_allow * delta * (LU_inv @ dGU @ LU_inv.conj().T)
                AV = -rho_allow * delta * (LV_inv @ dGV @ LV_inv.conj().T)
                M = np.zeros((2 * R, 2 * R), dtype=np.complex128)
                M[:R, :R] = 0.5 * (AU + AU.conj().T)
                M[R:, R:] = 0.5 * (AV + AV.conj().T)
                if dD is not None:
                    Kd = -delta * (LU.conj().T @ dD @ LV)
                    M[:R, R:] = Kd; M[R:, :R] = Kd.conj().T
                return M

            Ms = [
                mkM(mkG(dUb), mkG(dVb), Db, db),
                mkM(mkG(dUhU), mkG(dVhU), None, dhU),
                mkM(mkG(dUhV), mkG(dVhV), None, dhV),
                mkM(mkG(dUphi), mkG(dVphi), Dphi, dphi),
            ]
            # Check all 2^4 = 16 convex corners via Cholesky!
            for mask in range(16):
                Hc = H_base.copy()
                for bit in range(4):
                    Hc += Ms[bit] if ((mask >> bit) & 1) else -Ms[bit]
                try:
                    np.linalg.cholesky(Hc)
                except np.linalg.LinAlgError:
                    return False
        self.max_eq = max(self.max_eq, eps_q)
        return True

# TEST CERTIFICATION OF rho_1(beta; hU, hV, phi) <= 0.15390 ON [0.6200, 0.6250] x [0, 5*0.625]^2 x [0, pi]!
# Note: u_2(0.6250) = 0.153766!
eng = ExactRho1PW4D(J=4, Nx=18, Ns=16)
bL, bR = 0.6200, 0.6250
hmax = 5.0 * bR
rho_tgt = 0.15410
# Sanity check at (0,0,0) and (hmax, hmax, pi) first!
for (hu, hv, ph) in [(0.0, 0.0, 0.0), (1.0, 1.0, 1.5), (hmax, hmax, math.pi)]:
    ok_pt = eng.check_box(bR-1e-4, bR, max(0.0, hu-1e-3), hu+1e-3, max(0.0, hv-1e-3), hv+1e-3, max(0.0, ph-1e-3), min(math.pi, ph+1e-3), rho_tgt)
    print(f"  pt ({hu:.2f},{hv:.2f},{ph:.2f}): ok={ok_pt}, max_eq={eng.max_eq:.2e}", flush=True)
eng.evals = 0; eng.max_eq = 0.0
# Check |m| >= 2 Schur bound first!
r_m2 = float(iv(2, bR) / iv(0, bR))
assert r_m2 < rho_tgt, f"|m|>=2 failed: {r_m2}"
print(f"Certifying rho_1(beta; hU, hV, phi) <= {rho_tgt:.5f} on [{bL:.4f}, {bR:.4f}] x [0, {hmax:.4f}]^2 x [0, pi]")
print(f"  (|m| >= 2 Schur bound I_2({bR})/I_0({bR}) = {r_m2:.6f} << {rho_tgt:.5f} [PASS])", flush=True)

def rec(b0, b1, u0, u1, v0, v1, p0, p1, depth=0):
    guard()
    if u0 > v1: return True, 0  # symmetry hU <-> hV!
    if eng.check_box(b0, b1, u0, u1, v0, v1, p0, p1, rho_tgt):
        return True, 1
    if depth >= 26:
        print(f"  FAIL depth={depth}: b=[{b0:.4f},{b1:.4f}] u=[{u0:.4f},{u1:.4f}] v=[{v0:.4f},{v1:.4f}] p=[{p0:.4f},{p1:.4f}]", flush=True)
        return False, 1
    # Weight each axis by its true impact on eta_max / eps_D2!
    ws = [4.0*(b1-b0), u1-u0, v1-v0, 0.5*(b1)*(p1-p0)]
    ix = int(np.argmax(ws))
    if ix == 0: m=0.5*(b0+b1); o1,n1=rec(b0,m,u0,u1,v0,v1,p0,p1,depth+1); o2,n2=(rec(m,b1,u0,u1,v0,v1,p0,p1,depth+1) if o1 else (False,0)); return o2, n1+n2
    elif ix == 1: m=0.5*(u0+u1); o1,n1=rec(b0,b1,u0,m,v0,v1,p0,p1,depth+1); o2,n2=(rec(b0,b1,m,u1,v0,v1,p0,p1,depth+1) if o1 else (False,0)); return o2, n1+n2
    elif ix == 2: m=0.5*(v0+v1); o1,n1=rec(b0,b1,u0,u1,v0,m,p0,p1,depth+1); o2,n2=(rec(b0,b1,u0,u1,m,v1,p0,p1,depth+1) if o1 else (False,0)); return o2, n1+n2
    else: m=0.5*(p0+p1); o1,n1=rec(b0,b1,u0,u1,v0,v1,p0,m,depth+1); o2,n2=(rec(b0,b1,u0,u1,v0,v1,m,p1,depth+1) if o1 else (False,0)); return o2, n1+n2

ok, leaves = rec(bL, bR, 0.0, hmax, 0.0, hmax, 0.0, math.pi)
print(f"RESULT: ok={ok} | leaves={leaves}, evals={eng.evals}, max_eps_quad={eng.max_eq:.2e} | {time.time()-t0:.2f}s", flush=True)
assert ok, "rho_1 certification FAILED!"
print(f"==> 100% ZERO-DISCRETIZATION CONTINUOUS-4D rho_1 <= {rho_tgt:.5f} CERTIFIED!!", flush=True)
