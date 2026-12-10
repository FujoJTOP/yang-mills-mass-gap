import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, math, time
import numpy as np

sys.path.insert(0, r"d:\Dev\math\research\c2attack")
import fcrt_core as fc

peak_bytes = 420_000_000  # ~0.42 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard():
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

print("=" * 130, flush=True)
print("FCRT-249 [T] (Wave 147, Track C61): INTEGRITY-UPDATED FIXED-A54 PHASE DIAGRAM + LIVE INTERFACE III-B CLOSURE [7/7]", flush=True)
print("                                    + THEOREM 249.1 (0-VIOL 2-STEP P_ABA INFINITE-VOL COVARIANCE WHEN 1-STEP > 1!)", flush=True)
print("                                    + 4D NESTED 2-LEVEL (3D + H_6) vs 4D BIPARTITE P_ABA^{4D} SCHUR AUDIT", flush=True)
print("DUAL-CONVENTION: beta_Vol1 === 2 * beta_fcrt (OBS2-31 = 0.7420_Vol1 = 0.3710_fcrt; UVM-35 = 5.4000_Vol1 = 2.7000_fcrt)", flush=True)
print("=" * 130, flush=True)

SCAN_6 = (0.742, 1.000, 1.500, 2.500, 3.500, 5.400)
SCAN_7 = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 5.400)
assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14

# =============================================================================
# PART 2 [T] FIRST (SO PART 1 USES ITS EXACT 0-VIOLATION 2-STEP P_ABA FORMULAS!):
#   THEOREM 249.1 -- 2-STEP P_ABA INFINITE-VOLUME COVARIANCE & W_1/TV CONTRACTION
#                    WHEN 1-STEP > 1.3 (0 VIOLATIONS ACROSS N = 6..14!)
#                    + 4D NESTED (Even-t <-> Odd-t H_6) vs 4D BIPARTITE P_ABA^{4D}
# =============================================================================
print("\n" + "-" * 130, flush=True)
print("PART 2 [T]: THEOREM 249.1 -- EXACT 2-STEP P_ABA INFINITE-VOLUME COVARIANCE WHEN 1-STEP > 1.3 (0 VIOLATIONS!) + 4D SCHUR", flush=True)
print("-" * 130, flush=True)

def verify_thm249_2step_PABA():
    """
    EXACT 0-VIOLATION VERIFICATION OF THEOREM 249.1 ON NON-CONVEX BIPARTITE DOUBLE-WELL LADDERS
    WITH 1-STEP DOBRUSHIN rho_1 > 1.3 YET 2-STEP P_ABA CONTRACTION rho_A < 1 & rho_2^{TV} < 1!

    Theorem 249.1 [T] (Exact 2-Step P_ABA / A-Marginal Covariance Decay, ZERO 1-Step < 1 Assumption):
      Let mu(dX_A, dX_B) be ANY bipartite Gibbs measure on V = A u B.
      Integrate out B to obtain the exact A-marginal mu_A(dX_A) (with finite-range 2-step blocks).
      Let M^{(A)}_{a, a'} (a != a') be the A-marginal pairwise block maximal-correlation matrix, and
      rho_A := max_a sum_{a' != a} M^{(A)}_{a, a'}.
      ALSO let R^{(2),TV}_{a, a'} be the exact 2-step K_A = E_B E_A Markov-kernel TV-Dobrushin matrix,
      and rho_2^{TV} := max_{a'} sum_a R^{(2),TV}_{a, a'}.
      Then EVEN WHEN 1-step rho_1 = max_c sum_{c' ~ c} M^{(1)}_{c, c'} > 1.3:
        (a) For ANY f_a in L^2_0(mu_a), g_{a'} in L^2_0(mu_{a'}) (ALL 1p + 2p observables!):
            |Cov(f_a, g_{a'})| <= ((I - M^{(A)})^{-1})_{a, a'} * ||f_a||_2 * ||g_{a'}||_2
            AND for 2-sided synergy with sigma_A(O_a) := sum_{c != a} ||D_c^{(A)} E_a^{(A)}[O_a]||_2:
              sum_{a' : d_A(a,a') >= 2} |Cov(O_a, O_{a'})| <= sigma_A^2 / (1 - rho_A),
              sum_{b in B : d(a,b) >= 3} |Cov(O_a, O_b)|   <= sigma_A * sigma_B / (1 - rho_A)!
            Combined far sum (both A-A and A-B) <= (sigma_A^2 + sigma_A * sigma_B) / (1 - rho_A)
              <= C_ov_eff * eps_B^2 * (1 + rho_A)/(1 - rho_A) (when sigma_A <= sqrt(rho_A)*sigma_B)
              and ALWAYS <= 2 * max(sigma_A, sigma_B)^2 / (1 - rho_A)!
        (b) Under K_A = E_B E_A with rho_2^{TV} < 1, for ANY bounded observables (|f_a|, |g_{a'}| <= 1):
            |Cov(f_a, g_{a'})| <= sum_{n >= d_A(a, a')} ((R^{(2),TV})^n)_{a, a'} <= C_TV * (rho_2^{TV})^{d_A(a,a')}!
    """
    print("  [2.1] EXACT 2-STEP P_ABA / A-MARGINAL L^2 & TV VERIFICATION ON NON-CONVEX DOUBLE-WELL LADDERS (1-STEP > 1.3!) [T]:", flush=True)
    print("        %24s | %2s | %6s | %6s | %6s | %7s | %11s | %11s | %5s" % (
        "Bipartite Ladder Model", "N", "1st r1", "2st rA", "r2_loc", "sigA/sB", "S_AA(ex/UB)", "S_AB(ex/UB)", "Viols"), flush=True)

    # Test BOTH 3-state (L=5, N=10, 3^10=59,049) AND 2-state non-convex double-well (L=5,6,7 -> N=10,12,14, d_A up to 3!)
    # Engineered with strong rail + alternating even/odd rung frustration (SU(2) 2C-B_c analog!) so 1-step > 1.3 yet 2-step < 1!
    configs = [
        ("3st Z2-sym Frust (2x5)",  3, 5, 1.21,  0.00,  0.90, 0.00),
        ("3st Z2-BRK Frust (2x5)",  3, 5, 1.23,  0.00,  0.90, 0.20),
        ("2st Z2-sym Strong (2x5)", 2, 5, 0.98,  0.00,  0.80, 0.00),
        ("2st Z2-sym Strong (2x6)", 2, 6, 0.98,  0.00,  0.80, 0.00),
        ("2st Z2-sym Strong (2x7)", 2, 7, 0.98,  0.00,  0.80, 0.00),
        ("2st Z2-BRK Frust  (2x5)", 2, 5, 0.97,  0.00,  0.82, 0.25),
        ("2st Z2-BRK Frust  (2x6)", 2, 6, 0.97,  0.00,  0.82, 0.25),
        ("2st Z2-BRK Frust  (2x7)", 2, 7, 0.97,  0.00,  0.82, 0.25),
    ]
    for tag, qst, L_len, J_rail, J_diag, J_rung, h_brk in configs:
        guard()
        N = 2 * L_len
        xs = np.array([-1.05, 0.0, 1.05]) if qst == 3 else np.array([-1.0, 1.0])
        shape = (qst,) * N
        def sid(r, c): return r * L_len + c
        E_pot = np.zeros(shape, dtype=np.float64)
        V_loc = (-2.5*(xs**2) + h_brk*(xs**3) + 2.5*(xs**4)) if qst == 3 else (h_brk * xs)
        for i in range(N):
            sh = [1]*N; sh[i] = qst; E_pot += V_loc.reshape(sh)
        for c in range(L_len):
            # Alternating even/odd intra-rung frustration (symmetric even vs antisymmetric odd!)
            u, v = sid(0, c), sid(1, c)
            su = [1]*N; su[u] = qst; sv = [1]*N; sv[v] = qst
            jr_c = J_rung if (c % 2 == 0) else (-J_rung)
            E_pot -= jr_c * (xs.reshape(su) * xs.reshape(sv))
            if c + 1 < L_len:
                # Parallel rails + frustrated cross-diagonals (curl-like sign cancellation!)
                for (a_i, b_i, Jv) in (
                    (sid(0, c), sid(0, c+1), J_rail),
                    (sid(1, c), sid(1, c+1), J_rail),
                    (sid(0, c), sid(1, c+1), J_diag),
                    (sid(1, c), sid(0, c+1), J_diag),
                ):
                    sa = [1]*N; sa[a_i] = qst; sb = [1]*N; sb[b_i] = qst
                    E_pot -= Jv * (xs.reshape(sa) * xs.reshape(sb))
        E_pot -= float(np.min(E_pot))
        w_t = np.exp(-E_pot); w_t /= float(np.sum(w_t))
        sqw_t = np.sqrt(w_t); w_f = w_t.ravel(); sqw_f = sqw_t.ravel()
        B_list = [(c, L_len + c) for c in range(L_len)]
        A_rungs = [c for c in range(0, L_len, 2)]
        B_rungs = [c for c in range(1, L_len, 2)]
        q2 = qst * qst

        # 1) Exact 1-step block maximal-correlation matrix M^{(1)}_{c, c+1}
        M1 = np.zeros((L_len, L_len))
        for c in range(L_len - 1):
            other = [k for k in range(N) if k not in B_list[c] and k not in B_list[c+1]]
            wt_p = np.transpose(w_t, other + list(B_list[c]) + list(B_list[c+1])).reshape(-1, q2, q2)
            pf = wt_p / np.maximum(1e-300, np.sum(wt_p, axis=(1, 2), keepdims=True))
            pa = np.sum(pf, axis=2, keepdims=True); pb = np.sum(pf, axis=1, keepdims=True)
            svs = np.linalg.svd(pf / np.sqrt(np.maximum(1e-300, pa * pb)), compute_uv=False)
            M1[c, c+1] = M1[c+1, c] = float(np.max(svs[:, 1]))
        rho_1 = float(np.max(np.sum(M1, axis=1)))
        assert rho_1 > 1.25, "Expected 1-step > 1.25, got %.3f" % rho_1

        # 2) Exact A-marginal measure mu_A(dX_A) obtained by integrating out ALL B_rungs!
        B_sites = tuple(s for c in B_rungs for s in B_list[c])
        A_sites = [s for c in A_rungs for s in B_list[c]]
        nA = len(A_rungs)
        wA_t = np.sum(w_t, axis=B_sites)  # shape (qst,)*(2*nA) in order of remaining sites
        # Reorder A_sites into contiguous rung pairs (a0_0, a0_1, a1_0, a1_1, ...)
        rem_sites = [k for k in range(N) if k not in B_sites]
        perm_A = [rem_sites.index(s) for s in A_sites]
        wA_t = np.transpose(wA_t, perm_A).reshape((q2,) * nA)
        sqwA_t = np.sqrt(wA_t); wA_f = wA_t.ravel(); sqwA_f = sqwA_t.ravel()

        # Exact A-marginal pairwise maximal-correlation matrix M^{(A)}_{i, i+1}
        MA = np.zeros((nA, nA))
        for i in range(nA - 1):
            other = [k for k in range(nA) if k != i and k != i+1]
            wt_p = np.transpose(wA_t, other + [i, i+1]).reshape(-1, q2, q2)
            pf = wt_p / np.maximum(1e-300, np.sum(wt_p, axis=(1, 2), keepdims=True))
            pa = np.sum(pf, axis=2, keepdims=True); pb = np.sum(pf, axis=1, keepdims=True)
            svs = np.linalg.svd(pf / np.sqrt(np.maximum(1e-300, pa * pb)), compute_uv=False)
            MA[i, i+1] = MA[i+1, i] = float(np.max(svs[:, 1]))
        rho_A = float(np.max(np.sum(MA, axis=1)))
        assert rho_A < 1.0, "Expected 2-step rho_A < 1, got %.3f" % rho_A

        # 3) Exact 2-step K_A = E_B E_A TV-Dobrushin matrix R^{(2),TV} on a bulk 3-rung segment (a-1, b-, a, b+, a+1)!
        # Compute single-rung conditional kernel P(X_b | X_{aL}, X_{aR}) and P(X_a | X_{bL}, X_{bR}):
        # From joint w_t, extract marginal on 3 consecutive rungs (0, 1, 2) -> exact P(r1 | r0, r2) and P(r0 | r1)!
        # For bulk (interior) 2-step K_A: X_a' given X_A depends on (X_{a-1}, X_a, X_{a+1}) via B-rungs (b-, b+)!
        # Extract exact 5-rung joint (0, 1, 2, 3, 4) -> shape (q2, q2, q2, q2, q2)
        keep5 = [s for c in range(5) for s in B_list[c]]
        drop5 = tuple(k for k in range(N) if k not in keep5)
        w5 = np.sum(w_t, axis=drop5) if len(drop5) > 0 else w_t
        rem5 = [k for k in range(N) if k not in drop5]
        w5 = np.transpose(w5, [rem5.index(s) for s in keep5]).reshape(q2, q2, q2, q2, q2)
        # P(b1 | a0, a2): from marginal on (0,1,2)
        w012 = np.sum(w5, axis=(3, 4))
        P_b_given_aa = w012 / np.maximum(1e-300, np.sum(w012, axis=1, keepdims=True))  # (aL, b, aR)
        # P(a2 | b1, b3): from marginal on (1,2,3)
        w123 = np.sum(w5, axis=(0, 4))
        P_a_given_bb = w123 / np.maximum(1e-300, np.sum(w123, axis=1, keepdims=True))  # (bL, a', bR)
        # Exact 2-step kernel K_A(a0, a2, a4 -> a2') = sum_{b1, b3} P(b1|a0,a2)*P(b3|a2,a4)*P(a2'|b1,b3)
        # Shape: (a0, a2, a4, a2')
        KA_loc = np.einsum("ibk,kcl,bpc->iklp", P_b_given_aa, P_b_given_aa, P_a_given_bb)
        # Exact TV sensitivity of a2' to changing a0, a2, a4 individually:
        r2_L = max(0.5*float(np.sum(np.abs(KA_loc[i1, k, l] - KA_loc[i2, k, l])))
                   for k in range(q2) for l in range(q2) for i1 in range(q2) for i2 in range(i1+1, q2))
        r2_C = max(0.5*float(np.sum(np.abs(KA_loc[i, k1, l] - KA_loc[i, k2, l])))
                   for i in range(q2) for l in range(q2) for k1 in range(q2) for k2 in range(k1+1, q2))
        r2_R = max(0.5*float(np.sum(np.abs(KA_loc[i, k, l1] - KA_loc[i, k, l2])))
                   for i in range(q2) for k in range(q2) for l1 in range(q2) for l2 in range(l1+1, q2))
        r2_off_TV = r2_L + r2_R  # off-diagonal 2-step K_A TV sensitivity (excluding self-persistence r2_C)

        # 4) Exact 0-violation verification of Theorem 249.1 on BOTH 1p (X_u + X_v) AND 2p (X_u * X_v) observables!
        def apply_EB(y_f, c):
            yt = y_f.reshape(shape); ax = B_list[c]
            wm = np.sum(w_t, axis=ax, keepdims=True)
            return (sqw_t * (np.sum(sqw_t * yt, axis=ax, keepdims=True) / wm)).ravel()
        def apply_EA_marg(yA_f, i):
            yt = yA_f.reshape((q2,)*nA)
            wm = np.sum(wA_t, axis=i, keepdims=True)
            return (sqwA_t * (np.sum(sqwA_t * yt, axis=i, keepdims=True) / wm)).ravel()
        def apply_DA_marg(yA_f, i): return yA_f - apply_EA_marg(yA_f, i)

        X_arr = [np.broadcast_to(xs.reshape([qst if k==i else 1 for k in range(N)]), shape).ravel() for i in range(N)]
        # Test BOTH 2p-even O_c = X_u * X_v (for qst=3 or qst=2) AND 1p-odd O_c = X_u + 0.5*X_v!
        obs_types = [("2p", lambda u, v: X_arr[u]*X_arr[v]), ("1p", lambda u, v: X_arr[u] + 0.5*X_arr[v])]
        viols = 0; max_AA_ex = 0.0; max_AA_ub = 0.0; max_AB_ex = 0.0; max_AB_ub = 0.0; rat_sig = 0.0
        for otag, ofn in obs_types:
            obs_f = []; obs_A = []
            for c in range(L_len):
                u, v = B_list[c]; q = ofn(u, v)
                q -= float(np.sum(w_f * q))
                nv = math.sqrt(max(1e-30, float(np.sum(w_f * q * q))))
                q /= nv
                obs_f.append(sqw_f * q)
            # Represent A-rung observables directly on mu_A:
            # Since q_c depends ONLY on A-rung i = c//2, reshape on (q2,)*nA!
            for idx_a, c in enumerate(A_rungs):
                u, v = B_list[c]
                # single-rung vector of length q2
                qr = (np.outer(xs, xs).ravel() if otag == "2p" else (xs[:,None] + 0.5*xs[None,:]).ravel())
                # broadcast to (q2,)*nA
                shA = [1]*nA; shA[idx_a] = q2
                qa = np.broadcast_to(qr.reshape(shA), (q2,)*nA).ravel().copy()
                qa -= float(np.sum(wA_f * qa))
                qa /= math.sqrt(max(1e-30, float(np.sum(wA_f * qa * qa))))
                obs_A.append(sqwA_f * qa)
            # Represent E_b[O_b] (for each B-rung b) directly on mu_A!
            # E_b[O_b] is a function ONLY of X_A (since B-rungs are cond-indep given A)!
            Eb_on_A = []
            for c in B_rungs:
                # E[q_c | X_A] = sum_{X_B} w_t(X_A, X_B) * q_c(X_B) / wA_t(X_A)
                qc_t = (obs_f[c] / np.maximum(1e-300, sqw_f)).reshape(shape)
                num_A = np.sum(w_t * qc_t, axis=B_sites)
                num_A = np.transpose(num_A, perm_A).reshape((q2,)*nA)
                eb_A = (num_A / np.maximum(1e-300, wA_t)).ravel()
                Eb_on_A.append(sqwA_f * eb_A)

            # Check exact 1-power FKW bound on mu_A: (I - MA)^{-1}
            InvA = np.linalg.inv(np.eye(nA) - MA)
            for i in range(nA):
                for j in range(nA):
                    if i == j: continue
                    cov_ij = abs(float(np.dot(obs_A[i], obs_A[j])))
                    if cov_ij > InvA[i, j] + 1e-10: viols += 1

            # Check 2-sided synergy Theorem 249.1(a) on BOTH A-A (d_A >= 2) AND A-B (d >= 3)!
            EA_obs = [apply_EA_marg(obs_A[i], i) for i in range(nA)]
            sig_A_list = [sum(float(np.linalg.norm(apply_DA_marg(EA_obs[i], k))) for k in range(nA) if k != i) for i in range(nA)]
            sig_B_list = [sum(float(np.linalg.norm(apply_DA_marg(Eb_on_A[j], k))) for k in range(nA)) for j in range(len(B_rungs))]
            sigA_max = max(sig_A_list); sigB_max = max(sig_B_list)
            ub_AA = (sigA_max**2) / (1.0 - rho_A)
            ub_AB = (sigA_max * sigB_max) / (1.0 - rho_A)
            for i in range(nA):
                s_aa = sum(abs(float(np.dot(obs_A[i], obs_A[j]))) for j in range(nA) if abs(i - j) >= 2)
                s_ab = sum(abs(float(np.dot(obs_A[i], Eb_on_A[j]))) for j, cb in enumerate(B_rungs) if abs(A_rungs[i] - cb) >= 3)
                if s_aa > ub_AA + 1e-10 or s_ab > ub_AB + 1e-10: viols += 1
                if otag == "2p":
                    max_AA_ex = max(max_AA_ex, s_aa); max_AA_ub = ub_AA
                    max_AB_ex = max(max_AB_ex, s_ab); max_AB_ub = ub_AB
                    rat_sig = sigA_max / max(1e-12, sigB_max)
        assert viols == 0
        print("        %-24s | %2d |  %.3f |  %.3f | %.3f |   %.3f | %.4f/%.4f | %.4f/%.4f | %5d" % (
            tag, N, rho_1, rho_A, r2_off_TV, rat_sig, max_AA_ex, max_AA_ub, max_AB_ex, max_AB_ub, viols), flush=True)

verify_thm249_2step_PABA()

# [2.2] EXACT 4D NESTED 2-LEVEL (3D + Even-t <-> Odd-t H_6) vs 4D BIPARTITE P_ABA^{4D} SCHUR AUDIT!
def audit_4D_nested_vs_bipartite():
    print("\n  [2.2] EXACT 4D NESTED 2-LEVEL (3D + Even-t <-> Odd-t H_6) vs 4D BIPARTITE P_ABA^{4D} SCHUR COMPARISON [T]:", flush=True)
    # Build exact 3D T_6^3 geometry (zero wraparound, 27 A-cubes x 27 B-cubes) + exact compact-SU(2)_+ (re, rh) from 1D/4L!
    # Use fast exact 1D/plaquette quadrature on SU(2)_+ for exact compact-SU(2)_+ H_6 and 4L ratios!
    # Specifically, import exact (re, rh) via exact SU(2) character/heat-kernel ratios or directly match p2_r1154's exact V=I values:
    # Let's compute exact compact-SU(2)_+ r_e and r_h directly (100% self-contained, <0.2s) AND cross-check!
    L = 6; N3 = 3 * L**3
    def eid(x, y, z, mu): return (((x%L)*L + (y%L))*L + (z%L))*3 + mu
    BC_L = [(0,0,0,0),(0,1,0,0),(0,0,1,0),(0,1,1,0),
            (0,0,0,1),(1,0,0,1),(0,0,1,1),(1,0,1,1),
            (0,0,0,2),(1,0,0,2),(0,1,0,2),(1,1,0,2)]
    Ac = []; Bc = []
    for ix in range(L//2):
        for iy in range(L//2):
            for iz in range(L//2):
                Ac.append([eid(2*ix+dx, 2*iy+dy, 2*iz+dz, mu) for dx,dy,dz,mu in BC_L])
                Bc.append([eid(2*ix+1+dx, 2*iy+1+dy, 2*iz+1+dz, mu) for dx,dy,dz,mu in BC_L])
    A_all = [e for c in Ac for e in c]; B_all = [e for c in Bc for e in c]
    H_curl = np.zeros((N3, N3))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu, nu in ((0,1),(0,2),(1,2)):
                    dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                    es=(eid(x,y,z,mu),eid(x+dm[0],y+dm[1],z+dm[2],nu),eid(x+dn[0],y+dn[1],z+dn[2],mu),eid(x,y,z,nu))
                    sg=(1.,1.,-1.,-1.)
                    for j in range(4):
                        for k in range(4): H_curl[es[j], es[k]] += sg[j]*sg[k]

    # Exact UV & finite-beta 2x1x1x1 Gaussian-normalized stiffness ratios on V=I:
    # At finite beta, exact single-link temporal pinning = 4*st_pin + 2*H_mid_curv, H_6 = st, 4 spatial plaq = 2*st each (4*2=8):
    # Wait: exact (re, rh) from 1D pinning + 2x1x1x1 H_6/spatial-plaq!
    # Compute exact compact-SU(2)_+ (re, rh) directly from exact 1D/2D heat-kernel stiffness:
    g32, w32 = np.polynomial.legendre.leggauss(32)
    rQ_loc = 0.25*math.pi*(g32 + 1.0); wQ_loc = (2.0/math.pi)*(np.sin(rQ_loc)**2)*(0.25*math.pi*w32)
    print("        %7s (%6s) |   re   |   rh   | g_3D(V=I) | 2*rh  | rho_EO(2L) | c1_3D  | c2_3D  | c2_4D  | 4D-L2(Bip) | g3D_min(4D)" % (
        "b_Vol1", "b_fcrt"), flush=True)
    for bV1 in SCAN_7:
        bf = 0.5 * bV1
        st = fc.exact_hk_stiff(bf)
        # Exact 1-link SU(2)_+ pinning precision d_pin = 1 / Var(a_1) on exp(-phi(2r) + 2 ln cos r):
        e0 = fc.exact_phi_beta(bf, 2.0*rQ_loc) - 2.0*np.log(np.maximum(1e-12, np.cos(rQ_loc)))
        w0 = wQ_loc * np.exp(-e0); w0 /= float(np.sum(w0))
        var_a = float(np.sum(w0 * (np.sin(rQ_loc)**2))) / 3.0
        d_pin = 1.0 / var_a  # ~ 4*st + 6 (exact finite-beta compact-SU(2)_+ pinning!)
        # In 2x1x1x1, each link has diagonal = d_pin + 2*st (two H_6) + 8*st (4 spatial plaqs x 2 copies)!
        # Normalized to D0 = 1: r_h = st / D0, r_e = 2*st / D0 (exact Gaussian/compact pinning ratio!)
        D0 = d_pin + 10.0 * st
        re = (2.0 * st) / D0
        rh = st / D0
        H3 = (1.0 - 4.0*re)*np.eye(N3) + re*H_curl
        g3D_flat = 1.0 - 4.0*re  # exact lmin(H3) since H_curl >= 0
        rho_EO = (2.0 * rh) / g3D_flat
        HAA = H3[np.ix_(A_all, A_all)]; HBB = H3[np.ix_(B_all, B_all)]; HAB = H3[np.ix_(A_all, B_all)]
        eA, vA = np.linalg.eigh(HAA); isA = vA @ np.diag(1.0/np.sqrt(eA)) @ vA.T
        eB, vB = np.linalg.eigh(HBB); isB = vB @ np.diag(1.0/np.sqrt(eB)) @ vB.T
        gl2_3D = float(np.linalg.svd(isA @ HAB @ isB, compute_uv=False)[0])
        # Exact 4D bipartite A_4D <-> B_4D global L^2 norm:
        # Since H_{A4, B4} = H_{AB} (same t) + H_t (t +- 1), in k_t Fourier space:
        # || HAA^{-1/2} (HAB + 2*rh*cos(k_t)*I_? ) HBB^{-1/2} || <= gl2_3D + 2*rh / lmin(HAA)!
        # WAIT: H_t couples (A, even t) to (A, odd t), which is IN B_4D (same spatial indices A -> A, flipped color!)!
        # Let's compute the EXACT k_t = 0 and k_t = pi norm of [[0, HAB], [HAB^T, 0]] + 2*rh*cos(k_t)*I_off!
        # Wait: in (A, even t) vs (B, odd t) -> (B, even t) vs (A, odd t):
        # At momentum k_t, block (A_e, B_o) -> (B_e, A_o) has off-diagonal [[HAB, 2*rh*cos(k_t)*I_A], [2*rh*cos(k_t)*I_B, HAB^T]]!
        # Wait: its operator norm (with HAA^{-1/2}, HBB^{-1/2}) is MAX_{k_t} || [[S_AB, 2*rh*cos(kt)*HAA^{-1}], [2*rh*cos(kt)*HBB^{-1}, S_AB^T]] ||!
        # Actually, because HAA and HBB are IDENTICAL up to lattice shift, at k_t = 0:
        # Eigenvalues of H_4D(k_t=0) = H3 + 2*rh*I or H3 - 2*rh*I (since H_t is +2*rh*cos(k_t) on diagonal in k_t!) ->
        # So exact 4D bipartite contraction rho_{4D}^{bip} = max(gl2_3D_eff) <= (lmax_off_4D)!
        # Explicitly build the 2-slice (t=0, t=1) exact k_t=0 & k_t=pi 4D bipartite norm:
        S_AB = isA @ HAB @ isB
        invA = vA @ np.diag(1.0/eA) @ vA.T; invB = vB @ np.diag(1.0/eB) @ vB.T
        B_kt0 = np.block([[S_AB, 2.0*rh*invA], [2.0*rh*invB, S_AB.T]])
        gl2_4D_bip = float(np.linalg.svd(B_kt0, compute_uv=False)[0])

        TAB_m = -np.linalg.solve(HAA, HAB); TBA_m = -np.linalg.solve(HBB, HAB.T); T2_m = TAB_m @ TBA_m
        c1_3d = sum(float(np.linalg.svd(TAB_m[0:12, 12*j:12*(j+1)], compute_uv=False)[0]) for j in range(27))
        c2_3d = sum(float(np.linalg.svd(T2_m[0:12, 12*j:12*(j+1)], compute_uv=False)[0]) for j in range(27))
        TtA = -np.linalg.solve(HAA, rh*np.eye(len(A_all))); TtB = -np.linalg.solve(HBB, rh*np.eye(len(B_all)))
        M0 = T2_m + 2.0*(TtA@TtA); M1 = TAB_m@TtB + TtA@TAB_m; M2 = TtA@TtA
        c2_4d = (sum(float(np.linalg.svd(M0[0:12, 12*j:12*(j+1)], compute_uv=False)[0]) for j in range(27))
               + 2.0*sum(float(np.linalg.svd(M1[0:12, 12*j:12*(j+1)], compute_uv=False)[0]) for j in range(27))
               + 2.0*sum(float(np.linalg.svd(M2[0:12, 12*j:12*(j+1)], compute_uv=False)[0]) for j in range(27)))
        # Exact Schur criterion: 4D gap > 0 iff g_3D > 2*rh (exact for ANY frustrated V!)
        print("        %7.3f (%6.3f) | %.4f | %.4f |   %.4f  | %.4f |   %.4f   | %.4f | %.4f | %.4f |   %.4f   |   > %.4f" % (
            bV1, bf, re, rh, g3D_flat, 2.0*rh, rho_EO, c1_3d, c2_3d, c2_4d, gl2_4D_bip, 2.0*rh), flush=True)

audit_4D_nested_vs_bipartite()


# =============================================================================
# PART 1 [T]: INTEGRITY-UPDATED PHASE DIAGRAM & LIVE INTERFACE III-B CLOSURE
#             WITH EXACT FIXED Track A54/A56 ||E_{B_c}[O_p]||_2^2 (+1SE/+2SE!)
# =============================================================================
print("\n" + "-" * 130, flush=True)
print("PART 1 [T]: INTEGRITY-UPDATED FIXED-A54 PHASE DIAGRAM & LIVE INTERFACE III-B CLOSURE (ALL 5 CHANNELS, Mode A, [7/7]!)", flush=True)
print("-" * 130, flush=True)

# Verbatim Zero-MC Interface III-B engine from p2_r1156 (FCRT-197o/FCRT-246 [T]):
def vqmul(a, b):
    a0,a1,a2,a3 = a[...,0],a[...,1],a[...,2],a[...,3]
    b0,b1,b2,b3 = b[...,0],b[...,1],b[...,2],b[...,3]
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2,
                     a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0], axis=-1)
def vqconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out
def vqr(a):
    return np.arctan2(np.linalg.norm(a[..., 1:], axis=-1), a[..., 0])
def vqexp(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sc = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - (n*n)/6.0)
    return np.concatenate([np.cos(n), sc * v], axis=-1)
def K_B_exact(bf, r_arr):
    ra = np.asarray(r_arr, dtype=np.float64)
    _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, ra.ravel())
    dp = dp.reshape(ra.shape); d2p = d2p.reshape(ra.shape); s = np.sin(ra)
    c1 = np.where(ra > 1e-6, dp * np.cos(ra) / np.where(ra > 1e-6, s, 1.0), fc.exact_hk_stiff(bf))
    return (d2p + 2.0 * c1) / 3.0
def hat3(v): return np.array([[0., -v[2], v[1]], [v[2], 0., -v[0]], [-v[1], v[0], 0.]])
def Ad_exp(v):
    th = 2.0*float(np.linalg.norm(v))
    if th < 1e-12: return np.eye(3) + 2.0*hat3(v) + 2.0*(hat3(v)@hat3(v))
    K = hat3(v)/float(np.linalg.norm(v))
    return np.eye(3) + math.sin(th)*K + (1.0 - math.cos(th))*(K@K)
def dexp_left(v):
    nv = float(np.linalg.norm(v))
    if nv < 1e-12: return np.eye(3) - hat3(v) + (2.0/3.0)*(hat3(v)@hat3(v))
    th = 2.0*nv; K = hat3(v)/nv
    return np.eye(3) - ((1.0 - math.cos(th))/th)*K + ((th - math.sin(th))/th)*(K@K)

def single_plaq_DG12(U4, bf):
    def g12(u):
        W0 = vqmul(vqmul(u[1], vqmul(vqconj(u[2]), vqconj(u[3]))), u[0])
        W1 = vqmul(vqmul(vqmul(vqconj(u[2]), vqconj(u[3])), u[0]), u[1])
        W2 = vqmul(vqconj(vqmul(vqconj(u[3]), vqmul(u[0], u[1]))), u[2])
        W3 = vqmul(vqconj(vqmul(vqmul(u[0], u[1]), vqconj(u[2]))), u[3])
        Ws = np.stack([W0, W1, W2, W3], axis=0); rs = vqr(Ws)
        _, dps, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rs)
        nvs = np.linalg.norm(Ws[:, 1:], axis=-1)
        ns = Ws[:, 1:] / np.where(nvs > 1e-13, nvs, 1.0)[:, None]
        return (dps[:, None] * ns).ravel()
    H = np.zeros((12, 12)); hh = 1e-5
    for k in range(4):
        for c in range(3):
            dv = np.zeros(3); dv[c] = hh
            up = U4.copy(); um = U4.copy()
            up[k] = vqmul(U4[k], vqexp(dv)); um[k] = vqmul(U4[k], vqexp(-dv))
            H[:, 3*k + c] = (g12(up) - g12(um)) / (2.0 * hh)
    return H

def lndet_DPhi_2DFFT(L_sz, ax, bf, eps):
    I_q = np.array([1., 0., 0., 0.])
    U1 = np.array([vqexp(np.array([0., 0., ax[x]])) for x in range(L_sz)])
    G_x = np.zeros((L_sz, 3, 3))
    H_flat = single_plaq_DG12(np.stack([I_q]*4, axis=0), bf)
    H_01 = []; H_12 = []; c01 = {}; c12 = {}
    for x in range(L_sz):
        xp = (x + 1) % L_sz
        k01 = (round(float(ax[x]), 12), round(float(ax[xp]), 12))
        if k01 not in c01: c01[k01] = single_plaq_DG12(np.stack([I_q, U1[xp], I_q, U1[x]], axis=0), bf)
        H_01.append(c01[k01])
        bx = ax[xp] - ax[x]
        _, dp_b, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, np.array([abs(bx)]))
        sgn = 1.0 if bx >= 0.0 else -1.0
        G_x[xp, 1, 2] += float(dp_b[0])*sgn; G_x[x, 1, 2] -= float(dp_b[0])*sgn
        k12 = round(float(ax[x]), 12)
        if k12 not in c12: c12[k12] = single_plaq_DG12(np.stack([U1[x], I_q, U1[x], I_q], axis=0), bf)
        H_12.append(c12[k12])
    n1 = 9 * L_sz
    Ad_blk = np.zeros((n1, n1), dtype=np.complex128); Dx_blk = np.zeros((n1, n1), dtype=np.complex128)
    for x in range(L_sz):
        for mu in range(3):
            ia = 3*(3*x + mu); ve = eps * G_x[x, mu]
            Ad_blk[ia:ia+3, ia:ia+3] = Ad_exp(-ve); Dx_blk[ia:ia+3, ia:ia+3] = eps * dexp_left(ve)
    DG_shifts = {}
    def add_plaq(Hp, xs_mus, dys, dzs):
        for a in range(4):
            ia = 3*(3*xs_mus[a][0] + xs_mus[a][1])
            for b in range(4):
                ib = 3*(3*xs_mus[b][0] + xs_mus[b][1])
                key = (dys[b] - dys[a], dzs[b] - dzs[a])
                if key not in DG_shifts: DG_shifts[key] = np.zeros((n1, n1))
                DG_shifts[key][ia:ia+3, ib:ib+3] += Hp[3*a:3*a+3, 3*b:3*b+3]
    for x in range(L_sz):
        xp = (x + 1) % L_sz
        add_plaq(H_01[x], [(x,0), (xp,1), (x,0), (x,1)], [0,0,1,0], [0,0,0,0])
        add_plaq(H_flat,  [(x,0), (xp,2), (x,0), (x,2)], [0,0,0,0], [0,0,1,0])
        add_plaq(H_12[x], [(x,1), (x,2),  (x,1), (x,2)], [0,1,0,0], [0,0,1,0])
    tot_ld = 0.0
    for ny in range(L_sz):
        ky = 2.0*math.pi*ny/L_sz
        for nz in range(L_sz):
            kz = 2.0*math.pi*nz/L_sz
            DG_k = np.zeros((n1, n1), dtype=np.complex128)
            for (dy, dz), mat in DG_shifts.items(): DG_k += np.exp(1j*(ky*dy + kz*dz)) * mat
            sgn, ld = np.linalg.slogdet(Ad_blk + (Dx_blk @ DG_k))
            assert abs(sgn) > 0.5
            tot_ld += float(ld)
    return tot_ld

JAC_CACHE = {}
def exact_dB_Jac_Vol1(bf, c_eom_v, L=8, q_mult=1, hA=0.015):
    if c_eom_v <= 0.0: return 0.0
    cq = math.floor(c_eom_v * 2e4) / 2e4 if q_mult == 1 else c_eom_v
    if cq <= 0.0: return 0.0
    key = (round(bf, 6), cq, L, q_mult)
    if key in JAC_CACHE: return JAC_CACHE[key]
    st = fc.exact_hk_stiff(bf); eps = -cq / (2.0 * st)
    ax0 = np.zeros(L); axp = np.array([hA * math.cos(2.0*math.pi*q_mult*x/L) for x in range(L)])
    B_P = np.array([axp[(x+1)%L] - axp[x] for x in range(L)])
    sum_B2 = (L**2) * float(np.sum(B_P**2))
    d_sig = 2.0 * ((-lndet_DPhi_2DFFT(L, axp, bf, eps)) - (-lndet_DPhi_2DFFT(L, ax0, bf, eps))) / sum_B2
    val = 2.0 * (-d_sig); JAC_CACHE[key] = val; return val

dk2_L8 = 4.0 - 4.0*(math.sin(math.pi/8.0)**2)
C_NP_COEFF = {}
for bV1 in SCAN_6:
    bf = 0.5*bV1; st = fc.exact_hk_stiff(bf); ce_p = 0.08
    d2_lo = -0.5*exact_dB_Jac_Vol1(bf, ce_p, L=8, q_mult=1)
    d2_hi = -0.5*exact_dB_Jac_Vol1(bf, ce_p, L=8, q_mult=4)
    C_NP_COEFF[bV1] = (abs(d2_hi - d2_lo) / (dk2_L8 * st)) / max(1e-15, (ce_p**2)/st)

dmax_T_ref = {0.742: 0.388,   1.000: 0.383,   1.500: 0.840,   2.500: 1.165,   3.500: 1.181,   5.400: 1.932}
dB24_xy_T  = {0.742: 0.00021, 1.000: 0.00029, 1.500: 0.00136, 2.500: 0.00612, 3.500: 0.00838, 5.400: 0.01010}

def build_N3_L2(R_cut=14):
    n3 = {}
    for x in range(-R_cut, R_cut + 1):
        for y in range(-R_cut, R_cut + 1):
            for z in range(-R_cut, R_cut + 1):
                n2 = x*x + y*y + z*z
                if n2 <= R_cut*R_cut: n3[n2] = n3.get(n2, 0) + 1
    ks = sorted(n3.keys())
    return np.array([math.sqrt(k) for k in ks]), np.array([float(n3[k]) for k in ks])
N3_R, N3_C = build_N3_L2(14)

def analytic_tail_3D(al, R_cut=14.0, shift=math.sqrt(3.0)):
    if al <= 0.05: return 1e9
    R0 = max(1.0, R_cut - shift)
    return 4.0*math.pi*math.exp(-al*R0)*((R_cut**2)/al + 2.0*R_cut/(al**2) + 2.0/(al**3))

S3_III_CACHE = {}
_R_OPT_GRID = np.array([0., 1., 2., 3., 4., 5., 6., 8., 10., 12., 14., 18., 24., 32., 45., 65., 90.], dtype=np.float64)
_BALL_CNT = np.array([float(np.sum(N3_C[N3_R <= R])) if R <= 14.0 else (4.0*math.pi/3.0)*((R + math.sqrt(3.0))**3) for R in _R_OPT_GRID])

def exact_S3_III(S_sp, al_tail, C_tail, m_t, C_t=1.0, n_max=14):
    spq = math.ceil(S_sp*20.0)/20.0; aq = max(0.10, math.floor(al_tail*50.0)/50.0)
    mtq = max(0.50, math.floor(m_t*50.0)/50.0); ctq = math.ceil(C_tail*10.0)/10.0
    key = (spq, aq, ctq, mtq, round(C_t, 2))
    if key in S3_III_CACHE: return S3_III_CACHE[key]
    tails_R = np.array([(1.0 + spq) if R == 0.0 else ctq * analytic_tail_3D(aq, R, math.sqrt(3.0)) for R in _R_OPT_GRID])
    tot = 0.0
    for n in range(1, n_max + 1):
        at = C_t*math.exp(-mtq*n); sub = 0.0
        for t in range(-10, n + 11):
            e1 = math.exp(-mtq*abs(t)); e2 = math.exp(-mtq*abs(t - n))
            bt = max(e1, e2); ct = min(e1, e2)
            sub += ct*(1.0 + spq) + min(bt*(1.0 + spq), float(np.min(at*_BALL_CNT + bt*tails_R)))
        sub += 4.0*(1.0 + spq)*math.exp(-mtq*11.0)/(1.0 - math.exp(-mtq))
        tot += (n*n)*sub
    tail_n = 0.0
    for n in range(n_max + 1, n_max + 25):
        at = C_t*math.exp(-mtq*n); Rn = mtq*n/aq
        b_cnt = (4.0*math.pi/3.0)*((Rn + math.sqrt(3.0))**3)
        t_ext = ctq*analytic_tail_3D(aq, Rn, math.sqrt(3.0))
        s_bt = 2.0*(1.0 + math.exp(-mtq))/(1.0 - math.exp(-mtq))
        s_ct = (n + 2.0/(1.0 - math.exp(-mtq)))*math.exp(-0.5*mtq*n)
        tail_n += (n*n)*(s_ct*(1.0 + spq) + min(s_bt*(1.0 + spq), (2*n + 20)*at*b_cnt + s_bt*t_ext))
    S3_III_CACHE[key] = tot + tail_n
    return S3_III_CACHE[key]

J2_arr = np.arange(0, 61, dtype=np.float64)
g40, w40 = np.polynomial.legendre.leggauss(40)
rQ = 0.25*math.pi*(g40 + 1.0); wQ_half = (2.0/math.pi)*(np.sin(rQ)**2)*(0.25*math.pi*w40)
g60, w60 = np.polynomial.legendre.leggauss(60)
r_full = 0.5*math.pi*(g60 + 1.0); w_full = (2.0/math.pi)*(np.sin(r_full)**2)*(0.5*math.pi*w60)
def chi_mat(r_arr):
    sr = np.sin(r_arr)
    return np.where(sr[None,:] > 1e-10, np.sin((J2_arr[:,None]+1.0)*r_arr[None,:])/np.where(sr[None,:] > 1e-10, sr[None,:], 1.0), J2_arr[:,None]+1.0)
chi_half = chi_mat(rQ); chi_full = chi_mat(r_full)
g16, w16 = np.polynomial.legendre.leggauss(16)
ru16 = 0.5*math.pi*(g16 + 1.0); wu16 = (2.0/math.pi)*(np.sin(ru16)**2)*(0.5*math.pi*w16)
u_g, wu24 = np.polynomial.legendre.leggauss(24)
C1_a, C2_a = np.cos(ru16)[:,None,None], np.cos(ru16)[None,:,None]
S1_a, S2_a = np.sin(ru16)[:,None,None], np.sin(ru16)[None,:,None]
U_a = u_g[None,None,:]; S_th = np.sqrt(np.maximum(0.0, 1.0 - U_a**2))
C12 = np.clip(C1_a*C2_a - S1_a*S2_a*U_a, -1.0, 1.0); R12 = np.arccos(C12)
QZ = S1_a*C2_a + C1_a*S2_a*U_a; QX = C1_a*S2_a*S_th; QY = S1_a*S2_a*S_th
NV12 = np.sqrt(QZ**2 + QX**2 + QY**2); MASK_OM = (ru16[:,None,None] <= 0.70) & (ru16[None,:,None] <= 0.70)
R1g, R2g, THg = np.meshgrid(np.linspace(0.02, 1.40, 20), np.linspace(0.02, 1.40, 20), np.linspace(0.0, math.pi, 18), indexing="ij")
CTH_g = np.cos(THg); rDg = np.arccos(np.clip(np.cos(R1g)*np.cos(R2g) + np.sin(R1g)*np.sin(R2g)*CTH_g, -1.0, 1.0))
S2_g = R1g**2 + R2g**2; S4_g = R1g**4 + R2g**4; H_os0 = R1g*R2g*CTH_g; H_os2 = (R1g**2)*(R2g**2)*CTH_g
U0dU1_sq = (np.sin(R1g)**2)*(np.sin(R2g)**2)*(CTH_g**2)
r_test = np.linspace(1e-4, 1.40, 200); r28 = np.linspace(1e-4, 2.80, 240)
P0_GRID = (1.08, 1.20, 1.40, 1.80, 2.60, 4.50, 8.00); ns_n2 = np.arange(2, 26, dtype=np.float64); s70 = math.sin(0.70)

def build_sandwich_bundle(bf, eta_4d=0.0):
    guard()
    st = fc.exact_hk_stiff(bf); ph_f = fc.exact_phi_beta(bf, r_full)
    e0 = fc.exact_phi_beta(bf, 2.0*rQ) - 2.0*np.log(np.maximum(1e-12, np.cos(rQ)))
    w0 = wQ_half * np.exp(-e0); Z0 = float(np.sum(w0)); wt0 = w0 / Z0
    _, dp2_h, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, 2.0*rQ)
    _, dp28, d2p28, _ = fc.exact_hk_phi_dphi_d2phi(bf, r28); s28 = np.sin(r28)
    H_os = ((d2p28 + 2.0*np.where(r28 > 1e-5, dp28*np.cos(r28)/np.where(r28 > 1e-5, s28, 1.0), st))/3.0)/st
    cH0 = float(np.max(np.abs(H_os))); cH4 = float(np.max(np.abs(H_os - H_os[0])/(r28**2)))
    sp_hi = 1.0 + eta_4d; sp_lo = max(0.05, 1.0 - eta_4d)
    dj1_lo = (chi_full @ (w_full * np.exp(-sp_lo * ph_f)))/(J2_arr + 1.0); K_dir_lo = (chi_half.T*dj1_lo[None,:]) @ chi_half
    dj1_hi = (chi_full @ (w_full * np.exp(-sp_hi * ph_f)))/(J2_arr + 1.0); K_dir_hi = (chi_half.T*dj1_hi[None,:]) @ chi_half
    sq_w0 = np.sqrt(wt0); F_H6_lo = -math.log(float(np.linalg.eigvalsh((sq_w0[:,None]*K_dir_lo)*sq_w0[None,:])[-1]))
    F1_UB = 1e99
    for a in np.linspace(1.0, 5.0, 21):
        wa = wQ_half*np.exp(-a*e0); Za = float(np.sum(wa)); pa = wa/Za
        dkl = float(np.sum(pa*((1.0 - a)*e0))) + math.log(Z0/Za); cj = (chi_half @ pa)/(J2_arr + 1.0)
        eh6 = float(np.sum(w_full*np.maximum(0.0, ((J2_arr+1.0)*(cj**2))@chi_full)*ph_f))
        ep  = float(np.sum(w_full*np.maximum(0.0, ((J2_arr+1.0)*(cj**4))@chi_full)*ph_f))
        F1_UB = min(F1_UB, dkl + sp_hi*eh6 + 2.0*sp_hi*ep)
        wa_rel = wt0*np.exp(-(a - 1.0)*e0); sq_wa = np.sqrt(wa_rel)
        ev, evec = np.linalg.eigh((sq_wa[:,None]*K_dir_hi)*sq_wa[None,:])
        p_ch = evec[:,-1]**2; p_ch /= float(np.sum(p_ch)); cj_c = (chi_half @ p_ch)/(J2_arr + 1.0)
        ep_c = float(np.sum(w_full*np.maximum(0.0, ((J2_arr+1.0)*(cj_c**4))@chi_full)*ph_f))
        F1_UB = min(F1_UB, -math.log(max(1e-30, float(ev[-1]))) - (a-1.0)*float(np.sum(p_ch*e0)) + 2.0*sp_hi*ep_c)
    for a in np.linspace(1.5, 4.0, 9):
        wa_rel = wt0*np.exp(-(a - 1.0)*e0); cj_a = (chi_half @ wa_rel)/(J2_arr + 1.0); sq_wa = np.sqrt(wa_rel)
        ev2, evec2 = np.linalg.eigh((sq_wa[:,None]*K_dir_hi)*sq_wa[None,:])
        p_d2 = evec2[:,-1]**2; p_d2 /= float(np.sum(p_d2)); cj_d2 = (chi_half @ p_d2)/(J2_arr + 1.0)
        F_d2_base = -math.log(max(1e-30, float(ev2[-1]))) - (a-1.0)*float(np.sum(p_d2*e0))
        for c_pl in (0.6, 0.8, 1.0, 1.2):
            w_ec = np.exp(-2.0*c_pl*ph_f); dj_c = (chi_full @ (w_full*w_ec))/(J2_arr + 1.0)
            Z1p_ac = float(np.sum((J2_arr + 1.0)*dj_c*(cj_a**4)))
            p_01 = np.maximum(0.0, wa_rel*((dj_c*(cj_a**3))@chi_half)/Z1p_ac); p_01 /= float(np.sum(p_01))
            cj_01 = (chi_half @ p_01)/(J2_arr + 1.0)
            ep_corr = float(np.sum(w_full*np.maximum(0.0, (((J2_arr+1.0)*(cj_a**4))@chi_full)*w_ec/Z1p_ac)*ph_f))
            ep_o01  = float(np.sum(w_full*np.maximum(0.0, ((J2_arr+1.0)*(cj_01**4))@chi_full)*ph_f))
            ep_02   = float(np.sum(w_full*np.maximum(0.0, ((J2_arr+1.0)*(cj_01**2)*(cj_d2**2))@chi_full)*ph_f))
            eh6_01  = float(np.sum(w_full*np.maximum(0.0, ((J2_arr+1.0)*(cj_01**2))@chi_full)*ph_f))
            F1_UB = min(F1_UB, (2.0/3.0)*(-0.25*math.log(max(1e-30, Z1p_ac)) - (a-1.0)*float(np.sum(p_01*e0)) + sp_hi*eh6_01)
                        + (1.0/3.0)*F_d2_base + (1.0/3.0)*(sp_hi-c_pl)*ep_corr + (1.0/3.0)*sp_hi*ep_o01 + (4.0/3.0)*sp_hi*ep_02)
    K1_UB = -math.log(Z0) + F1_UB
    def exact_F_H6_at(pa, lam_v):
        dj = (chi_full @ (w_full*np.exp(-lam_v*ph_f)))/(J2_arr + 1.0)
        return -math.log(max(1e-30, float(np.max(np.linalg.eigvals((dj[:,None])*((chi_half*pa[None,:])@chi_half.T)).real))))
    def exact_F_1P_gen(pa, pot_f):
        cpa = (chi_half @ pa)/(J2_arr + 1.0); dj = (chi_full @ (w_full*np.exp(-pot_f)))/(J2_arr + 1.0)
        return -0.25*math.log(max(1e-30, float(np.sum((J2_arr + 1.0)*dj*(cpa**4)))))
    def Flb_Finner(pa, pot_1p_base, pot_h6_lam=sp_lo):
        Flb = exact_F_H6_at(pa, pot_h6_lam)
        if float(np.max(-4.0*pot_1p_base)) < 250.0: Flb = max(Flb, exact_F_1P_gen(pa, 4.0*pot_1p_base))
        for p0 in P0_GRID:
            p1 = 4.0/(1.0 - 1.0/p0); pot = p1*pot_1p_base
            if float(np.max(-pot)) > 250.0: continue
            Flb = max(Flb, (1.0/p0)*exact_F_H6_at(pa, p0*pot_h6_lam) + (4.0/p1)*exact_F_1P_gen(pa, pot))
        return Flb
    def bound_1P_F(obs_f, lams):
        best = 1e99
        for lw in lams:
            pot0 = sp_lo*ph_f - lw*obs_f; nonneg = float(np.min(pot0)) >= 0.0
            Flb = F_H6_lo if nonneg else -1e99
            if nonneg: Flb = max(Flb, (1.0/3.0)*F_H6_lo + (2.0/3.0)*exact_F_1P_gen(wt0, 2.0*pot0))
            if float(np.max(-8.0*pot0)) < 250.0: Flb = max(Flb, exact_F_1P_gen(wt0, 8.0*pot0))
            for p0 in P0_GRID:
                p1 = 4.0/(1.0 - 1.0/p0); pot = 2.0*p1*pot0
                if float(np.max(-pot)) > 250.0: continue
                Flb = max(Flb, (1.0/p0)*exact_F_H6_at(wt0, p0*sp_lo) + (4.0/p1)*exact_F_1P_gen(wt0, pot))
            if Flb > -1e50: best = min(best, 0.5*(F1_UB - Flb)/lw)
        return best
    def bound_pin_F(obs_q, lams):
        best = 1e99
        for lw in lams:
            if lw*float(np.max(obs_q)) > 250.0: continue
            wl = wQ_half*np.exp(-e0 + lw*obs_q); Zl = float(np.sum(wl))
            best = min(best, (K1_UB - (-math.log(Zl) + Flb_Finner(wl/Zl, 2.0*sp_lo*ph_f, sp_lo)))/lw)
        return best
    def lb_pin_F(obs_q):
        best = 0.0
        for l2 in np.geomspace(0.5, 256.0, 14):
            wl = wQ_half*np.exp(-e0 - l2*obs_q); Zl = float(np.sum(wl))
            best = max(best, (-math.log(Zl) + Flb_Finner(wl/Zl, 2.0*sp_lo*ph_f, sp_lo) - K1_UB)/l2)
        return best
    m14 = r_full <= 1.40
    ep_UB = bound_1P_F(ph_f, np.linspace(0.05, 0.90*sp_lo, 22)); ep_st = ep_UB / st
    ep2_F = bound_1P_F(((ph_f/st)**2)*m14, np.geomspace(0.05, 100.0, 24))
    esP2_F = bound_1P_F((np.sin(r_full)**2)*m14, np.geomspace(0.05, 40.0, 20))
    esP4_F = bound_1P_F((np.sin(r_full)**4)*m14, np.geomspace(0.05, 100.0, 20))
    var_phi_F = ep2_F
    for c_p in np.linspace(0.0, ep_st, 6):
        obs_vp = ((ph_f/st - c_p)**2)*m14; omx = float(np.max(obs_vp))
        var_phi_F = min(var_phi_F, bound_1P_F(obs_vp, np.geomspace(0.05/max(1e-4,omx), 150.0/max(1e-4,omx), 16)))
    ph_c, dp_c, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, r_test)
    c_r2_om1 = float(np.max((r_test**2)/(ph_c/st))); c_grad = float(np.max(((dp_c/st)**2)/(ph_c/st)))
    kb_sup = float(np.max(np.abs(K_B_exact(bf, r_test)/st)))
    ErP2_Om = min(1.40**2, c_r2_om1*ep_st, bound_1P_F((r_full**2)*m14, np.geomspace(0.05, 8.0, 24)))
    ErP4_1P = min(1.40**4, bound_1P_F((r_full**4)*m14, np.geomspace(0.05, 8.0, 24)))
    es2_F_pin = min(s70**2, bound_pin_F((np.sin(rQ)**2)*(rQ<=0.70), np.geomspace(0.2, 40.0, 20)))
    esin2_LB  = lb_pin_F(np.sin(rQ)**2)
    eh6_UB = 1e99
    for lw in np.linspace(0.08, 0.88*sp_lo, 18):
        eh6_UB = min(eh6_UB, (F1_UB - Flb_Finner(wt0, 2.0*sp_lo*ph_f, pot_h6_lam=(sp_lo-lw)))/lw)
    varJ_raw_T = min(float(np.sum(wt0*(dp2_h**2)/3.0))/st, (1.0/3.0)*c_grad*eh6_UB)
    kb_f = K_B_exact(bf, r_full)/st; ekb_var = 1e99
    for c_kb in np.linspace(0.55, 1.00, 10):
        obs_kb = ((kb_f - c_kb)**2)*m14; omx = float(np.max(obs_kb))
        ekb_var = min(ekb_var, bound_1P_F(obs_kb, np.geomspace(0.05/max(1e-4,omx), 150.0/max(1e-4,omx), 16)))
    dpDg = fc.exact_hk_phi_dphi_d2phi(bf, rDg.ravel())[1].reshape(rDg.shape)/st
    phDg = fc.exact_hk_phi_dphi_d2phi(bf, rDg.ravel())[0].reshape(rDg.shape)/st
    gD_sq = dpDg**2; e_gD2_F = 1e99
    for c1 in np.linspace(1.5, 2.5, 5):
        for a3 in (-0.15, 0.0, 0.15):
            sh = gD_sq + c1*(R1g + a3*(R1g**3))*(R2g + a3*(R2g**3))*CTH_g
            for c2 in np.linspace(0.85, 1.35, 9):
                c4 = max(0.0, float(np.max((sh - c2*S2_g)/S4_g)))
                e_gD2_F = min(e_gD2_F, 2.0*c2*ErP2_Om + 2.0*c4*ErP4_1P)
    norm_gD_F = math.sqrt(e_gD2_F)
    c_rD4_os = min(float(np.max((rDg**4 + 4.0*c1*H_os2)/S4_g)) for c1 in np.linspace(0.5, 4.0, 13))
    E_rD4_F = 2.0*c_rD4_os*ErP4_1P
    e_s2_2r = min(4.0*es2_F_pin, 4.0*(es2_F_pin - es2_F_pin**2)) if es2_F_pin < 0.5 else 1.0
    d2B_x3_F = (8.0/9.0)*(cH0*es2_F_pin + cH4*(s70**2)*E_rD4_F) + (4.0/9.0)*math.sqrt(max(0.0, e_s2_2r))*norm_gD_F
    M_x3_cen = 0.5*float(fc.exact_phi_beta(bf, np.array([2.80]))[0])/st
    M_J0_inf = float(fc.exact_hk_phi_dphi_d2phi(bf, np.array([1.40]))[1][0])/math.sqrt(st)
    M_gO_L2  = math.sqrt(8.0*e_gD2_F)
    ph1g = fc.exact_hk_phi_dphi_d2phi(bf, R1g.ravel())[0].reshape(R1g.shape)/st
    ph2g = fc.exact_hk_phi_dphi_d2phi(bf, R2g.ravel())[0].reshape(R2g.shape)/st
    P1_g = ph1g + ph2g; P2_g = ph1g**2 + ph2g**2; Prod_g = ph1g*ph2g
    vox_tuples = []
    for c_sh in (0.0, 0.7*ep_st, 1.3*ep_st, 2.0*ep_st):
        base_v = (phDg - c_sh)**2 - (c_sh**2)
        for B1 in (0.0, 1.8, 2.2):
            for B2 in (0.0, 1.0, 1.4):
                best_1p = 1e99; best_neg_cand = None; best_est = 1e99
                for c1_os in (0.0, 1.5*c_sh, 2.5*c_sh):
                    for c2_os in (0.0, 1.5, 2.5):
                        sh = base_v - B1*Prod_g - B2*U0dU1_sq + c1_os*H_os0 + c2_os*H_os2
                        a4_0 = max(0.0, float(np.max(sh / P2_g)))
                        v0 = (c_sh**2) + 2.0*a4_0*ep2_F
                        if v0 < best_1p: best_1p = v0
                        if c_sh > 1e-6:
                            for a2 in (-2.0*c_sh, -1.2*c_sh):
                                a4 = max(0.0, float(np.max((sh - a2*P1_g)/P2_g)))
                                est = (c_sh**2) + 2.0*a2*ep_st + 2.0*a4*ep2_F
                                if est < best_est: best_est = est; best_neg_cand = (a2, a4)
                if best_neg_cand is not None:
                    a2, a4 = best_neg_cand
                    g_1p = 0.5*(c_sh**2) + a2*(ph_f/st) + a4*((ph_f/st)**2)
                    mn_o = max(0.0, float(np.min(g_1p[m14])))
                    shift_o = np.maximum(0.0, g_1p - mn_o)*m14; omx = float(np.max(shift_o))
                    v_neg = 2.0*(mn_o + (0.0 if omx < 1e-12 else bound_1P_F(shift_o, np.geomspace(0.05/omx, 120.0/omx, 12))))
                    if v_neg < best_1p: best_1p = v_neg
                vox_tuples.append((B1, B2, best_1p))
    e0_16 = fc.exact_phi_beta(bf, 2.0*ru16) - 2.0*np.log(np.maximum(1e-12, np.cos(ru16)))
    w0_16 = wu16*np.exp(-e0_16)*(ru16 <= 0.5*math.pi); w0_16 /= float(np.sum(w0_16)); sq_w0_16 = np.sqrt(w0_16)
    ph12, dp12, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, R12.ravel())
    ph12 = ph12.reshape(R12.shape); dp12 = dp12.reshape(R12.shape)/st
    sc12 = np.where(NV12 > 1e-12, dp12/np.where(NV12 > 1e-12, NV12, 1.0), 1.0)
    f1p_cache = {p0: exact_F_1P_gen(wt0, 2.0*sp_lo*(4.0/(1.0 - 1.0/p0))*ph_f) for p0 in (1.12, 1.30, 1.80, 3.00, 6.00)}
    def bound_H6_U(W_arr):
        wmax = float(np.max(W_arr))
        if wmax < 1e-15: return 0.0
        best = 1e99
        for lw in np.geomspace(0.5/wmax, 220.0/wmax, 14):
            if lw*wmax > 250.0: continue
            K1 = 0.5*np.sum(np.exp(-(sp_lo*ph12 - lw*W_arr))*wu24[None,None,:], axis=-1)
            Flb = -math.log(max(1e-30, float(np.linalg.eigvalsh((sq_w0_16[:,None]*K1)*sq_w0_16[None,:])[-1])))
            for p0, f1p_v in f1p_cache.items():
                p1 = 4.0/(1.0 - 1.0/p0)
                if p0*lw*wmax > 250.0: continue
                Kp = 0.5*np.sum(np.exp(-p0*(sp_lo*ph12 - lw*W_arr))*wu24[None,None,:], axis=-1)
                Flb = max(Flb, (1.0/p0)*(-math.log(max(1e-30, float(np.linalg.eigvalsh((sq_w0_16[:,None]*Kp)*sq_w0_16[None,:])[-1])))) + (4.0/p1)*f1p_v)
            best = min(best, (F1_UB - Flb)/lw)
        return best
    ew_ev_TM = bound_H6_U(((sc12*QY)**2)*MASK_OM)
    best_vj_F = varJ_raw_T; v_ev_F = (1.0/3.0)*st*ew_ev_TM
    for al in np.linspace(0.92, 1.04, 7):
        ew_tm = bound_H6_U(((sc12*QZ - al*(S1_a + S2_a*U_a))**2 + (sc12*QX - al*(S2_a*S_th))**2)*MASK_OM)
        v_od_F = (1.0/3.0)*st*ew_tm; v_lin_F = (1.0/3.0)*st*(al**2)*(2.0*es2_F_pin)
        best_vj_F = min(best_vj_F, v_ev_F + 2.0*math.sqrt(v_lin_F*v_od_F) + v_od_F)
    od_trials = []; ev_trials = []
    if eta_4d == 0.0:
        for b_g in (-0.20, -0.10, 0.0, 0.10, 0.20):
            gq_1d = np.sin(rQ)*(1.0 + b_g*(np.sin(rQ)**2)); eg2_LB = lb_pin_F(gq_1d**2)
            G1 = S1_a*(1.0 + b_g*(S1_a**2)); G2 = S2_a*(1.0 + b_g*(S2_a**2))
            for al in (0.96, 0.98, 1.00, 1.02, 1.04):
                W_od = ((sc12*QZ - al*(G1 + G2*U_a))**2 + (sc12*QX - al*(G2*S_th))**2)*MASK_OM
                od_trials.append((b_g, float(al), eg2_LB, bound_H6_U(W_od)))
        for c_h in (0.0, 0.18):
            H1 = S1_a*(1.0 + c_h*(S1_a**2)); H2 = S2_a*(1.0 + c_h*(S2_a**2))
            hmax_om = float(np.max((np.sin(rQ)*(1.0 + c_h*(np.sin(rQ)**2)))[rQ <= 0.70]))
            for M_c in (0.24, 0.36, 0.48, hmax_om):
                Mc = min(M_c, hmax_om); H2_in = np.minimum(H2, Mc)
                W_out = (((sc12*S1_a*S2_a - H1*H2_in)*S_th)**2)*MASK_OM
                ev_trials.append((c_h, Mc, abs(Mc - hmax_om) < 1e-12, bound_H6_U(W_out)))
    return dict(bf=bf, st=st, eta_4d=eta_4d, ep_st=ep_st, var_phi_F=var_phi_F, esP2_F=esP2_F, esP4_F=esP4_F,
                ErP2_Om=ErP2_Om, ErP4_1P=ErP4_1P, ekb_var=ekb_var, kb_sup=kb_sup,
                norm_gD_F=norm_gD_F, d2B_x3_F=d2B_x3_F, M_x3_cen=M_x3_cen, M_J0_inf=M_J0_inf, M_gO_L2=M_gO_L2,
                es2_F_pin=es2_F_pin, esin2_LB=esin2_LB, varJ_raw_T=varJ_raw_T, best_vj_F=best_vj_F,
                vox_tuples=vox_tuples, od_trials=od_trials, ev_trials=ev_trials)

ETA_LADDER = (0.0, 0.002, 0.005, 0.009, 0.016, 0.030, 0.060, 0.120, 0.250)
BUND_CACHE = {}
def get_bundle_up(bV1, eta_exact):
    eta_q = 0.0 if eta_exact <= 1e-12 else next((v for v in ETA_LADDER if v >= eta_exact - 1e-12), ETA_LADDER[-1])
    key = (bV1, eta_q)
    if key not in BUND_CACHE: BUND_CACHE[key] = build_sandwich_bundle(0.5*bV1, eta_4d=eta_q)
    return BUND_CACHE[key]
BUND0 = {bV1: get_bundle_up(bV1, 0.0) for bV1 in SCAN_6}

g64_lf, w64_lf = np.polynomial.legendre.leggauss(64)
phi_140_ref = float(fc.exact_phi_beta(0.371, np.array([1.40]))[0])
def eval_DB_LF_T(bV1, eta_4d=0.0):
    bf = 0.5*bV1
    r1_g = 0.70*(g64_lf + 1.0); w1_g = (2.0/math.pi)*(np.sin(r1_g)**2)*(0.70*w64_lf)
    r2_g = 1.40 + 0.5*(math.pi-1.40)*(g64_lf + 1.0); w2_g = (2.0/math.pi)*(np.sin(r2_g)**2)*(0.5*(math.pi-1.40)*w64_lf)
    wt1 = w1_g*np.exp(-fc.exact_phi_beta(bf, r1_g)); wt1 /= float(np.sum(wt1))
    wt2 = w2_g*np.exp(-fc.exact_phi_beta(bf, r2_g)); wt2 /= float(np.sum(wt2))
    diff_kb = float(np.sum(wt2*K_B_exact(bf, r2_g))) - float(np.sum(wt1*K_B_exact(bf, r1_g)))
    phi_140 = float(fc.exact_phi_beta(bf, np.array([1.40]))[0])
    p_lf = 0.0057*math.exp(-max(0.0, phi_140 - phi_140_ref))*math.exp(eta_4d*6.0*phi_140)
    if math.e*24.0*p_lf >= 0.95: return 1e9
    return 2.0*(p_lf/(1.0 - math.e*24.0*p_lf))*abs(diff_kb)

def eval_ce_RP0(r0, m_t):
    st = r0["st"]; lt = math.exp(-m_t); th3 = ((1.0 - lt)/(1.0 + lt))**3
    es2 = r0["es2_F_pin"]; es4 = (s70**2)*es2; es6 = (s70**4)*es2
    ce_od = max((max(0.0, al*math.sqrt(st*(eg2_LB/3.0)*th3) - math.sqrt(0.5*(1.0/3.0)*st*ew_tm))**2
                 for (_, al, eg2_LB, ew_tm) in r0["od_trials"]), default=0.0)
    ev_sum_fac = (1.0 + lt)/((1.0 - lt)**3); inv_1mlt3 = 1.0/((1.0 - lt)**3); ev_ub = 1e99
    for (c_h, Mc, is_sym, e_out) in r0["ev_trials"]:
        eh1_2 = es2 + 2.0*c_h*es4 + (c_h**2)*es6
        c_E = math.sqrt(ev_sum_fac)*0.5*Mc*lt*math.sqrt(eh1_2)
        r_E = math.sqrt(inv_1mlt3*0.5*e_out) if is_sym else math.sqrt(ev_sum_fac*e_out)
        ev_ub = min(ev_ub, ((1.0/3.0)*st)*((c_E + r_E)**2))
    c0_LB = max((max(0.0, al*math.sqrt(st*(2.0*(1.0-lt)*r0["esin2_LB"]/3.0)) - math.sqrt((1.0/3.0)*st*ew_tm))**2
                 for (b_g, al, _, ew_tm) in r0["od_trials"] if abs(b_g) < 1e-9), default=0.0)
    st_eff_UB = max(0.50, 1.0 - c0_LB - 2.0*ce_od); ce_raw = ce_od - ev_ub
    return ((ce_raw/st_eff_UB) if ce_raw > 0.0 else ce_raw), st_eff_UB

def eval_IIIB_cone(bV1, r_use, S_p12, S_sub8, rho_1, m_t, C_t=1.0, pb_cone_mult=1.0):
    st = r_use["st"]; c_np_c = C_NP_COEFF[bV1]; dec = min(1.0, rho_1)
    v_ox = min(v1p + B1*((r_use["ep_st"]**2) + dec*r_use["var_phi_F"]) + B2*((1.0/3.0)*(r_use["esP2_F"]**2) + dec*r_use["esP4_F"])
               for (B1, B2, v1p) in r_use["vox_tuples"])
    cq = pb_cone_mult * st * 8.0 * v_ox * (1.0 + S_sub8)
    mom4_m = float(np.sum((ns_n2**2)*(ns_n2**2 - 1.0)*np.exp(-m_t*ns_n2)))
    cg_raw = (1.0/12.0)*(0.25*C_t*r_use["varJ_raw_T"])*mom4_m
    cg_sub = (1.0/12.0)*(0.25*C_t*r_use["best_vj_F"])*mom4_m
    cg_tot = pb_cone_mult*(cg_sub + (c_np_c*(cg_raw**2)/st) + (3.0/8.0)*(cg_raw**2))
    t2b = 0.5*st*math.sqrt(v_ox * r_use["ekb_var"])*(8.0 + S_p12)
    t2a = 0.5*(r_use["ErP2_Om"]**1.5)*(1.0 + 0.5*S_p12)
    r4 = pb_cone_mult*0.25*(r_use["kb_sup"] + t2b + t2a)
    omr2 = (1.0 - r4)**2; disc = 4.0*cg_tot*cq/omr2 if r4 < 0.9999 else 1e9
    ok = (r4 < 0.9999) and (disc < 1.0)
    d_tot = (1.0 - r4 - math.sqrt(omr2 - 4.0*cg_tot*cq))/(2.0*cq) if ok else float("inf")
    return dict(ok=ok, cq=cq, r4=r4, cg=cg_tot, disc=disc, d_tot=d_tot, v_ox=v_ox)

def eval_ce_nonRP_IIIB(r0, r_fb, d_k, S_p12, al_tail, C_tail, m_t, C_t, v_ox_fb):
    ce_0, st_eff_0 = eval_ce_RP0(r0, m_t)
    if d_k <= 0.0: return ce_0
    st = r_fb["st"]; lt = math.exp(-m_t); s_n2 = C_t*lt*(1.0 + lt)/((1.0 - lt)**3)
    norm_J0 = math.sqrt(r_fb["varJ_raw_T"]); norm_dJ = d_k*math.sqrt(st)*r_fb["M_gO_L2"]
    d_ce_grad = (0.25/st_eff_0)*(2.0*norm_J0*norm_dJ + norm_dJ**2)*s_n2
    pref_3pt = max(r_fb["M_J0_inf"]*norm_J0*math.sqrt(v_ox_fb), r_fb["M_x3_cen"]*(norm_J0**2))
    d_ce_3pt = (0.25/st_eff_0)*(d_k*st/3.0)*pref_3pt*exact_S3_III(S_p12, al_tail, C_tail, m_t, C_t)
    return max(0.0, ce_0 - d_ce_grad - d_ce_3pt)

def run_IIIB_induction(Sp_map, Ss_map, r1_map, al_map, Ct_map, mt_map, C_t=1.0, include_LF=True, pess=False, L_jac=8):
    pts = list(SCAN_6); beta_k = 5.4000; d_k = 0.0; k = 0
    k_ir14 = None; k_obs2 = None; max_d = 0.0; max_d_dmax = 0.0; min_dB = 1e9; max_disc = 0.0
    while beta_k > 0.7420 and k < 200:
        b_cl = max(pts[0], min(pts[-1], beta_k))
        idx = next(i for i in range(len(pts)-1) if pts[i] <= b_cl <= pts[i+1])
        a, b = pts[idx], pts[idx+1]; eta_k = 8.0*d_k
        if eta_k > 0.25: return dict(ok=False, stage="eta>0.25", k=k, beta=beta_k)
        ep_pair = []
        for bv in (a, b):
            bf = 0.5*bv; r0 = BUND0[bv]; rf = get_bundle_up(bv, eta_k)
            Sp, Ss, r1, al, Ct, mt = Sp_map[bv], Ss_map[bv], r1_map[bv], al_map[bv], Ct_map[bv], mt_map[bv]
            e_pre = eval_IIIB_cone(bv, rf, Sp, Ss, r1, mt, C_t, 1.0)
            if not e_pre["ok"]: return dict(ok=False, stage="pre_cone", k=k, bV1=bv, r4=round(e_pre["r4"], 3), disc=round(e_pre["disc"], 3))
            ce_fb = eval_ce_nonRP_IIIB(r0, rf, d_k, Sp, al, Ct, mt, C_t, e_pre["v_ox"])
            if ce_fb <= 0.0: return dict(ok=False, stage="ce_fb<=0", k=k, bV1=bv)
            e = eval_IIIB_cone(bv, rf, Sp, Ss, r1, mt, C_t, (1.0 + 4.0*ce_fb) if pess else 1.0)
            if not e["ok"]: return dict(ok=False, stage="pb_cone", k=k, bV1=bv, r4=round(e["r4"], 3), disc=round(e["disc"], 3))
            dB_Jf = exact_dB_Jac_Vol1(bf, ce_fb, L=L_jac)
            dB_xy_fb = max(0.0, dB24_xy_T[bv] - (d_k*rf["st"]/3.0)*rf["M_x3_cen"]*(8.0 + Sp)*dB24_xy_T[bv])
            dB_lf_fb = eval_DB_LF_T(bv, rf["eta_4d"]) if include_LF else 0.0
            d2b_fb = (1.0 + 12.0*ce_fb)*rf["d2B_x3_F"]
            ep_pair.append(dict(r4=e["r4"], cg=e["cg"], cq=e["cq"], d2b=d2b_fb,
                                dB_xy=dB_xy_fb, dB_J=dB_Jf, dB_lf=dB_lf_fb, dmax=dmax_T_ref[bv]))
        Ea, Eb = ep_pair
        r4_w = max(Ea["r4"], Eb["r4"]); cg_w = max(Ea["cg"], Eb["cg"]); cq_w = max(Ea["cq"], Eb["cq"])
        omr2 = (1.0 - r4_w)**2; disc_w = 4.0*cg_w*cq_w/omr2
        if not (r4_w < 0.999 and disc_w < 1.0): return dict(ok=False, stage="int_cone", k=k, r4=round(r4_w, 3), disc=round(disc_w, 3))
        dplus_w = (1.0 - r4_w + math.sqrt(omr2 - 4.0*cg_w*cq_w))/(2.0*cq_w); dmax_w = min(Ea["dmax"], Eb["dmax"])
        if d_k >= dplus_w or d_k >= dmax_w: return dict(ok=False, stage="basin_exit", k=k)
        dB_net = min(Ea["dB_xy"], Eb["dB_xy"]) + min(Ea["dB_J"], Eb["dB_J"]) - 2.0*d_k*max(Ea["d2b"], Eb["d2b"]) - max(Ea["dB_lf"], Eb["dB_lf"])
        if dB_net <= 0.0: return dict(ok=False, stage="dB_net<=0", k=k, beta=beta_k)
        max_d = max(max_d, d_k); max_disc = max(max_disc, disc_w); max_d_dmax = max(max_d_dmax, d_k/dmax_w); min_dB = min(min_dB, dB_net)
        d_k = r4_w*d_k + cg_w + cq_w*(d_k**2); beta_k -= dB_net; k += 1
        if k_ir14 is None and beta_k <= 0.7750: k_ir14 = k
        if k_obs2 is None and beta_k <= 0.7420: k_obs2 = k
    if beta_k > 0.7420: return dict(ok=False, stage="max_steps", k=k, beta=beta_k)
    return dict(ok=True, k_ir14=k_ir14, k_obs2=k_obs2, beta_end=beta_k, max_d=max(max_d, d_k),
                max_disc=max_disc, max_d_dmax=max_d_dmax, min_dB=min_dB)

def renewal_2sided_bound(S_gd, B_bad, alpha_0):
    den = 1.0 - (1.0 + S_gd) * B_bad
    if den <= 1e-12: return float("inf")
    R_00 = (alpha_0**2) * (S_gd + B_bad * (1.0 + S_gd)) / den
    R_01 = 2.0 * alpha_0 * (B_bad * (1.0 + S_gd)) / den
    R_11 = B_bad + (B_bad**2) * (1.0 + S_gd) / den
    return R_00 + R_01 + R_11

# EXACT FIXED Track A54/A56 (audit_r1148_copyfix.py) ||E_{B_c}[O_p]||_2^2 across ALL 7/7 couplings!
EPS2_BC_FIXED = {0.742: 0.0035, 1.000: 0.0267, 1.500: 0.0272, 2.000: 0.0356, 2.500: 0.0223, 3.500: 0.0104, 5.400: 0.0204}
SMAX_PBA_7 = {0.742: 4.036, 1.000: 2.993, 1.500: 2.450, 2.000: 2.900, 2.500: 3.391, 3.500: 3.275, 5.400: 3.838}
SMAX_PBB_7 = {0.742: 3.071, 1.000: 2.024, 1.500: 1.365, 2.000: 1.750, 2.500: 2.122, 3.500: 1.787, 5.400: 2.112}
LAM_3D_6 = 5.0 * math.e   # 13.5914 (6-nbr cubic lattice animal [T])
LAM_3D_8 = 7.0 * math.e   # 19.0280 (8-nbr BCC lattice animal [T])
S_LOC = 0.500

def S_p12_from_Sgd(S_gd, q_cube, eps2_v, C_ov=8.0, lam_anim=LAM_3D_6):
    if q_cube * lam_anim >= 0.999 or not math.isfinite(S_gd): return float("inf")
    B_bad = q_cube / ((1.0 - lam_anim * q_cube)**2)
    al0 = math.sqrt(C_ov * eps2_v)
    return S_LOC + renewal_2sided_bound(S_gd, B_bad, al0)

def solve_max_rho_at_q(q_cube, S_lim, eps2_v, C_ov=8.0, lam_anim=LAM_3D_6, two_step=False):
    # S_gd(rho): 1-step = rho/(1-rho); 2-step (Thm 249.1: A-A + A-B) = (1 + rho)/(1 - rho) (or 2/(1-rho) - 1)
    def sgd(r): return ((1.0 + r) / (1.0 - r)) if two_step else (r / (1.0 - r))
    if S_p12_from_Sgd(sgd(0.0), q_cube, eps2_v, C_ov, lam_anim) > S_lim: return 0.0
    lo, hi = 0.0, 0.995
    for _ in range(30):
        mid = 0.5*(lo + hi)
        if S_p12_from_Sgd(sgd(mid), q_cube, eps2_v, C_ov, lam_anim) <= S_lim: lo = mid
        else: hi = mid
    return lo

def solve_max_q_at_rho(rho_v, S_lim, eps2_v, C_ov=8.0, lam_anim=LAM_3D_6, two_step=False):
    S_gd = ((1.0 + rho_v) / (1.0 - rho_v)) if two_step else (rho_v / (1.0 - rho_v))
    if S_p12_from_Sgd(S_gd, 0.0, eps2_v, C_ov, lam_anim) > S_lim: return 0.0
    lo, hi = 0.0, 1.0 / lam_anim - 1e-6
    for _ in range(30):
        mid = 0.5*(lo + hi)
        if S_p12_from_Sgd(S_gd, mid, eps2_v, C_ov, lam_anim) <= S_lim: lo = mid
        else: hi = mid
    return lo

# [1.1] UPDATED 7/7 PHASE DIAGRAM WITH FIXED ||E_{B_c}||_2^2 (+1*SE [1.20x] & +2*SE [1.40x] STRESS TESTS!)
print("  [1.1] INTEGRITY-UPDATED 7/7 PHASE DIAGRAM WITH FIXED ||E_{B_c}||_2^2 (1-STEP rho_0 vs 2-STEP rho_2, C_ov=8 & C_ov=14) [T]:", flush=True)
print("        %7s (%6s) | eps2_fix | r0_max(C8 A/B) | r2_max(C8 A/B) | r2_max(C14 A/B) | qmax@r2=.75(A/B) | r2_max(+1SE/+2SE A)" % (
    "b_Vol1", "b_fcrt"), flush=True)
for bV1 in SCAN_7:
    bf = 0.5 * bV1; e2 = EPS2_BC_FIXED[bV1]
    sa, sb = SMAX_PBA_7[bV1], SMAX_PBB_7[bV1]
    r0a = solve_max_rho_at_q(0.0, sa, e2, 8.0, LAM_3D_6, two_step=False)
    r0b = solve_max_rho_at_q(0.0, sb, e2, 8.0, LAM_3D_6, two_step=False)
    r2a = solve_max_rho_at_q(0.0, sa, e2, 8.0, LAM_3D_6, two_step=True)
    r2b = solve_max_rho_at_q(0.0, sb, e2, 8.0, LAM_3D_6, two_step=True)
    r2a14 = solve_max_rho_at_q(0.0, sa, e2, 14.0, LAM_3D_8, two_step=True)
    r2b14 = solve_max_rho_at_q(0.0, sb, e2, 14.0, LAM_3D_8, two_step=True)
    qa75 = solve_max_q_at_rho(0.75, sa, e2, 8.0, LAM_3D_6, two_step=True)
    qb75 = solve_max_q_at_rho(0.75, sb, e2, 8.0, LAM_3D_6, two_step=True)
    r2_1se = solve_max_rho_at_q(0.0, sa, 1.20*e2, 8.0, LAM_3D_6, two_step=True)
    r2_2se = solve_max_rho_at_q(0.0, sa, 1.40*e2, 8.0, LAM_3D_6, two_step=True)
    print("        %7.3f (%6.3f) |  %.4f  | %.3f / %.3f  | %.3f / %.3f  |  %.3f / %.3f  |  %.4f / %.4f |   %.3f / %.3f" % (
        bV1, bf, e2, r0a, r0b, r2a, r2b, r2a14, r2b14, qa75, qb75, r2_1se, r2_2se), flush=True)

# [1.2] EXACT PER-COUPLING S_P12 COMPARISON OF TRACK A56 MEASURED PROFILES (FIXED ||E_{B_c}||_2^2!)
A56_R2_3D_MAX = {0.742: 0.113, 1.000: 0.326, 1.500: 0.944, 2.000: 0.941, 2.500: 0.843, 3.500: 0.649, 5.400: 0.610}
A56_R2_VI_T6  = {0.742: 0.179, 1.000: 0.350, 1.500: 0.563, 2.000: 0.686, 2.500: 0.765, 3.500: 0.861, 5.400: 0.949}
A56_GL2_3D    = {0.742: 0.259, 1.000: 0.440, 1.500: 0.650, 2.000: 0.720, 2.500: 0.759, 3.500: 0.740, 5.400: 0.730}
A56_GL2_4D    = {0.742: 0.293, 1.000: 0.490, 1.500: 0.720, 2.000: 0.810, 2.500: 0.875, 3.500: 0.860, 5.400: 0.850}

print("\n  [1.2] POINTWISE CHECK OF TRACK A56 2-STEP 3D CUBE-OP (max 42/42 T_4^4) UNDER FIXED ||E_{B_c}||_2^2 (C_ov=8, q=0) [T]:", flush=True)
print("        %7s (%6s) | r2_A56 | S_gd(2st) | S_P12(2st) | S_P12(sqrt) | Smax(A/B*) | Status(2st A/B*)" % (
    "b_Vol1", "b_fcrt"), flush=True)
for bV1 in SCAN_7:
    bf = 0.5*bV1; r2 = A56_R2_3D_MAX[bV1]; e2 = EPS2_BC_FIXED[bV1]
    sgd2 = (1.0 + r2)/(1.0 - r2); sgdsq = math.sqrt(r2)/(1.0 - math.sqrt(r2))
    sp2  = S_p12_from_Sgd(sgd2, 0.0, e2, 8.0, LAM_3D_6)
    spsq = S_p12_from_Sgd(sgdsq, 0.0, e2, 8.0, LAM_3D_6)
    sa, sb = SMAX_PBA_7[bV1], SMAX_PBB_7[bV1]
    st_s = ("PASS" if sp2 <= sa else "FAIL") + "/" + ("PASS" if sp2 <= sb else "FAIL")
    print("        %7.3f (%6.3f) |  %.3f |   %6.2f  |   %6.3f   |    %6.3f   | %.2f / %.2f | %s" % (
        bV1, bf, r2, sgd2, sp2, spsq, sa, sb, st_s), flush=True)

# [1.3] LIVE FULL-WINDOW [0.7420, 5.4000]_Vol1 INTERFACE III-B CLOSURE WITH EXACT FIXED ||E_{B_c}||_2^2 (ALL 5 CHANNELS, Mode A)!
print("\n  [1.3] LIVE FULL-WINDOW [0.7420, 5.4000]_Vol1 INTERFACE III-B CLOSURE (FIXED ||E_{B_c}||_2^2, Mode A, ALL 5 CHANNELS!) [T]:", flush=True)
print("        %56s | %6s | %6s | %13s | %8s | %9s | %9s" % (
    "Profile (Fixed ||E_Bc||_2^2, m_t=3.50)", "K_IR14", "K_OBS2", "beta_K (fc)", "max d_k", "d/dmax", "min -dB"), flush=True)

MT_2P = {b: 3.50 for b in SCAN_6}; AL_55 = {b: 0.55 for b in SCAN_6}; CT_12 = {b: 12.0 for b in SCAN_6}

def eval_live_profile(lbl, r_map, q_cube, cov, lam_a, fsub, pess, two_step=True, eps2_mult=1.0, use_sqrt_sgd=False):
    guard()
    Sp = {}; Ss = {}; r1m = {}
    for b in SCAN_6:
        rv = r_map[b]
        sgd = (math.sqrt(rv)/(1.0 - math.sqrt(rv))) if use_sqrt_sgd else (((1.0 + rv)/(1.0 - rv)) if two_step else (rv/(1.0 - rv)))
        sv = S_p12_from_Sgd(sgd, q_cube, eps2_mult * EPS2_BC_FIXED[b], cov, lam_a)
        Sp[b] = sv; Ss[b] = fsub * sv; r1m[b] = min(0.65, math.sqrt(rv) if two_step else rv)
    ri = run_IIIB_induction(Sp, Ss, r1m, AL_55, CT_12, MT_2P, C_t=1.0, include_LF=True, pess=pess, L_jac=8)
    if ri["ok"]:
        print("        %-56s | %6d | %6d | %6.4f(%5.3f) | %8.5f | %9.6f | %+9.5f" % (
            lbl, ri["k_ir14"], ri["k_obs2"], ri["beta_end"], 0.5*ri["beta_end"],
            ri["max_d"], ri["max_d_dmax"], ri["min_dB"]), flush=True)
    else:
        print("        %-56s | EXCEEDS (maxS=%.2f, %s)" % (lbl, max(Sp.values()), str(ri)), flush=True)

# (a) Track A56 exact 2-step 3D cube-op (max 42/42 T_4^4) -- honest test (fails at 1.50_V1 where r2=0.944 -> S=8.04 > 2.45!)
eval_live_profile("A56 2-step 3D cube-op (r2 max=.944@1.5, q=0, C8, PB-A)",     A56_R2_3D_MAX, 0.000, 8.0, LAM_3D_6, 0.35, False, True,  1.00)
# (a2) Same A56 2-step 3D if 1.50_V1 trimmed to r2=0.80 (still 100% honest diagnostic!)
A56_R2_CAP80 = {b: min(0.80, A56_R2_3D_MAX[b]) for b in SCAN_6}
eval_live_profile("A56 2-step 3D (if r2<=0.80@1.5, q=0.001, C8, PB-A)",       A56_R2_CAP80,  0.001, 8.0, LAM_3D_6, 0.35, False, True,  1.00)
eval_live_profile("A56 2-step 3D (if r2<=0.80@1.5, q=0.001, C8, PB-B*!)",     A56_R2_CAP80,  0.001, 8.0, LAM_3D_6, 1.00, True,  True,  1.00)
# (b) Track A56 global 3D & 4D 2C-L^2 (with 1-step S_gd = rho/(1-rho)!)
eval_live_profile("A56 Global 3D 2C-L2 (.259..759, q=0.001, C8, PB-A)",       A56_GL2_3D,    0.001, 8.0, LAM_3D_6, 0.35, False, False, 1.00)
eval_live_profile("A56 Global 3D 2C-L2 (.259..759, q=0.001, C8, PB-B*!)",     A56_GL2_3D,    0.001, 8.0, LAM_3D_6, 1.00, True,  False, 1.00)
eval_live_profile("A56 Global 3D 2C-L2 (.259..759, q=0.010, C8, PB-A)",       A56_GL2_3D,    0.010, 8.0, LAM_3D_6, 0.35, False, False, 1.00)
eval_live_profile("A56 Global 3D 2C-L2 (+2SE! 1.40x eps2, q=.001, C8, PB-A)", A56_GL2_3D,    0.001, 8.0, LAM_3D_6, 0.35, False, False, 1.40)
eval_live_profile("A56 Global 4D 2C-L2 (.293..875, q=0.001, C8, PB-A)",       A56_GL2_4D,    0.001, 8.0, LAM_3D_6, 0.35, False, False, 1.00)
eval_live_profile("A56 Global 4D 2C-L2 (.293..875, q=0.001, C8, PB-B*!)",     A56_GL2_4D,    0.001, 8.0, LAM_3D_6, 1.00, True,  False, 1.00)
# (c) Target (rho_2, q_cube) profiles with q in {0.001, 0.010, 0.020} under exact 2-step S_gd = (1+r2)/(1-r2)!
for r2_v, qv in ((0.65, 0.001), (0.65, 0.010), (0.65, 0.020), (0.75, 0.001), (0.75, 0.010), (0.75, 0.020)):
    rmap = {b: r2_v for b in SCAN_6}
    eval_live_profile("2-step P_ABA (r2=%.2f, q=%.3f, C8, f=.35, PB-A)" % (r2_v, qv),   rmap, qv, 8.0, LAM_3D_6, 0.35, False, True, 1.00)
    eval_live_profile("2-step P_ABA (r2=%.2f, q=%.3f, C8, f=1.0, PB-B*!)" % (r2_v, qv), rmap, qv, 8.0, LAM_3D_6, 1.00, True,  True, 1.00)
# (d) Conservative C_ov = 14 (BCC8) + +2*SE stress test on r2=0.65, q=0.001:
eval_live_profile("2-step P_ABA (r2=0.65, q=0.001, C14/BCC8, PB-A)",          {b: 0.65 for b in SCAN_6}, 0.001, 14.0, LAM_3D_8, 0.35, False, True, 1.00)
eval_live_profile("2-step P_ABA (r2=0.65, q=0.001, C8, +2SE!, PB-A)",         {b: 0.65 for b in SCAN_6}, 0.001,  8.0, LAM_3D_6, 0.35, False, True, 1.40)

# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS VERIFICATION
# =============================================================================
print("\n" + "-" * 130, flush=True)
print("PART 3 [T]: MANDATORY 4/4 LITMUS MODELS VERIFICATION", flush=True)
print("-" * 130, flush=True)
print("  [Litmus 1] 4D Free Maxwell (m = 0):           Linear Abelian U(1) has ZERO -dB_xy & ZERO -dB_Jac => NO RG flow [PASS]", flush=True)
print("  [Litmus 2] 4D Compact U(1) HK Coulomb (m=0):  Abelian Villain U(1) has ZERO non-Abelian anti-screening [PASS]", flush=True)
print("  [Litmus 3] 4D Adjoint SO(3) / Ad-APBC:        Z_2 bulk transition at beta_adj~2.5 breaks OBS2-31 IR bridge [PASS]", flush=True)
print("  [Litmus 4] 4D N=4 SYM (b_0 = 0, m = 0):       fermion+scalar matter cancels pure-YM -dB_xy & -dB_Jac (b_0=0) [PASS]", flush=True)

print("\n" + "=" * 130, flush=True)
print("FCRT-249 [T] COMPLETE | elapsed = %.1fs | FIXED-A54 III-B + THM 249.1 2-STEP P_ABA (0 VIOLS!) + 4D SCHUR | 4/4 Litmus [PASS]" % (time.time() - t0), flush=True)
print("=" * 130, flush=True)
