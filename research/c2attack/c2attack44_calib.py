# C2ATTACK-44 calibration: is the project's psi = -d/dbeta log Z  or  -(1/beta) log P_m ?
# (A) "density reading":  psi_A = -(1/beta) log P_m(theta),  P_m = sum_n c_n^m e^{in theta}
#     => Delta_A(s) = (1/beta) log[ P_m(s) / P_m(pi-s) ]
# (B) "project reading":  psi_B = -d/dbeta log Z_beta(theta),
#     Z_beta(theta) = sum_{n>=1} n I_n^m sin(n theta)/sin(theta)   (C2ATTACK-25 1.1)
#     => R_m(s) = Z(pi-s)/Z(s),  Delta_B(s) = -d/dbeta log R_m(s)
# Cross-check (B) against C2ATTACK-25's closed psi formula and against the
# recorded ledger numbers (C2ATTACK-25 V1/V3, C2ATTACK-21 4).
import time
t0 = time.time()
def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs  %s" % (time.time() - t0, tag))
        raise SystemExit(3)

# EST PEAK: a few thousand mpf objects, < 1e-4 GB
print("EST PEAK: 0.0002 GB (scalars only, no arrays)")

import mpmath as mp
mp.mp.dps = 60

def cv(beta, N):
    I0 = mp.besseli(0, beta)
    return [mp.besseli(n, beta) / I0 for n in range(0, N + 1)]

def Pfun(cs, m, th):
    return 1 + 2 * mp.fsum([cs[n]**m * mp.cos(n * th) for n in range(1, len(cs))])

def dP(cs, m, th):
    return -2 * mp.fsum([n * cs[n]**m * mp.sin(n * th) for n in range(1, len(cs))])

def ddP(cs, m, th):
    return -2 * mp.fsum([n * n * cs[n]**m * mp.cos(n * th) for n in range(1, len(cs))])

def Zfun(beta, m, th, N):
    # sum n I_n^m sin(n th) / sin(th), with the e^{-beta m}(2/beta)^m prefactor dropped
    s = mp.fsum([n * mp.besseli(n, beta)**m * mp.sin(n * th) for n in range(1, N + 1)])
    return s / mp.sin(th)

def psi_closed(beta, m, th, N):
    # C2ATTACK-25 1.1 formula for psi = -d/dbeta log Z (prefactor included, theta-indep const kept)
    num = mp.fsum([n * mp.besseli(n, beta)**(m - 1) *
                   (mp.besseli(n - 1, beta) + mp.besseli(n + 1, beta)) / 2 *
                   mp.sin(n * th) for n in range(1, N + 1)])
    den = mp.fsum([n * mp.besseli(n, beta)**m * mp.sin(n * th) for n in range(1, N + 1)])
    return m * (1 + 1 / beta) - m * num / den

def DeltaProj(m, s, beta, N):
    """(B) Delta = -d/dbeta log[ Z(pi-s)/Z(s) ]  (numerical beta-derivative)"""
    f = lambda b: mp.log(Zfun(b, m, mp.pi - s, N) / Zfun(b, m, s, N))
    return -mp.diff(f, beta)

def DeltaProjLimit0(m, beta, N):
    """(B) at s=0+: R = -P_m''(pi)/P_m''(0), Delta = -d/dbeta log R"""
    def R(b):
        cs = cv(b, N)
        return -ddP(cs, m, mp.pi) / ddP(cs, m, mp.mpf(0))
    return -mp.diff(lambda b: mp.log(R(b)), beta)

def DeltaDens(m, s, beta, N):
    """(A) Delta = (1/beta) log[ P_m(s)/P_m(pi-s) ]"""
    cs = cv(beta, N)
    return mp.log(Pfun(cs, m, s) / Pfun(cs, m, mp.pi - s)) / beta

def DeltaDensLimit0(m, beta, N):
    cs = cv(beta, N)
    return mp.log(Pfun(cs, m, mp.mpf(0)) / Pfun(cs, m, mp.pi)) / beta

def Qproj(m, s, beta, N):
    """R_m(s) * e^{2 beta cos s} = Q_m  (C2ATTACK-25 1.1)"""
    cs = cv(beta, N)
    return (dP(cs, m, mp.pi - s) / dP(cs, m, s)) * mp.e**(2 * beta * mp.cos(s))

def scoreRatio(m, s, beta, N):
    cs = cv(beta, N)
    Kpi = -dP(cs, m, mp.pi - s) / Pfun(cs, m, mp.pi - s)
    Ks = -dP(cs, m, s) / Pfun(cs, m, s)
    return Kpi / Ks

def DensRatio(m, s, beta, N):
    cs = cv(beta, N)
    return Pfun(cs, m, mp.pi - s) / Pfun(cs, m, s)

def dBetaDelta(m, s, beta, N):
    return mp.diff(lambda b: DeltaProj(m, s, b, N), beta)

def VarCond(m, th, beta, N):
    """Var_{mu_theta}(S_W) = d^2/dbeta^2 log Z_beta(theta)"""
    return mp.diff(lambda b: mp.log(Zfun(b, m, th, N)), beta, 2)

print("=" * 78)
print("[0] calibrations on m=1 (must be exact: Delta_1 = 2 cos s in BOTH readings)")
for beta in [mp.mpf(0.5), mp.mpf(2.3)]:
    s = mp.mpf('0.7')
    print("  beta=%-5s  s=0.7   DeltaProj=%.15f   DeltaDens=%.15f   2cos s=%.15f"
          % (beta, float(DeltaProj(1, s, beta, 60)), float(DeltaDens(1, s, beta, 60)),
             float(2 * mp.cos(s))))
guard("0")

print("=" * 78)
print("[1] RECORDED ledger numbers (C2ATTACK-25 V1: beta=1, s=0.5, m=2/4/9)")
rec = {2: mp.mpf('0.75890140381'), 4: mp.mpf('0.086293767218'), 9: mp.mpf('0.000155213668')}
beta = mp.mpf(1); s = mp.mpf('0.5')
print("   %-3s %-24s %-24s %-24s" % ("m", "Delta_PROJECT(B)", "Delta_DENSITY(A)", "recorded"))
for m in [2, 4, 9]:
    N = 120
    dP_ = DeltaProj(m, s, beta, N)
    dD_ = DeltaDens(m, s, beta, N)
    print("   %-3d %-24.15g %-24.15g %-24.15g    ratio A/rec = %s"
          % (m, float(dP_), float(dD_), float(rec[m]), mp.nstr(dD_ / rec[m], 6)))
guard("1")

print("=" * 78)
print("[2] RECORDED Delta_4(0) (C2ATTACK-25 V3 / C2ATTACK-21 4.3): beta=1,2.3,10,20")
rec0 = {mp.mpf(1): mp.mpf('0.0983334'), mp.mpf('2.3'): mp.mpf('0.523806'),
        mp.mpf(10): mp.mpf('1.062610'), mp.mpf(20): mp.mpf('1.119553')}
print("   %-6s %-22s %-22s %-18s" % ("beta", "Delta_B(0) [project]", "Delta_A(0) [density]", "recorded"))
for b in [mp.mpf(1), mp.mpf('2.3'), mp.mpf(10), mp.mpf(20)]:
    N = 80 if b <= 3 else 220
    db = DeltaProjLimit0(4, b, N)
    da = DeltaDensLimit0(4, b, N)
    print("   %-6s %-22.15g %-22.15g %-18.15g  A/rec=%s"
          % (b, float(db), float(da), float(rec0[b]), mp.nstr(da / rec0[b], 6)))
    guard("2")

print("=" * 78)
print("[3] C2ATTACK-25 2.4 item 3: m=2, beta=20, s=pi/6, recorded 1.4126989")
b = mp.mpf(20); s = mp.pi / 6
print("   project(B) = %.10f   density(A) = %.10f   2(c-s0) = %.10f"
      % (float(DeltaProj(2, s, b, 220)), float(DeltaDens(2, s, b, 220)),
         float(2 * (mp.cos(s / 2) - mp.sin(s / 2)))))
guard("3")

print("=" * 78)
print("[4] Q_m = R_m e^{2 beta cos s}  (SU(2) density-ratio lemma claim: Q_m >= 1)")
print("   %-5s %-7s %-8s %-16s %-16s %-16s" % ("m", "beta", "s", "Q_m", "R^proj/c", "score ratio"))
worstq = mp.mpf(1); worstpt = None
for m in [2, 4, 9]:
    for b in [mp.mpf('0.1'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(10), mp.mpf(20)]:
        N = 80 if b <= 3 else 220
        for s in [mp.mpf('1e-6'), mp.mpf('0.1'), mp.mpf('0.5'), mp.mpf(1.0), mp.mpf('1.4')]:
            q = Qproj(m, s, b, N)
            c = mp.e**(-2 * b * mp.cos(s))
            sc = scoreRatio(m, s, b, N)
            if q < worstq:
                worstq = q; worstpt = (m, b, s)
            print("   %-5d %-7s %-8s %-16.8g %-16.8g %-16.8g"
                  % (m, b, s, float(q), float(q), float(sc)))
            guard("4")
print("   MIN Q_m over grid = %s at (m,beta,s)=%s" % (mp.nstr(worstq, 10), worstpt))

print("=" * 78)
print("[5] is Delta monotone increasing in beta?  dDelta/dbeta  (needed: G=logR+2 beta cos s concave)")
print("   %-4s %-7s %-9s %-18s %-18s" % ("m", "beta", "s", "dDelta/dbeta", "Var_s - Var_pi-s"))
for m in [4]:
    for b in [mp.mpf(1), mp.mpf('2.3'), mp.mpf(10)]:
        N = 80 if b <= 3 else 220
        for s in [mp.mpf('1e-4'), mp.mpf('0.3'), mp.mpf('0.8'), mp.mpf('1.2')]:
            dd = dBetaDelta(m, s, b, N)
            vv = VarCond(m, s, b, N) - VarCond(m, mp.pi - s, b, N)
            print("   %-4d %-7s %-9s %-18.10g %-18.10g" % (m, b, s, float(dd), float(vv)))
            guard("5")

print("=" * 78)
print("[6] pointwise (P) check on the project reading: Delta_B(s)/(2cos s) <= 1 ?")
for m in [4]:
    for b in [mp.mpf(1), mp.mpf('2.3'), mp.mpf(10)]:
        N = 80 if b <= 3 else 220
        mx = mp.mpf(0); arg = None
        for k in range(0, 21):
            s = mp.pi / 2 * k / 20
            if s == 0:
                d = DeltaProjLimit0(m, b, N)
            else:
                d = DeltaProj(m, s, b, N)
            r = d / (2 * mp.cos(s))
            if r > mx:
                mx = r; arg = s
        print("   m=%d beta=%-5s  max_s Delta/(2cos s) = %.10f  at s=%s"
              % (m, b, float(mx), mp.nstr(arg, 6)))
        guard("6")

print("=" * 78)
print("DONE in %.1f s" % (time.time() - t0))
