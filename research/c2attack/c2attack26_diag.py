# c2attack26_diag.py -- C2ATTACK-26 diagnostics.
#  (0) machinery checks: m=1 identity R = e^{-2 beta cos s};  m=2 closed form R(0)=beta/I_1(2 beta)
#  (1) slack profile Lambda(s,beta) = [Delta(s,beta)-Delta_phi(s)] / K_b(s), K_b = 2cos s - Delta_phi(s)
#  (2) corner behaviour s = pi/2 - t
#  (3) beta-monotonicity of Delta  (Var_s - Var_{pi-s})
#  (4) m-monotonicity of Delta (Delta_1 = 2 cos s)
# Conventions: a_n = n (e^{-beta} I_n)^m  (the e^{m beta} factor is dropped: ratios and d/dbeta of
#   log D are unaffected);  D(theta) = sum a_n chi_n;  R(s) = P(pi-s)/P(s), P(theta)=sum a_n sin(n theta).
import time
import mpmath as mp

mp.mp.dps = 55
t0 = time.time()
print("EST PEAK: 0.0000 GB (mpmath scalars)")
PI = mp.pi


def guard(tag=""):
    if time.time() - t0 > 195:
        print("TIME GUARD(%s) at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def ive_list(beta, nmax):
    e = mp.e ** (-beta)
    return [mp.besseli(n, beta) * e for n in range(nmax + 1)]


def avec(ive, m, nmax):
    return [mp.mpf(0)] + [mp.mpf(n) * ive[n] ** m for n in range(1, nmax + 1)]


def Psum(a, theta, nmax):
    if theta == 0:
        return mp.mpf(0)
    tot = mp.mpf(0)
    for n in range(1, nmax + 1):
        tot += a[n] * mp.sin(n * theta)
    return tot


def Dfun(a, theta, nmax):
    if theta == 0:
        return sum(mp.mpf(n) * a[n] for n in range(1, nmax + 1))
    if theta == PI:
        return sum(mp.mpf(n) * a[n] * ((-1) ** (n + 1)) for n in range(1, nmax + 1))
    return Psum(a, theta, nmax) / mp.sin(theta)


def Rfun(a, s, nmax):
    if s == 0:
        num = sum(mp.mpf(n) * a[n] * ((-1) ** (n + 1)) for n in range(1, nmax + 1))
        return num / Dfun(a, 0, nmax)
    if s == PI / 2:
        return mp.mpf(1)
    return Psum(a, PI - s, nmax) / Psum(a, s, nmax)


def Delta_phi(s, m):
    return 2 * m * mp.sin(PI / (2 * m)) * mp.sin((PI / 2 - s) / m)


def Kb(s, m):
    return 2 * mp.cos(s) - Delta_phi(s, m)


def nmax_for(beta):
    return int(3.4 * float(beta)) + 70


print("\n== (0) machinery checks ==")
for bs in ["0.7", "3", "12"]:
    beta = mp.mpf(bs)
    NM = nmax_for(beta)
    ive = ive_list(beta, NM)
    a1 = avec(ive, 1, NM)
    for ss in ["0.4", "1.1"]:
        s = mp.mpf(ss)
        lhs = Rfun(a1, s, NM)
        rhs = mp.e ** (-2 * beta * mp.cos(s))
        print("   beta=%-4s m=1 s=%-4s  R=%-24s e^{-2b cos s}=%-24s rel=%s" % (
            bs, ss, mp.nstr(lhs, 18), mp.nstr(rhs, 18), mp.nstr(abs(lhs / rhs - 1), 3)))
    a2 = avec(ive, 2, NM)
    lhs = Rfun(a2, 0, NM)
    rhs = beta / mp.besseli(1, 2 * beta)
    print("   beta=%-4s m=2 s=0     R=%-24s beta/I1(2beta)=%-24s rel=%s" % (
        bs, mp.nstr(lhs, 18), mp.nstr(rhs, 18), mp.nstr(abs(lhs / rhs - 1), 3)))
    guard("chk")

BETAS = ["0.2", "0.5", "0.9", "1.4", "2", "2.7", "3.5", "4.5", "6", "8", "10", "13", "17", "22", "30", "40", "55", "75"]
MS = (4, 9, 16)
NS = 24

print("\n== (1) sup_s Lambda, min_s Q, min_s K/(2cos s), e(0) = Delta(0)-Delta_phi(0) ==")
for m in MS:
    print("  -- m=%d  Dphi(0)=%s --" % (m, mp.nstr(2 * m * mp.sin(PI / (2 * m)), 10)))
    print("   beta    min_s Q          min K/(2cos s)   sup_s Lambda   argmax    e(0)         R<=1")
    for bs in BETAS:
        beta = mp.mpf(bs)
        NM = nmax_for(beta)
        h = beta * mp.mpf('1e-7')
        ive0 = ive_list(beta, NM)
        ivep = ive_list(beta + h, NM)
        ivem = ive_list(beta - h, NM)
        a0 = avec(ive0, m, NM)
        ap = avec(ivep, m, NM)
        am = avec(ivem, m, NM)
        minQ = None
        minRel = None
        maxL = mp.mpf(-1e9)
        argL = 0
        rle1 = True
        for j in range(NS + 1):
            s = (PI / 2) * mp.mpf(j) / NS
            cs = mp.cos(s)
            R = Rfun(a0, s, NM)
            Q = R * mp.e ** (2 * beta * cs)
            th = PI - s
            ps = -(Dfun(ap, s, NM) - Dfun(am, s, NM)) / Dfun(a0, s, NM) / (2 * h)
            pt = -(Dfun(ap, th, NM) - Dfun(am, th, NM)) / Dfun(a0, th, NM) / (2 * h)
            Delta = pt - ps
            rel = (2 * cs - Delta) / (2 * cs) if cs > 0 else mp.mpf(1)
            kv = Kb(s, m)
            L = (Delta - Delta_phi(s, m)) / kv if kv != 0 else mp.mpf(0)
            if minQ is None or Q < minQ[0]:
                minQ = (Q, s)
            if minRel is None or rel < minRel[0]:
                minRel = (rel, s)
            if L > maxL:
                maxL, argL = L, s
            if R > 1 + mp.mpf('1e-18'):
                rle1 = False
        ps0 = -(Dfun(ap, 0, NM) - Dfun(am, 0, NM)) / Dfun(a0, 0, NM) / (2 * h)
        ptpi = -(Dfun(ap, PI, NM) - Dfun(am, PI, NM)) / Dfun(a0, PI, NM) / (2 * h)
        e0 = (ptpi - ps0) - Delta_phi(0, m)
        print("   %-6s  %-16s  %-16s  %-13s  %-8s  %-11s  %s" % (
            bs, mp.nstr(minQ[0], 10), mp.nstr(minRel[0], 10), mp.nstr(maxL, 8),
            mp.nstr(argL, 4), mp.nstr(e0, 8), "yes" if rle1 else "NO"))
        guard("m%d %s" % (m, bs))

print("\n== (2) corner: s = pi/2 - t ;  e = Delta-Delta_phi, K=2cos s-Delta_phi, L=e/K ==")
for m in (4, 9):
    for bs in ["2", "10", "55"]:
        beta = mp.mpf(bs)
        NM = nmax_for(beta)
        h = beta * mp.mpf('1e-7')
        ive0 = ive_list(beta, NM)
        ivep = ive_list(beta + h, NM)
        ivem = ive_list(beta - h, NM)
        a0 = avec(ive0, m, NM)
        ap = avec(ivep, m, NM)
        am = avec(ivem, m, NM)
        out = []
        for ts in ["0.4", "0.2", "0.1", "0.05", "0.02"]:
            s = PI / 2 - mp.mpf(ts)
            th = PI - s
            ps = -(Dfun(ap, s, NM) - Dfun(am, s, NM)) / Dfun(a0, s, NM) / (2 * h)
            pt = -(Dfun(ap, th, NM) - Dfun(am, th, NM)) / Dfun(a0, th, NM) / (2 * h)
            Delta = pt - ps
            e = Delta - Delta_phi(s, m)
            out.append("t=%s:e=%s,L=%s" % (ts, mp.nstr(e, 6), mp.nstr(e / Kb(s, m), 5)))
        print("   m=%d beta=%-3s  %s" % (m, bs, " | ".join(out)))
        guard("corner")

print("\n== (3) beta-monotonicity of Delta:  Var_s - Var_{pi-s} ==")
for m in (4, 9):
    for bs in ["1", "3", "10", "30"]:
        beta = mp.mpf(bs)
        NM = nmax_for(beta)
        h = beta * mp.mpf('1e-6')
        ive0 = ive_list(beta, NM)
        ivep = ive_list(beta + h, NM)
        ivem = ive_list(beta - h, NM)
        a0 = avec(ive0, m, NM)
        ap = avec(ivep, m, NM)
        am = avec(ivem, m, NM)
        out = []
        for ss in ["0.4", "1.0", "1.4"]:
            s = mp.mpf(ss)
            v = []
            for th in (s, PI - s):
                l0 = mp.log(Dfun(a0, th, NM))
                lp = mp.log(Dfun(ap, th, NM))
                lm = mp.log(Dfun(am, th, NM))
                v.append((lp - 2 * l0 + lm) / h ** 2)
            out.append("s=%s:V_s-V_ps=%s" % (ss, mp.nstr(v[0] - v[1], 6)))
        print("   m=%d beta=%-3s  %s" % (m, bs, " | ".join(out)))
        guard("mono")

print("\n== (4) m-monotonicity of Delta at fixed (beta,s);  Delta_1 = 2cos s ==")
for bs in ["1", "10"]:
    beta = mp.mpf(bs)
    NM = nmax_for(beta)
    h = beta * mp.mpf('1e-7')
    ive0 = ive_list(beta, NM)
    ivep = ive_list(beta + h, NM)
    ivem = ive_list(beta - h, NM)
    for ss in ["0.4", "1.2"]:
        s = mp.mpf(ss)
        row = []
        for m in range(1, 13):
            am = avec(ivem, m, NM)
            ap = avec(ivep, m, NM)
            a0 = avec(ive0, m, NM)
            ps_ = -(Dfun(ap, s, NM) - Dfun(am, s, NM)) / Dfun(a0, s, NM) / (2 * h)
            pt_ = -(Dfun(ap, PI - s, NM) - Dfun(am, PI - s, NM)) / Dfun(a0, PI - s, NM) / (2 * h)
            row.append(pt_ - ps_)
        print("   beta=%-3s s=%-4s Delta_m (m=1..12): %s" % (
            bs, ss, "  ".join(mp.nstr(x, 8) for x in row)))
        print("        2cos s = %s" % mp.nstr(2 * mp.cos(s), 10))
        guard("monoM")

print("\ndone %.1fs" % (time.time() - t0))
