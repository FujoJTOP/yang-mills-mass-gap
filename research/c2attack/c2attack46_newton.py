# C2ATTACK-46 step 2: is the Newton coefficient criterion SUFFICIENT for LP?
# Decisive control: a_k = 1/(k!)^3  (satisfies Newton: (k/(k+1))^3 <= k/(k+1))
# does 0F2(;1,1;z) = sum z^k/(k!)^3 have all zeros real negative?
import time
t0 = time.time()
def guard(lim=210):
    if time.time() - t0 > lim:
        print("TIME GUARD: abort at %.0fs" % (time.time() - t0)); raise SystemExit(3)

print("EST PEAK: 0.05 GB")
import mpmath as mp
mp.mp.dps = 50

def winding(F, R, npts=480):
    ph = []
    for j in range(npts):
        z = R * mp.e ** (1j * 2 * mp.pi * j / npts)
        v = F(z)
        if v == 0:
            return None
        ph.append(mp.arg(v))
    tot = mp.mpf(0)
    for j in range(npts):
        d = ph[(j + 1) % npts] - ph[j]
        while d > mp.pi:  d -= 2 * mp.pi
        while d < -mp.pi: d += 2 * mp.pi
        tot += d
    return tot / (2 * mp.pi)

def realnegs(F, R, M=3000):
    prev = None; zp = None; out = []
    for j in range(M + 1):
        z = -R + (R - mp.mpf("1e-6")) * mp.mpf(j) / M
        v = F(z)
        if prev is not None and (prev > 0) != (v > 0):
            lo, hi = zp, z
            for _ in range(80):
                mid = (lo + hi) / 2
                if (F(lo) > 0) == (F(mid) > 0): lo = mid
                else: hi = mid
            out.append((lo + hi) / 2)
        prev, zp = v, z
    return out

def mk_of2(K=140):
    F = [mp.mpf(1) / mp.factorial(k) ** 3 for k in range(K + 1)]
    def f(z):
        s = mp.mpf(0); zp = mp.mpf(1)
        for ak in F:
            s += ak * zp; zp *= z
        return s
    return f

def mk_of1(K=200):
    F = [mp.mpf(1) / mp.factorial(k) ** 2 for k in range(K + 1)]
    return mk_of2.__wrapped__ if False else (lambda z: sum(a * z ** k for k, a in enumerate(F)))

def mk_G(m, beta, N=420):
    I0 = mp.besseli(0, beta)
    c = [mp.besseli(n, beta) / I0 for n in range(N)]
    def f(z):
        x = 2 * z - 1
        s = c[0] ** m * mp.mpf(1)
        # T_n via recurrence
        Tp, Tc = mp.mpf(1), x
        s += 2 * c[1] ** m * Tc
        for n in range(1, N - 1):
            if n % 25 == 0: guard()
            Tn = 2 * x * Tc - Tp
            s += 2 * c[n + 1] ** m * Tn
            Tp, Tc = Tc, Tn
        return s
    return f

print("=" * 78)
print("TEST 1  control: 0F1(;1;z)=I_0(2 sqrt z),  a_k=1/(k!)^2  -> zeros ALL real negative?")
print("=" * 78)
f1 = mk_of1()
for R in (mp.mpf(20), mp.mpf(120)):
    print("  R=%-5s wind=%-6s #negzeros=%d" % (mp.nstr(R, 4), mp.nstr(winding(f1, R), 6), len(realnegs(f1, R))))

print()
print("=" * 78)
print("TEST 2  decisive: 0F2(;1,1;z)=sum z^k/(k!)^3 ,  a_k=1/(k!)^3")
print("        Newton: a_k^2/(a_{k-1}a_{k+1}) = ((k+1)/k)^3 >= (k+1)/k  OK")
print("=" * 78)
f2 = mk_of2()
for R in (mp.mpf(30), mp.mpf(120), mp.mpf(400)):
    w = winding(f2, R); zs = realnegs(f2, R)
    print("  R=%-6s wind=%-8s #negzeros=%-3d  first: %s" %
          (mp.nstr(R, 4), mp.nstr(w, 6), len(zs),
           " ".join(mp.nstr(x, 7) for x in zs[:4])))

print()
print("=" * 78)
print("TEST 3  LP of G_m itself, m=3 beta=1 (bigger disks)")
print("=" * 78)
g3 = mk_G(3, mp.mpf(1))
for R in (mp.mpf(20), mp.mpf(120)):
    w = winding(g3, R); zs = realnegs(g3, R)
    print("  R=%-6s wind=%-8s #negzeros=%-3d  first: %s" %
          (mp.nstr(R, 4), mp.nstr(w, 6), len(zs),
           " ".join(mp.nstr(x, 7) for x in zs[:5])))

print()
print("elapsed %.1fs" % (time.time() - t0))
