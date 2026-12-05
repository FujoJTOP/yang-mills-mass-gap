# C2ATTACK-45 / step 2
# The exact identities for u_k, verified to (40-dps) precision on a finite
# four-level fibre model, plus supporting structural checks.
#
# Abstract model (keeps every ingredient of the 4D statement):
#   levels 0..3 with sizes n_l, blocking p_l(i) = i mod n_{l+1} (fibres, counting measure)
#   B_l A(y)   = -ln sum_{i in fibre y} exp(-A(i))                (exact marginalisation)
#   pi_l       = linear functional with pi_l(const) = 0, sup-norm <= 16/(3pi)
#   s_W        = strictly positive level-0 function with pi_0(s_W) = 1
#   A_0 = beta s_W,  R with pi_0(R) = 0,  S_t = A_0 + t R
#   g(t) := pi_1(B_0(A_0 + tR)),   u := g(1) - g(0)
#
# Identities under test
#   (Id1)  u = int_0^1 pi_1( E_{S_t}[R|.] ) dt                     [g'(t)=pi_1(E_{S_t}R)]
#   (Id2)  u = pi_1( E_{A_0}[R|.] ) - int_0^1 (1-t) pi_1( Var_{S_t}(R|.) ) dt
#   (Id3)  d/dt E_{S_t}[R|.] = -Var_{S_t}(R|.)   (<=> g''(t) = -pi_1(Var_t))
#   (Bnd)  |u| <= (8/(3pi)) * osc(R)          [via |u| <= (16/(3pi))||Y||_inf, ||Y||_inf<=osc(R)/2]
#   (SB)   R block constant => Y = R EXACTLY, so u = pi_1(R): same ||R||, either sign
#   (LO)   u_1 = beta*(a(2)-a(1)) + O(beta^2),  a(m) = pi(E_0[s_W| m-fold block])
#   (SG)   u_k <= 0 for all k  <=>  pi(S_K) <= f^K(beta) for all K        (f nondecreasing)
#
import time, random
t0 = time.time()
print("EST PEAK: 0.00 GB")

def guard():
    if time.time() - t0 > 190:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

import mpmath as mp
mp.mp.dps = 40
random.seed(20261130)

KPI = 16 / (3 * mp.pi)
BND = 8 / (3 * mp.pi)          # = KPI/2
print("KPI = 16/(3pi) =", mp.nstr(KPI, 20), "    8/(3pi) =", mp.nstr(BND, 20))

N = [16, 8, 4, 2]
P = [[i % N[l + 1] for i in range(N[l])] for l in range(3)]

# --- the Wilson-ray function and the pi functionals -----------------------
s_w = [mp.mpf('2.0') - mp.mpf('1.9') * i / 15 for i in range(N[0])]   # 2.0 .. 0.1  (decreasing)
i0, i1 = 0, 15
lam = 1 / (s_w[i0] - s_w[i1])
wf = [mp.mpf(0)] * N[0]
wf[i0], wf[i1] = lam, -lam
assert abs(sum(wf)) < mp.mpf('1e-30')
assert abs(sum(wf[i] * s_w[i] for i in range(N[0])) - 1) < mp.mpf('1e-30')
sn = sum(abs(x) for x in wf)
print("pi_0: pi_0(s_W)=1 ; sum|wf| =", mp.nstr(sn, 12), " <= KPI :", bool(sn <= KPI))

def mk(n):
    w = [mp.mpf(0)] * n
    w[0], w[1] = KPI / 2, -KPI / 2
    return w

W = [wf, mk(N[1]), mk(N[2]), mk(N[3])]
for l in range(4):
    assert abs(sum(W[l])) < mp.mpf('1e-30')

def pi(l, F):
    return sum(W[l][i] * F[i] for i in range(N[l]))

def B(l, A):
    out = []
    for y in range(N[l + 1]):
        Z = sum(mp.e ** (-A[i]) for i in range(N[l]) if P[l][i] == y)
        out.append(-mp.log(Z))
    return out

def condE(l, A, F):
    out = []
    for y in range(N[l + 1]):
        idx = [i for i in range(N[l]) if P[l][i] == y]
        Z = sum(mp.e ** (-A[i]) for i in idx)
        out.append(sum(F[i] * mp.e ** (-A[i]) for i in idx) / Z)
    return out

def condVar(l, A, F):
    e1 = condE(l, A, F)
    e2 = condE(l, A, [F[i] ** 2 for i in range(N[l])])
    return [e2[y] - e1[y] ** 2 for y in range(N[l + 1])]

def add(a, b, c):
    return [a[i] + c * b[i] for i in range(len(a))]

beta = mp.mpf('1.3')
A0 = [beta * s for s in s_w]

# ===================================================================== A
print()
print("=== A. identities (Id1),(Id2),(Id3): 40 random vertical R ===")
worst1 = worst2 = worst3 = mp.mpf(0)
for trial in range(40):
    guard()
    R0 = [mp.mpf(random.uniform(-2, 2)) for _ in range(N[0])]
    R = [R0[i] - pi(0, R0) * s_w[i] for i in range(N[0])]
    SA = B(0, A0)
    u = pi(1, B(0, add(A0, R, 1))) - pi(1, SA)
    I1 = mp.quad(lambda t: pi(1, condE(0, add(A0, R, t), R)), [0, 1])
    I2 = (pi(1, condE(0, A0, R))
          - mp.quad(lambda t: (1 - t) * pi(1, condVar(0, add(A0, R, t), R)), [0, 1]))
    worst1 = max(worst1, abs(u - I1))
    worst2 = max(worst2, abs(u - I2))
    if trial < 8:
        t = mp.mpf(random.uniform(0.1, 0.9)); h = mp.mpf('1e-14')
        d = (pi(1, condE(0, add(A0, R, t + h), R))
             - pi(1, condE(0, add(A0, R, t - h), R))) / (2 * h)
        av = -pi(1, condVar(0, add(A0, R, t), R))
        worst3 = max(worst3, abs(d - av) / max(1, abs(av)))
print("  max |u - Id1| =", mp.nstr(worst1, 6))
print("  max |u - Id2| =", mp.nstr(worst2, 6))
print("  max rel |d/dt pi(E_{S_t}R) + pi(Var_t)| =", mp.nstr(worst3, 6))
guard()

# ===================================================================== B
print()
print("=== B. bound  |u| <= (8/(3pi)) osc(R)   [and |Y|<=osc(R)/2 after centring] ===")
worst_ratio = mp.mpf(0)
for trial in range(200):
    guard()
    R0 = [mp.mpf(random.uniform(-3, 3)) for _ in range(N[0])]
    R = [R0[i] - pi(0, R0) * s_w[i] for i in range(N[0])]
    SA = B(0, A0)
    u = pi(1, B(0, add(A0, R, 1))) - pi(1, SA)
    osc = max(R) - min(R)
    if osc > 0:
        worst_ratio = max(worst_ratio, abs(u) / osc)
print("  max |u|/osc(R) over 200 draws =", mp.nstr(worst_ratio, 10),
      " <= 8/(3pi) =", mp.nstr(BND, 10), " :", bool(worst_ratio <= BND * (1 + mp.mpf('1e-20'))))

# ===================================================================== C
print()
print("=== C. exact sign-blindness: block-constant R gives Y = R and u = pi_1(R) exactly ===")
G1 = [mp.mpf(0)] * N[1]
G1[0], G1[1] = 1 / KPI, -1 / KPI
G = [G1[P[0][i]] for i in range(N[0])]
print("  pi_1(G) =", mp.nstr(pi(1, G1), 12), " (want 1)")
SA = B(0, A0)
for c in ['0.3', '-0.3', '1.0', '-1.0']:
    cc = mp.mpf(c)
    Rc = [cc * v for v in G]
    u = pi(1, B(0, add(A0, Rc, 1))) - pi(1, SA)
    print("  c=%-5s ||R||_inf = %-10s u = %s   (predicted c*pi_1(G) = %s)"
          % (c, mp.nstr(max(abs(v) for v in Rc), 6), mp.nstr(u, 12), mp.nstr(cc, 6)))
print("  => the ball {||R||<=eps} contains actions with u=+eps' and u=-eps'.")
guard()

# ===================================================================== D
print()
print("=== D. small-beta: u_1 = beta*(a(2)-a(1)^2) + O(beta^2) ===")
def E0_by(group, nfine, ncoarse):
    out = []
    for c in range(ncoarse):
        idx = [i for i in range(nfine) if group[i] == c]
        out.append(sum(s_w[i] for i in idx) / len(idx))
    return out

a1 = pi(1, E0_by(P[0], N[0], N[1]))
a2 = pi(2, E0_by([P[1][P[0][i]] for i in range(N[0])], N[0], N[2]))
pred = a2 - a1 ** 2
print("  a(1) =", mp.nstr(a1, 15), "   a(2) =", mp.nstr(a2, 15))
print("  prediction a(2)-a(1)^2 =", mp.nstr(pred, 15))
print("   beta      u_1/beta          u_1/beta - (a2-a1^2)")
for bb in ['1e-1', '1e-2', '1e-3', '1e-4']:
    b = mp.mpf(bb)
    S1 = B(0, [b * s for s in s_w]); b1 = pi(1, S1)
    S2 = B(1, S1); b2 = pi(2, S2)
    f_b1 = pi(1, B(0, [b1 * s for s in s_w]))
    u1 = b2 - f_b1
    print("   %-8s  %-16s  %s" % (bb, mp.nstr(u1 / b, 12), mp.nstr(u1 / b - pred, 6)))
guard()

# ===================================================================== E
print()
print("=== E. exact recursion h_{k+1} = u_k + [f(beta^(k)) - f(f^k(beta))],  h_k := beta^(k)-f^k ===")
bet = mp.mpf('2.0')
S1 = B(0, [bet * s for s in s_w]); b1 = pi(1, S1)
S2 = B(1, S1); b2 = pi(2, S2)
S3 = B(2, S2); b3 = pi(3, S3)

def f(x):
    return pi(1, B(0, [x * s for s in s_w]))

b = [bet, b1, b2, b3]
fk = [bet]
for _ in range(3):
    fk.append(f(fk[-1]))
u = [b[k + 1] - f(b[k]) for k in range(3)]
h = [b[k] - fk[k] for k in range(4)]
print("  u_0,u_1,u_2       =", [mp.nstr(v, 10) for v in u])
print("  beta^(1,2,3)      =", [mp.nstr(v, 10) for v in (b1, b2, b3)])
print("  f^1,f^2,f^3(beta) =", [mp.nstr(v, 10) for v in (fk[1], fk[2], fk[3])])
print("  h_K = beta^K-f^K  =", [mp.nstr(v, 10) for v in h])
rec = [u[k] + (f(b[k]) - f(fk[k])) - h[k + 1] for k in range(3)]
print("  recursion residuals (should be 0):", [mp.nstr(v, 6) for v in rec])
print("  f increasing near 0 :", bool(f(mp.mpf('0.1')) < f(mp.mpf('1.0'))),
      " ;  all u_k <= 0 :", bool(all(v <= 0 for v in u)),
      " ;  all h_K <= 0 :", bool(all(v <= 0 for v in h)))

print()
print("elapsed %.1fs" % (time.time() - t0))
