import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_sigma_measure.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
from scipy.special import iv
P("dimcheck (CLAUDE.md 7.7): pure SU(2) group integrals; no lattice exponentiation")
P("")
P("QUESTION (CF120 sec7 item 4): does 4D have an analogue of Nair's non-constant")
P("volume element on the gauge-orbit space Sigma ?")
P("")
P("Smallest case: ONE plaquette, Sigma = {q_P} = [-1,1].")
P("  U_P = U_1 U_2 U_3 U_4 with each U_i Haar  =>  U_P is Haar (product of Haar is Haar)")
P("  => the induced density on q = 1/2 tr U_P is the SU(2) Haar density in the w variable.")
P("")
P("  SU(2) Haar: U=(w,v) uniform on S^3 => w uniform-angle => density of w on [-1,1]:")
P("     rho(w) = (2/pi) sqrt(1-w^2)")
P("")
rng=np.random.default_rng(9)
def randSU2(n):
    v=rng.normal(size=(n,4)); v/=np.linalg.norm(v,axis=1,keepdims=True); return v
def mul(q1,q2):
    w1,x1,y1,z1=q1[...,0],q1[...,1],q1[...,2],q1[...,3]
    w2,x2,y2,z2=q2[...,0],q2[...,1],q2[...,2],q2[...,3]
    return np.stack([w1*w2-x1*x2-y1*y2-z1*z2,w1*x2+x1*w2+y1*z2-z1*y2,
                     w1*y2-x1*z2+y1*w2+z1*x2,w1*z2+x1*y2-y1*x2+z1*w2],axis=-1)
P("=== MC: product of 4 Haar elements, histogram of w ===")
n=2000000
U=[randSU2(n) for _ in range(4)]
P4=mul(mul(U[0],U[1]),mul(U[2],U[3]))
w=P4[:,0]
P("  %-10s %-16s %-16s"%("w-bin","MC density","(2/pi)sqrt(1-w^2)"))
edges=np.linspace(-1,1,11)
for i in range(10):
    lo,hi=edges[i],edges[i+1]; mid=0.5*(lo+hi)
    frac=float(((w>=lo)&(w<hi)).mean())/(hi-lo)
    pred=(2/np.pi)*np.sqrt(max(1-mid*mid,0.0))
    P("  [%+.1f,%+.1f) %-16.6f %-16.6f"%(lo,hi,frac,pred))
P("")
P("=== so the measure on Sigma VANISHES at w = +-1 (the flat directions) ===")
P("  and Z_single plaquette = int rho(w) exp(beta w) dw = 2 I1(beta)/beta")
for beta in (1.0,3.0):
    z=(2/np.pi)*np.trapezoid(np.sqrt(np.clip(1-np.linspace(-1,1,200001)**2,0,None))*np.exp(beta*np.linspace(-1,1,200001)),np.linspace(-1,1,200001))
    P("  beta=%.1f : int rho e^{beta w} dw = %.12f   2 I1(beta)/beta = %.12f"%(beta,z,2*iv(1,beta)/beta))
P("")
P("=== interpretation ===")
P("  the 4D analogue of Nair's non-constant volume element EXISTS: it is the")
P("  sqrt(1-q^2)-type factor of the non-abelian Haar measure on each gauge-invariant")
P("  coordinate. it is ALREADY inside the project's K (it is what makes K(0,0) ->")
P("  2 I1(beta)/beta rather than e^{beta}).")
P("  it was never identified as 'the mechanism' in this project.")
OUT.close()
