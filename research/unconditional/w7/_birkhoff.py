import numpy as np
print("EST PEAK: 0.05 GB")
rng=np.random.default_rng(12345)
# SU(2) as unit quaternions q=(w,x,y,z); tr(q) = 2w
def randq(n):
    q=rng.normal(size=(n,4)); return q/np.linalg.norm(q,axis=1,keepdims=True)
def mul(a,b):
    w1,x1,y1,z1=a.T; w2,x2,y2,z2=b.T
    return np.stack([w1*w2-x1*x2-y1*y2-z1*z2,
                     w1*x2+x1*w2+y1*z2-z1*y2,
                     w1*y2-x1*z2+y1*w2+z1*x2,
                     w1*z2+x1*y2-y1*x2+z1*w2],axis=1)
def conj(a): return np.stack([a[:,0],-a[:,1],-a[:,2],-a[:,3]],axis=1)
def tr(a): return 2*a[:,0]
N=200000
a=randq(N); b=randq(N); c=randq(N); d=randq(N)
print("=== identity 1: tr(a^-1 b) = 2 <a,b> ? ===")
lhs=tr(mul(conj(a),b)); rhs=2.0*np.sum(a*b,axis=1)
print("   max|lhs-rhs| = %.3e"%np.abs(lhs-rhs).max())
print()
print("=== identity 2: S := tr(a^-1 b)+tr(c^-1 d)-tr(a^-1 d)-tr(c^-1 b)  ==  2 <a-c, b-d> ? ===")
S=lhs+tr(mul(conj(c),d))-tr(mul(conj(a),d))-tr(mul(conj(c),b))
S2=2.0*np.sum((a-c)*(b-d),axis=1)
print("   max|S-S2| = %.3e"%np.abs(S-S2).max())
print("   observed max|S| over %d random samples = %.6f"%(N,np.abs(S).max()))
print("   theoretical sup = 8 (a=-c, b=-d, a-c || b-d)")
# construct the extremal configuration
e1=np.array([[1.0,0,0,0]]); e2=np.array([[-1.0,0,0,0]])
Sext=tr(mul(conj(e1),e1))+tr(mul(conj(e2),e2))-tr(mul(conj(e1),e2))-tr(mul(conj(e2),e1))
print("   at a=1,c=-1,b=1,d=-1 : S = %.6f"%Sext[0])
print()
print("=== =>  projective diameter of the SU(2) electric kernel ===")
print("   K(g,g') = exp( (beta_t/2) sum_{i=1}^{4} tr(g_i^-1 g_i') )")
print("   Delta(K) = (beta_t/2) * 4 links * sup|S| = (beta_t/2)*4*8 = 16 beta_t")
for bt in (0.1,0.2,0.5,1.0,2.0):
    D=16*bt; tau=np.tanh(D/4)
    print("   beta_t=%-5.2f  Delta=%7.4f  tau=tanh(Delta/4)=%.10f   -ln tau=%.10f"%(bt,D,tau,-np.log(tau)))
