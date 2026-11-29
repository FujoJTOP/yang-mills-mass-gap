import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_block_mass.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): free scalar in d=1 (toy), not 4D YM")
P("DECISIVE: does exact free-field blocking give m' = m or m' = b*m ?")
P("")
def Chat(p,m): return 1.0/(m*m+2.0-2.0*np.cos(p))   # d=1 lattice propagator
def Cprime(pprime,m,b=2):
    # standard block-spin: phi'(I) = b^{-1/2} sum_{j in block I} phi(j)
    tot=0.0
    for r in range(b):
        for s in range(b):
            # x = j-k = b*(I-J) + (r-s) ; average over block positions
            for dI in range(-400,401):
                x=b*dI+(r-s)
                tot+=np.exp(1j*pprime*dI)*Chat(x*2*np.pi/1.0*0 + m,m) if False else 0.0
    return None
# do it directly in momentum space
m=0.4; b=2; N=200000
p=2*np.pi*(np.arange(N)+0.5)/N
Cp=1.0/(m*m+2.0-2.0*np.cos(p))
P("uniform (p=0) propagator check:")
P("   1/m^2 = %.10f ; mean of Chat over p = %.10f"%(1/m**2, Cp.mean()))
P("")
P("blocked propagator  Chat'(p') = b^{-1} sum_{r,s=0}^{b-1} e^{i p' (r-s)/b} Chat(p'  )  ... ")
P("use the EXACT sum:  Chat'(p') = b^{-1} sum_{r,s} e^{i p' r} Chat_fine(p' + 2pi n/b) e^{-i p' s} ")
def Cblock(pp,m,b=2,N=40001):
    tot=0.0
    for n in range(b):
        pf=pp+2*np.pi*n/b
        Cf=1.0/(m*m+2.0-2.0*np.cos(pf))
        # sum over r,s in block with phases
        S=0.0
        for r in range(b):
            for s in range(b):
                S+=np.exp(1j*pp*r)*np.exp(-1j*pp*s)
        tot+=Cf*S.real
    return tot/b
for b in (2,3):
    P("--- b=%d ---"%b)
    for pp in (1e-6,0.1,0.2):
        Cb=Cblock(pp,m,b)
        # effective mass from 1/Cb - (p^2 term)
        phat2=2.0-2.0*np.cos(pp)
        meff2=1.0/Cb-phat2
        P("   p'=%.4f : Chat'=%.8f  => meff^2 = 1/Chat' - phat'^2 = %.8f  (m=%.4f, b*m=%.4f, m^2=%.6f, b^2 m^2=%.6f)"%(
            pp,Cb,meff2,m,b*m,m*m,b*b*m*m))
OUT.close()
