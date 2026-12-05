import mpmath as mp
mp.mp.dps=40
def F2(th,b):
    c=mp.cos(th/2); x=2*b*c
    I1=mp.besseli(1,x); Ip=mp.diff(lambda z: mp.besseli(1,z), x)
    return 2+1/b-c*2*Ip/I1
def Var2(th,b):
    # Var = -d_beta F2
    return -mp.diff(lambda bb: F2(th,bb), b)
def F2p(th,b):
    return mp.diff(lambda t: F2(t,b), th)
def Var2p(th,b):
    return mp.diff(lambda t: Var2(t,b), th)
for b in [1,10]:
    for th in [0.5,1.2,2.0,2.8]:
        bb=mp.mpf(b); t=mp.mpf(th)
        lhs=mp.diff(lambda z: F2p(t,z), bb)       # d_beta F'
        rhs=-Var2p(t,bb)                          # -d_theta Var
        print("m=2 beta=%g th=%g  d_beta F'=%s   -d_th Var=%s   diff=%s"%(b,th,mp.nstr(lhs,15),mp.nstr(rhs,15),mp.nstr(lhs-rhs,3)))
