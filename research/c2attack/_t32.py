import mpmath as mp
mp.mp.dps=40
beta=mp.mpf(80); I1=mp.besseli(1,beta)
print("beta",beta,"I1",mp.nstr(I1,10))
for n in range(1,21):
    In=mp.besseli(n,beta); r=n*In/I1
    print(n, mp.nstr(In,6), mp.nstr(r,8), mp.nstr(r**4*n**-3,8))
