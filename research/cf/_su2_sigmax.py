import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.01 GB")
# link basis: index 0 = |0>, then |1/2,m,n> for m,n in {+1/2,-1/2}
# order: (0)|0>; (1)|++>; (2)|+->; (3)|-+>; (4)|-->
labels=["|0>","|++>","|+->","|-+>","|-->"]
# <1/2,mn| q |0> = delta_{mn}/sqrt(2),  q = chi_{1/2}
q=np.zeros((5,5))
for idx,(m,n) in zip((1,2,3,4),[(1,1),(1,-1),(-1,1),(-1,-1)]):
    if m==n: q[idx,0]=1/np.sqrt(2); q[0,idx]=1/np.sqrt(2)
print("q = chi_{1/2} in the j<=1/2 link basis:")
for i in range(5):
    print("   %-6s"%labels[i]+" ".join("%+9.5f"%x for x in q[i]))
print()
print("q^2 =")
for i in range(5):
    print("   %-6s"%labels[i]+" ".join("%+9.5f"%x for x in (q@q)[i]))
print()
ev=np.linalg.eigvalsh(q)
print("eigenvalues of q:", ["%+.8f"%x for x in ev])
up=(np.array([0,1,0,0,1])/np.sqrt(2))     # (|++> + |-->)/sqrt2
dn=np.array([1,0,0,0,0])                  # |0>
print()
print("q|0>          =", ["%+.5f"%x for x in q@dn])
print("(|++>+|-->)/sqrt2 =", ["%+.5f"%x for x in up])
print("=> q|0> = up ?", np.allclose(q@dn,up))
print("q|up>         =", ["%+.5f"%x for x in q@up])
print("=> q|up> = |0> ?", np.allclose(q@up,dn))
minus=(np.array([0,1,0,0,-1])/np.sqrt(2))
print("q|(|++>-|-->)/sqrt2> =", ["%+.5f"%x for x in q@minus], " => 0?", np.allclose(q@minus,0))
print("q|+-> =", ["%+.5f"%x for x in q@np.array([0,0,1,0,0])], " q|-+> =", ["%+.5f"%x for x in q@np.array([0,0,0,1,0])])
print()
print("=> on span{|0>, (|++>+|-->)/sqrt2}:  q = sigma_x EXACTLY")
print("=> q annihilates the other 3 states  => the 5-dim link space splits 2 (+) 3")
