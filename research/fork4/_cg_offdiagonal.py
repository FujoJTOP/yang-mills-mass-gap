import numpy as np
print("EST PEAK: 0.01 GB")
print("="*78)
print("R125 (round 12): pure group theory -- Sigma is purely OFF-DIAGONAL in the rep basis")
print("="*78)
print()
print("=== the fusion rule ===")
print("  Re tr(U_1U_2U_3U_4) = chi_{1/2}(U_1U_2U_3U_4)  asks for j=1/2 in the product")
print("  1/2 (x) 1/2 (x) 1/2 (x) 1/2  =  0 (+) 1 (+) 2      (INTEGER spins only)")
print("  => j=1/2 is NOT in the product")
print("  => the DIAGONAL element <all-1/2 | chi_{1/2}(U_p) | all-1/2> = 0")
print("  and  <all-0  | chi_{1/2}(U_p) | all-0>  = 0   (trivial rep)")
print("  => in the 2-level truncation {all-0 , all-1/2}, Sigma is PURELY OFF-DIAGONAL:")
print("        Sigma = [[0, v],[v, 0]] = v * sigma_x")
print()
print("  (consistency: 1/2(x)1/2(x)1/2(x)1/2 contains 1, so <all-1/2|chi_1(U_p)|all-1/2> != 0;")
print("   but Sigma uses chi_{1/2}, not chi_1.)")
print()
print("=== exactly solvable 2-level model ===")
print("  Sigma = v*sigma_x ,  K = diag(1,t) ,  T = exp(bs*Sigma) @ K @ exp(bs*Sigma)")
print("  exp(bs*v*sx) = cosh(bs v) I + sinh(bs v) sx")
print()
def run(v,t,bs):
    c=np.cosh(bs*v); s=np.sinh(bs*v)
    E=np.array([[c,s],[s,c]])
    K=np.diag([1.0,t])
    T=E@K@E
    w,V=np.linalg.eigh(T); idx=np.argsort(w)[::-1]; w=w[idx]; V=V[:,idx]
    m=-np.log(w[1]/w[0])
    S=V.T@(v*np.array([[0,1],[1,0]]))@V
    S1=S[0,0]; S2=S[1,1]
    return m,S1,S2
print("  %-6s %-6s %-8s %-14s %-14s %-14s %-14s"%("v","t","bs","m","<S>_1","<S>_2","diff"))
for v in (0.3,1.0):
    for bs in (0.5,1.0,2.0,4.0):
        m,S1,S2=run(v,0.3,bs)
        print("  %-6.1f %-6.1f %-8.1f %-14.6f %-14.3e %-14.3e %-14.3e"%(v,0.3,bs,m,S1,S2,S1-S2))
    print()
print("  => <S>_2 = -<S>_1 exactly (the operator is off-diagonal => traceless!)")
print("  => diff = 2<S>_1 , and its SIGN is that of <S>_1.")
print()
print("=== sign of <S>_1 ===")
print("  the eigenvectors of T = E K E (E = cosh I + sinh sx):")
print("  since K = diag(1,t) is NOT proportional to I, T is not a function of sx alone.")
print("  let us get it in closed form:  T = c^2 K + s^2 sx K sx + cs (K sx + sx K)")
print("  with K = diag(1,t): sx K sx = diag(t,1),  K sx + sx K = (1+t) sx")
print("  => T = [[c^2 + s^2 t , cs(1+t)],[cs(1+t) , s^2 + c^2 t]]")
print()
for v in (0.3,1.0):
    for bs in (1.0,4.0):
        c=np.cosh(bs*v); s=np.sinh(bs*v); t=0.3
        T=np.array([[c*c+s*s*t, c*s*(1+t)],[c*s*(1+t), s*s+c*c*t]])
        w,V=np.linalg.eigh(T); idx=np.argsort(w)[::-1]; V=V[:,idx]
        S1=(V[:,0]@(v*np.array([[0,1],[1,0]]))@V[:,0])
        print("  v=%.1f bs=%.1f : T diag = (%.4f, %.4f) , off = %.4f ; <S>_1 = %+.6f"%(v,bs,T[0,0],T[1,1],T[0,1],S1))
print()
print("  => <S>_1 has the sign of the off-diagonal times (T_11 - T_00)... let's see:")
for v in (0.3,1.0,3.0):
    for bs in (0.5,1.0,2.0,4.0,8.0):
        c=np.cosh(bs*v); s=np.sinh(bs*v); t=0.3
        T=np.array([[c*c+s*s*t, c*s*(1+t)],[c*s*(1+t), s*s+c*c*t]])
        w,V=np.linalg.eigh(T); idx=np.argsort(w)[::-1]; V=V[:,idx]
        S1=(V[:,0]@(v*np.array([[0,1],[1,0]]))@V[:,0])
        print("    v=%-4.1f bs=%-5.1f  T_00-T_11=%+.4f  <S>_1=%+.6f  sign match: %s"%(v,bs,T[0,0]-T[1,1],S1,(np.sign(S1)==np.sign(T[0,0]-T[1,1])) or abs(S1)<1e-12))
