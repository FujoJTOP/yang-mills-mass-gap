import math
print("EST PEAK: %.6f GB" % (1e-6))
def jacobi(xs, ws):
    # monic OP Gram-Schmidt for a discrete measure
    n=len(xs); tot=sum(ws); phi=[[1.0]*n]  # phi[0]=1
    a=[]; b2=[]
    for k in range(n):
        # p_k = phi[k]
        p=phi[k]
        num=sum(ws[i]*xs[i]*p[i]*p[i] for i in range(n))
        den=sum(ws[i]*p[i]*p[i] for i in range(n))
        a.append(num/den)
        if k+1<n:
            # p_{k+1} = (x-a_k)p_k - b_k^2 p_{k-1}
            q=[(xs[i]-a[k])*p[i] for i in range(n)]
            if k>=1:
                bk2=b2[k-1]
                q=[q[i]-bk2*phi[k-1][i] for i in range(n)]
            # orthogonalize against p_k (and p_{k-1}) numerically
            for j in range(k+1):
                c=sum(ws[i]*q[i]*phi[j][i] for i in range(n))/sum(ws[i]*phi[j][i]*phi[j][i] for i in range(n))
                q=[q[i]-c*phi[j][i] for i in range(n)]
            phi.append(q)
            b2.append(sum(ws[i]*q[i]*q[i] for i in range(n))/den)
    J=[[0.0]*n for _ in range(n)]
    for i in range(n):
        J[i][i]=a[i]
        if i+1<n:
            J[i][i+1]=math.sqrt(b2[i]); J[i+1][i]=math.sqrt(b2[i])
    return J,a,b2
def eig2(M):
    # 2x2 symmetric eigenvalues
    tr=M[0][0]+M[1][1]; det=M[0][0]*M[1][1]-M[0][1]*M[1][0]
    disc=tr*tr-4*det
    return [(tr-math.sqrt(disc))/2,(tr+math.sqrt(disc))/2]
E=[0.2,0.8,1.5]; w=[0.5,0.3,0.2]
J,a,b2=jacobi(E,w)
J1=[[J[1][1],J[1][2]],[J[2][1],J[2][2]]]
distE=eig2(J1)[0]
T=[1-math.exp(-e) for e in E]
Jh,ah,b2h=jacobi(T,w)
Jh1=[[Jh[1][1],Jh[1][2]],[Jh[2][1],Jh[2][2]]]
delta1=eig2(Jh1)[0]
print("atoms E:",E," weights:",w)
print("energy-variable deflated min dist_E = %.12f" % distE)
print("h-variable deflated min delta_1 = %.12f" % delta1)
print("1 - exp(-dist_E) = %.12f" % (1-math.exp(-distE)))
print("difference delta_1 - dist_E = %.12f" % (delta1-distE))
print("energy a,b2:",["%.6f"%x for x in a],["%.6f"%x for x in b2])
print("h      a,b2:",["%.6f"%x for x in ah],["%.6f"%x for x in b2h])
