import numpy as np, time
print("EST PEAK: 0.1 GB")
t0=time.time()
print("%-4s %-5s %-10s %-10s"%("jm","d","dimG","secs"))
for jm in (5,6):
    B=[(j,m,n) for j in range(0,jm+1) for m in range(-j,j+1,2) for n in range(-j,j+1,2)]
    dl=len(B)
    bym={}
    for i,(j,m,n) in enumerate(B): bym.setdefault((m,n),[]).append(i)
    cnt=0
    for i1 in range(dl):
        j1,m1,n1=B[i1]
        for i2 in range(dl):
            j2,m2,n2=B[i2]
            for i3 in range(dl):
                j3,m3,n3=B[i3]
                key=(-(m1+m2+m3),-(n1+n2+n3))
                if key in bym: cnt+=len(bym[key])
        if time.time()-t0>150: print("TIME GUARD"); break
    print("%-4d %-5d %-10d %-10.0f"%(jm,dl,cnt,time.time()-t0))
    if time.time()-t0>150: break
