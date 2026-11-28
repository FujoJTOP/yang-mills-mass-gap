import io, sys
def fix(p, subs, tag):
    t=io.open(p,encoding="utf-8").read()
    n=0; miss=[]
    for a,b in subs:
        if a in t: t=t.replace(a,b); n+=1
        else: miss.append(a[:40])
    io.open(p,"w",encoding="utf-8").write(t)
    print(tag,"fixed",n,"of",len(subs))
    for m in miss: print("   MISS:",m.encode("ascii","replace").decode("ascii"))

# R47 residual m_0^4 at line 49
p47="docs/FORK4-R47-RG-TRANSPORT-SELFREF.md"
t=io.open(p47,encoding="utf-8").read()
lines=t.split("\n")
for i,l in enumerate(lines):
    if "m_0^4" in l:
        print("R47 line",i+1,":",l.encode("ascii","replace").decode("ascii")[:160])
