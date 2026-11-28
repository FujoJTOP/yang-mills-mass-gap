import io
p="docs/FORK4-R48-RG-TRANSPORT-CORRECTED.md"
lines=io.open(p,encoding="utf-8").read().split("\n")
for i in range(58,76):
    if i<len(lines):
        print(i+1,":",lines[i].encode("ascii","replace").decode("ascii")[:150])
