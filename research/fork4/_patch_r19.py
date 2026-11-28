import io
p="docs/FORK4-R19-FINAL-CONSOLIDATED-STATE.md"
lines=io.open(p,encoding="utf-8").read().split("\n")
idx=None
for i,l in enumerate(lines):
    if l.startswith("**L10**"):
        idx=i; break
print("L10 at line",idx,"->",lines[idx][:60])
add=[
"**L11** | **\u9762\u79ef\u5f8b \u21d2 \u975e\u5e73\u51e1**\uff08R16 \u5b9a\u7406 21\uff09 | `\\sigma\\gt0\\Rightarrow` \u6781\u9650\u7406\u8bba\u975e\u5e73\u51e1 |",
"**L12** | **`n`-\u70b9\u805a\u7c7b**\uff08R28 \u5b9a\u7406 30\uff09 | `|\\langle AT^{|a|}B\\rangle_c|\\le\\|A\\|\\|B\\|e^{-m|a|}` |",
"**L13** | **`\\rho=0\\iff` \u5e73\u51e1\uff1b`\\rho^k` sharp**\uff08R33 \u5b9a\u7406 31/32\uff09 | `\\rho(T)=0\\iff T=|\\Omega\\rangle\\langle\\Omega|` |",
"**L14** | **`m` \u662f\u6781\u5927\u503c**\uff08R37 \u5b9a\u7406 33\uff09 | `m=-\\ln\\sup_{A,B}|\\langle ATB\\rangle_c|/(\\|A\\|\\|B\\|)` |",
]
lines = lines[:idx+1] + add + lines[idx+1:]
# also fix the "十条全部" line
for i,l in enumerate(lines):
    if l.startswith("**\u21d2 \u5341\u6761\u5168\u90e8**"):
        lines[i]="**\u21d2 \u5341\u56db\u6761\u5168\u90e8**\u4e0d\u80fd**\u63a8\u51fa `(I3f)`\uff08`FORK4-R14` \u00a73 \u9010\u6761\u969c\u788d\uff09\u3002**"
        print("fixed line",i)
        break
io.open(p,"w",encoding="utf-8").write("\n".join(lines))
print("written")
