import io
f="docs/FORK3-R71-ROUTE-B.md"
s=io.open(f,encoding="utf-8").read()
note=("> **\u26a0\ufe0f \u72b6\u6001\uff1a\u90e8\u5206\u64a4\u56de\u3002** \u672c\u6587 \u00a74 \u7684\u300c`(G)$` \u53ef\u5f31\u5316\u5230 `(n!)^{\\sigma}\\ (\\forall\\sigma\\gt0)$`\u300d**\u9519\u8bef**\uff1a"
"`\\sigma\\gt1$` \u65f6 `S_\\sigma(N)\\to\\infty$`\uff08\u89c1 `FORK3-R72-CORRECT-R71.md`\uff09\u3002`(G)$` \u7684 `n!$` \u9636\u662f**\u7d27**\u7684\u3002\n\n")
head="\n".join(s.split("\n")[:6])
if "状态：" not in head:
    lines=s.split("\n"); idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx,note); io.open(f,"w",encoding="utf-8").write("\n".join(lines)); print("R71 noted")
else: print("already")
