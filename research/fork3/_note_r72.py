import io
f="docs/FORK3-R72-CORRECT-R71.md"
s=io.open(f,encoding="utf-8").read()
note=("> **\u26a0\ufe0f \u72b6\u6001\uff1a\u5df2\u64a4\u56de\u3002** \u672c\u6587 \u00a71 \u7684\u300c`\\sigma\\gt1$` \u65f6 `S_\\sigma(N)\\to\\infty$`\u300d\u662f**\u622a\u65ad\u70b9\u53d6\u9519**"
"\uff08\u7528 `N=1/u$` \u800c\u975e\u6700\u4f18\u7684 `n_*=u^{-1/\\sigma}$`\uff09\u7684\u5047\u8c61\u3002\u6b63\u786e\u7ed3\u8bba\uff1a\u4efb\u610f `\\sigma\\gt0$` \u90fd\u6709 `a^{2}c_{\\rm dyn}=O(a^{2}(\\ln)^{1/\\sigma})\\to0$`\u3002"
"\u89c1 `FORK3-R75-CORRECT-R72.md`\u3002\uff08\u611f\u8c22\u5206\u53c9 2 \u7684\u66f4\u6b63 `b4a1cc8`\u3002\uff09\n\n")
head="\n".join(s.split("\n")[:6])
if "状态：" not in head:
    lines=s.split("\n"); idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx,note); io.open(f,"w",encoding="utf-8").write("\n".join(lines)); print("R72 noted")
else: print("already")
