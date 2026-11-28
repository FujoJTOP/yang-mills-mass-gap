import io
f="docs/FORK3-R75-CORRECT-R72.md"
s=io.open(f,encoding="utf-8").read()
note=("> **\u26a0\ufe0f \u72b6\u6001\uff1a\u90e8\u5206\u64a4\u56de\u3002** \u672c\u6587 \u00a72.2 \u7684 `a^{2}c_{\\rm dyn}=O(a^{2}(\\ln)^{1/\\sigma})$ \u662f\u7528\u677e\u754c `n_*+1$` \u5f97\u7684\uff1b"
"\u6539\u7528 `S\\le1+n_*u$`\uff08\u5206\u53c9 2 \u7684\u754c\uff09\u5f97 `O(a^{2})$`\u3001**\u901f\u7387\u4e0d\u9000\u5316**\u3002\u89c1 `FORK3-R79-CORRECT-R75-RATE.md`\u3002\n\n")
head="\n".join(s.split("\n")[:6])
if "状态：" not in head:
    lines=s.split("\n"); idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx,note); io.open(f,"w",encoding="utf-8").write("\n".join(lines)); print("R75 noted")
else: print("already")
