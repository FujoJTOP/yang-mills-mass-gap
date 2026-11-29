import io
f="docs/FORK3-R88-CORRECT-R86-R87.md"
s=io.open(f,encoding="utf-8").read()
note=("> **\u26a0\ufe0f \u72b6\u6001\uff1a\u90e8\u5206\u64a4\u56de\u3002** \u672c\u6587 \u00a72.2 \u7684 `\\mathcal C(a,0)=1/12$` **\u9519\u8bef**\uff1a"
"\u6211\u5728 `\\Pi_a=\\hat p^{2}\\ln\\hat p^{2}$` \u4e2d\u4e22\u6389\u4e86 `\\hat p^{2}\\to p^{2}$` \u5916\u9762\u7684\u9879\uff1b\u6b63\u786e\u662f `\\mathcal C=1+\\ln p^{2}\\to-\\infty$`\u3002"
"\u89c1 `FORK3-R89-CORRECT-R88-CA0.md`\u3002\n\n")
head="\n".join(s.split("\n")[:6])
if "状态：" not in head:
    lines=s.split("\n"); idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx,note); io.open(f,"w",encoding="utf-8").write("\n".join(lines)); print("R88 noted")
else: print("already")
