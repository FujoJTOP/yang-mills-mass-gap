import io
f="docs/FORK3-R65-BOUNDARY.md"
s=io.open(f,encoding="utf-8").read()
note=("> **\u26a0\ufe0f \u72b6\u6001\uff1a\u90e8\u5206\u64a4\u56de\u3002** \u672c\u6587 \u00a72 \u8bc1\u7684\u662f `(C2)\\Rightarrow S\\ne S^{\\rm free}$\uff08**\u975e\u81ea\u7531**\uff09\uff0c"
"\u4f46\u4e0d\u80fd\u63a8\u5230**\u975e\u5e73\u51e1**\u2014\u2014\u53cd\u4f8b `\\mathrm{spec}H=\\{0\\}$`\uff1a\u7a7a\u95f4\u9699\u7a7a\u771f\u6210\u7acb\u3001\u975e\u81ea\u7531\u3001\u4f46 `\\chi=0$`\u3002"
"\u975e\u5e73\u51e1\u9700 `\\chi_{\\rm phys}\\gt0$` \u5355\u72ec\u8bc1\u3002\u89c1 `FORK3-R81-CORRECT-R65-NONTRIVIAL.md`\u3002\n\n")
head="\n".join(s.split("\n")[:6])
if "状态：" not in head:
    lines=s.split("\n"); idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx,note); io.open(f,"w",encoding="utf-8").write("\n".join(lines)); print("R65 noted")
else: print("already")
