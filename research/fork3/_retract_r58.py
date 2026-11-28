import io
f="docs/FORK3-R58-RESTORE-SPECTRAL.md"
s=io.open(f,encoding="utf-8").read()
note=("> **\u26a0\ufe0f \u72b6\u6001\uff1a\u5df2\u64a4\u56de\u3002** \u672c\u6587\u7684 `a_n\\Delta_{a_n}\\to0$` \u9700 `W_{\\gt\\varepsilon/a}/\\mathrm{Var}\\to0$ \u5bf9 `a$` **\u4e00\u81f4**\uff1b"
"`\\mathrm{Var}\\lt\\infty$` \u53ea\u7ed9**\u9010 `a$`** \u7684 `W_{\\le\\Lambda}/\\mathrm{Var}\\to1$`\u3002\u89c1 `FORK3-R59-CORRECT-R58.md`\u3002\n\n")
head="\n".join(s.split("\n")[:6])
if "状态：" not in head:
    lines=s.split("\n"); idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx,note); io.open(f,"w",encoding="utf-8").write("\n".join(lines)); print("R58 noted")
f2="docs/FORK3-CONSOLIDATED-STATE.md"
t=io.open(f2,encoding="utf-8").read()
anchor="`R58` | **\u6062\u590d R56**"
if anchor in t:
    idx=t.find(anchor); end=t.find("\n",idx)
    row="\n`R59` | **\u64a4\u56de R58 \u7684 `a_n\\Delta_{a_n}\\to0$`**\uff1a`\\mathrm{Var}\\lt\\infty$` \u53ea\u7ed9\u9010 `a$` \u7684 `W_{\\le\\Lambda}/\\mathrm{Var}\\to1$`\uff0c\u4e0d\u7ed9\u5bf9 `a$` \u4e00\u81f4\uff1b\u9700 `W_{\\gt\\varepsilon/a}/\\mathrm{Var}\\to0$`\uff08\u4e00\u81f4\uff09 |"
    t=t[:end]+row+t[end:]
    t=t.replace("## \u00a78 \u66f4\u6b63\u53f0\u8d26\uff08**24 \u6761**\uff09","## \u00a78 \u66f4\u6b63\u53f0\u8d26\uff08**25 \u6761**\uff09")
    io.open(f2,"w",encoding="utf-8").write(t); print("ledger += R59")
