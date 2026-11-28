import io
# R57 gets a scope note
f="docs/FORK3-R57-CORRECT-R56.md"
s=io.open(f,encoding="utf-8").read()
note=("> **\u26a0\ufe0f \u72b6\u6001\uff1a\u90e8\u5206\u5931\u6548\u3002** \u672c\u6587\u5bf9 R56 \u7684\u64a4\u56de**\u8fc7\u5ea6**\u2014\u2014R56 \u7684\u8bba\u8bc1\u5728 `\\mathrm{Var}\\lt\\infty$` \u65f6**\u6b63\u786e**\uff1b"
"\u672c\u6587\u7684\u53cd\u4f8b\uff08\u81ea\u7531\u6807\u91cf\uff09\u662f `\\mathrm{Var}=\\infty$`\u3001**\u8d85\u51fa\u9002\u7528\u8303\u56f4**\u3002\u89c1 `FORK3-R58-RESTORE-SPECTRAL.md`\u3002\n\n")
head="\n".join(s.split("\n")[:6])
if "状态：" not in head:
    lines=s.split("\n"); idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx,note); io.open(f,"w",encoding="utf-8").write("\n".join(lines)); print("R57 noted")
# ledger: add R58 row
f2="docs/FORK3-CONSOLIDATED-STATE.md"
t=io.open(f2,encoding="utf-8").read()
anchor="`R56` | **\u64a4\u56de R56 \u7684 `a_n\\Delta_{a_n}\\to0$`**"
if anchor in t:
    idx=t.find(anchor); end=t.find("\n",idx)
    row="\n`R58` | **\u6062\u590d R56**\uff1aR56 \u7684\u8bba\u8bc1\u5728 `\\mathrm{Var}\\lt\\infty$` \u65f6\u6b63\u786e\uff08\u89c4\u8303\u7406\u8bba `\\mathrm{Var}\\le1$`\uff09\uff1bR57 \u7684\u53cd\u4f8b\uff08\u81ea\u7531\u6807\u91cf\uff09\u662f `\\mathrm{Var}=\\infty$`\u3001\u8d85\u51fa\u8303\u56f4 |"
    t=t[:end]+row+t[end:]
    t=t.replace("## \u00a78 \u66f4\u6b63\u53f0\u8d26\uff08**23 \u6761**\uff09","## \u00a78 \u66f4\u6b63\u53f0\u8d26\uff08**24 \u6761**\uff09")
    io.open(f2,"w",encoding="utf-8").write(t); print("ledger += R58")
