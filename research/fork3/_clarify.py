import io
# R59 scope note
f="docs/FORK3-R59-CORRECT-R58.md"
s=io.open(f,encoding="utf-8").read()
note=("> **\u26a0\ufe0f \u72b6\u6001\uff1a\u90e8\u5206\u8fc7\u5f3a\u3002** \u672c\u6587\u5bf9 R58 \u7684\u64a4\u56de**\u53ea\u9002\u7528\u4e8e\u5f3a\u5f62\u5f0f**\uff08`\\to1$`/`\\to0$`\uff09\uff1b"
"R57 \u7684**\u5f31\u5f62\u5f0f**\uff08`W_{\\le\\varepsilon/a}/\\mathrm{Var}\\ge\\delta$`\uff09\u5e76\u672a\u88ab\u63a8\u7ffb\u2014\u2014\u672c\u6587\u7684\u5747\u5300\u5206\u5e03\u53cd\u4f8b\u7ed9 `\\delta=\\varepsilon/c\\gt0$`\u3001**\u6ee1\u8db3\u5f31\u5f62\u5f0f**\u3002\u89c1 `FORK3-R60-CLARIFY-CHAIN.md`\u3002\n\n")
head="\n".join(s.split("\n")[:6])
if "状态：" not in head:
    lines=s.split("\n"); idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx,note); io.open(f,"w",encoding="utf-8").write("\n".join(lines)); print("R59 noted")
f2="docs/FORK3-CONSOLIDATED-STATE.md"
t=io.open(f2,encoding="utf-8").read()
anchor="`R59` | **\u64a4\u56de R58 \u7684 `a_n\\Delta_{a_n}\\to0$`**"
if anchor in t:
    idx=t.find(anchor); end=t.find("\n",idx)
    row="\n`R60` | **\u6f84\u6e05\uff1aR59 \u7684\u64a4\u56de\u53ea\u9488\u5bf9\u5f3a\u5f62\u5f0f**\uff08`\\to1$`/`\\to0$`\uff09\uff1bR57 \u7684**\u5f31\u5f62\u5f0f**\uff08`W_{\\le\\varepsilon/a}/\\mathrm{Var}\\ge\\delta$`\uff09\u662f\u6b63\u786e\u4e14\u8db3\u591f\u7684\uff0c\u4e14\u4e0e R59 \u7684\u53cd\u4f8b\u76f8\u5bb9 |"
    t=t[:end]+row+t[end:]
    t=t.replace("## \u00a78 \u66f4\u6b63\u53f0\u8d26\uff08**25 \u6761**\uff09","## \u00a78 \u66f4\u6b63\u53f0\u8d26\uff08**26 \u6761**\uff09")
    io.open(f2,"w",encoding="utf-8").write(t); print("ledger += R60")
