import io
f="docs/FORK3-R56-SPECTRAL-CLOSED.md"
s=io.open(f,encoding="utf-8").read()
note=("> **\u26a0\ufe0f \u72b6\u6001\uff1a\u5df2\u64a4\u56de\u3002** \u672c\u6587\u7684 `a_n\\Delta_{a_n}\\to0$` \u4f9d\u8d56 `W_{>\\varepsilon/a}/\\mathrm{Var}\\to0$ $\\textbf{\u4e0d\u6210\u7acb}$"
"\uff08\u81ea\u7531\u6807\u91cf\u5b9e\u6d4b\u7ed9 `3/4$`\uff0c\u89c1 `FORK3-R57`\uff09\uff1b"
"**\u6b63\u786e\u7684\u5f31\u5f62\u5f0f\u662f `W_{\\le\\varepsilon/a}/\\mathrm{Var}\\ge\\delta\\gt0$**\uff0c\u8be6\u89c1 `FORK3-R57`\u3002\n\n")
head="\n".join(s.split("\n")[:6])
if "\u72b6\u6001\uff1a" not in head:
    lines=s.split("\n"); idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx,note); io.open(f,"w",encoding="utf-8").write("\n".join(lines)); print("R56 noted")
else: print("already")
# add R56 to the ledger
f2="docs/FORK3-CONSOLIDATED-STATE.md"
t=io.open(f2,encoding="utf-8").read()
anchor="`R53` | **\u64a4\u56de R51/R52 \u7684 `R(a)\\to1$`**"
if anchor in t:
    idx=t.find(anchor); end=t.find("\n",idx)
    row="\n`R56` | **\u64a4\u56de R56 \u7684 `a_n\\Delta_{a_n}\\to0$`**\uff1a`W_{>\\varepsilon/a}/\\mathrm{Var}\\to0$` \u4e0d\u6210\u7acb\uff08\u81ea\u7531\u6807\u91cf\u7ed9 `3/4$`\uff09\uff1b\u7b2c\u4e09\u6761 `[U]$` \u4ecd\u5f00\u3001\u4f46\u5f31\u5316\u4e3a `W_{\\le\\varepsilon/a}/\\mathrm{Var}\\ge\\delta$ |"
    t=t[:end]+row+t[end:]
    t=t.replace("## \u00a78 \u66f4\u6b63\u53f0\u8d26\uff08**22 \u6761**\uff09","## \u00a78 \u66f4\u6b63\u53f0\u8d26\uff08**23 \u6761**\uff09")
    io.open(f2,"w",encoding="utf-8").write(t); print("ledger += R56")
else: print("ledger anchor miss")
