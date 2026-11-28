import io
# R61 retraction header
f="docs/FORK3-R61-MARKOV-REDUCTION.md"
s=io.open(f,encoding="utf-8").read()
note=("> **\u26a0\ufe0f \u72b6\u6001\uff1a\u5df2\u64a4\u56de\u3002** \u672c\u6587\u7684 `\\bar E=O(a)$` \u662f**\u9519\u7684**\uff1a`\\sum E_nw_n=O(a^{3})$`\uff08\u975e `O(a^{7})$`\uff09"
"\u21d2 `\\bar E\\sim a^{-5}$` \u53d1\u6563\uff0cMarkov \u4e0a\u754c\u65e0\u610f\u4e49\u3002\u89c1 `FORK3-R62-CORRECT-R61.md`\u3002\n\n")
head="\n".join(s.split("\n")[:6])
if "状态：" not in head:
    lines=s.split("\n"); idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx,note); io.open(f,"w",encoding="utf-8").write("\n".join(lines)); print("R61 noted")
# §7.3: replace the R61 block with a retraction note
f2="docs/FORK3-CONSOLIDATED-STATE.md"
t=io.open(f2,encoding="utf-8").read()
old_start="**\u2605 R61 \u518d\u964d\u4e00\u7ea7\uff08Markov\u3001`[T]$`\uff09"
i=t.find(old_start)
if i>=0:
    j=t.find("\n\n---",i)
    new_block=("**\u26a0\ufe0f **R62 \u64a4\u56de R61**\uff1a`\\bar E=O(a)$` \u662f\u9519\u7684\u2014\u2014`\\sum E_nw_n=O(a^{3})$`\uff08\u975e `O(a^{7})$`\uff09"
" \u21d2 `\\bar E\\sim a^{-5}$` \u53d1\u6563 \u21d2 Markov \u4e0a\u754c\u65e0\u610f\u4e49\u3002**\n"
"**\u21d2 7.3 \u56de\u5230\u4e0a\u9762\u7684\u5f31\u5f62\u5f0f\uff08`\\exists\\delta>0$`\uff09\u2014\u2014\u8fd9\u662f\u76ee\u524d\u552f\u4e00\u7ad9\u5f97\u4f4f\u7684\u5f62\u5f0f\u3002**")
    t=t[:i]+new_block+t[j:]
    io.open(f2,"w",encoding="utf-8").write(t); print("7.3 corrected")
# ledger
anchor="`R59` | **\u64a4\u56de R58 \u7684 `a_n\\Delta_{a_n}\\to0$`**"
if anchor in t:
    idx=t.find(anchor); end=t.find("\n",idx)
    row="\n`R62` | **\u64a4\u56de R61 \u7684 `\\bar E=O(a)$`**\uff1a`\\sum E_nw_n=O(a^{3})$`\uff08\u975e `O(a^{7})$`\uff09\u21d2 `\\bar E\\sim a^{-5}$` \u53d1\u6563 \u21d2 Markov \u4e0a\u754c\u65e0\u610f\u4e49\uff1b7.3 \u56de\u5230\u5f31\u5f62\u5f0f |"
    t=t[:end]+row+t[end:]
    t=t.replace("## \u00a78 \u66f4\u6b63\u53f0\u8d26\uff08**26 \u6761**\uff09","## \u00a78 \u66f4\u6b63\u53f0\u8d26\uff08**27 \u6761**\uff09")
    io.open(f2,"w",encoding="utf-8").write(t); print("ledger += R62")
