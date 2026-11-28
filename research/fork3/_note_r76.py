import io
f="docs/FORK3-R76-ZERODIM-CHECK.md"
s=io.open(f,encoding="utf-8").read()
note=("> **\u26a0\ufe0f \u72b6\u6001\uff1a\u5df2\u64a4\u56de\u3002** \u672c\u6587 \u00a71.2 \u7684\u6570\u503c\u8868\u6709 **\u811a\u672c bug**\uff1a`range(1,2*n+1,2)$` \u7b97\u7684\u662f `(2n-1)!!$`\u3001"
"\u4e0d\u662f `(4n-1)!!$`\u3002\u6b63\u786e\u503c\u662f `(|c_n|/n!)^{1/n}\\to16$\u3001`K=16$`\uff08\u4e0d\u662f `1$`\uff09\u3002\u7ed3\u8bba\u65b9\u5411\u4e0d\u53d8\uff08`\\sigma=1$` \u6210\u7acb\uff09\u3002"
"\u89c1 `FORK3-R80-CORRECT-R76-BUG.md`\u3002\n\n")
head="\n".join(s.split("\n")[:6])
if "状态：" not in head:
    lines=s.split("\n"); idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx,note); io.open(f,"w",encoding="utf-8").write("\n".join(lines)); print("R76 noted")
else: print("already")
