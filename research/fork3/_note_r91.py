import io
f="docs/FORK3-R91-CHECK-FORK2-FREE.md"
s=io.open(f,encoding="utf-8").read()
note=("> **\u26a0\ufe0f \u72b6\u6001\uff1a\u90e8\u5206\u64a4\u56de\u3002** \u672c\u6587 \u00a73 \u7684\u300c`\\beta$`-\u89e3\u6790 \u21d2 `\\Phi_{p_0}$` \u5728 `g=0$` \u5904 `C^\\infty$`\u300d**\u9519\u8bef**\uff1a"
"`\\beta=4/g^{2}$`\uff0c`g=0$` \u5bf9\u5e94 `\\beta=\\infty$`\u3001**\u4e0d\u662f\u89e3\u6790\u70b9**\uff1bL2 \u4e0d\u514d\u8d39\u3002\u89c1 `FORK3-R93-L2-NOT-FREE.md`\u3002\n\n")
head="\n".join(s.split("\n")[:6])
if "状态：" not in head:
    lines=s.split("\n"); idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx,note); io.open(f,"w",encoding="utf-8").write("\n".join(lines)); print("R91 noted")
else: print("already")
