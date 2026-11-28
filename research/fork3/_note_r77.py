import io
f="docs/FORK3-R77-ROADMAP.md"
s=io.open(f,encoding="utf-8").read()
note=("> **\u26a0\ufe0f \u72b6\u6001\uff1a\u90e8\u5206\u64a4\u56de\u3002** \u672c\u6587 \u00a73 \u7684\u300cS1 \u7684\u969c\u788d\u662f**\u6982\u5ff5\u6027**\u7684\uff08`c_{\\rm dyn}$` \u662f\u5426\u89c4\u8303\u4e0d\u53d8\uff09\u300d**\u9519\u8bef**\uff1a"
"`c_{\\rm dyn}$` \u6309 R24 \u5b9a\u4e49\u5728**\u89c4\u8303\u4e0d\u53d8**\u7684 `S^{(a)}_m$` \u4e0a\uff08\u89c1 `FORK3-R78-CORRECT-R77-S1.md`\uff09\u3002"
"\u5269\u4e0b\u7684\u53ea\u6709 S2/S3/S4\u3001**\u4e14\u53ea\u6709 S4 \u662f\u7814\u7a76\u7ea7**\u3002\n\n")
head="\n".join(s.split("\n")[:6])
if "状态：" not in head:
    lines=s.split("\n"); idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx,note); io.open(f,"w",encoding="utf-8").write("\n".join(lines)); print("R77 noted")
else: print("already")
