import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
old="`4$` | `\\max_p\\lvert G_a-G_{\\rm cont}\\rvert/a^{2}$`\uff08`a=0.125/0.0625/0.03125$`\uff09 | `0.142067$`/`0.142660$`/`0.1428"
idx=s.find(old)
print("found at",idx)
if idx>=0:
    end=s.find("\n",idx)
    line=s[idx:end]
    print("OLD LINE:",line[:200])
    new=("`4$` | `\\max_p\\lvert G_a-G_{\\rm cont}\\rvert/a^{2}$`\u7684**\u6781\u9650**\uff08R40/R45\uff09 | "
         "**`\\frac14-\\frac{1}{\\pi^{2}}=0.148678816358$**\uff08\u7cbe\u786e\uff09\uff1b\u65e7\u7f51\u683c\u4f30\u8ba1 "
         "`0.142067$`/`0.142660$`/`0.142845$`\uff08`a=0.125/0.0625/0.03125$`\uff0c\u56e0\u7f51\u683c\u800c\u504f\u4f4e\uff09 | R40/R45 |")
    s=s[:idx]+new+s[end:]
    io.open(f,"w",encoding="utf-8").write(s); print("PATCHED")
else:
    print("anchor miss")
