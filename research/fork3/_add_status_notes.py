import io
notes = {
"docs/FORK3-R35-THM14-CONSTANT.md":
"> **\u26a0\ufe0f \u72b6\u6001\uff1a\u5df2\u64a4\u56de\u3002** \u672c\u6587\u7684 `C_\\infty=0.1428578$` \u662f **\u7f51\u683c\u4f2a\u5f71**\uff08`N=40$` \u504f\u79fb\u7f51\u683c\u4e0d\u542b `\\pi/2$`\uff09\u3002**\u6b63\u786e\u503c\u662f `C_\\infty=\\frac14-\\frac{1}{\\pi^{2}}=0.1486788\\ldots$`**\uff0c\u89c1 `FORK3-R36`\uff08\u95ed\u5f62\u5f0f\uff09\u4e0e `FORK3-R45`\uff08\u5b8c\u6574 `[T]$` \u4e09\u6bb5\u8986\u76d6\uff09\u3002\n\n",
"docs/FORK3-R36-THM14-CLOSED-FORM.md":
"> **\u26a0\ufe0f \u72b6\u6001\uff1a\u90e8\u5206\u66f4\u6b63\u3002** \u672c\u6587\u628a `C_\\infty=\\frac14-\\frac{1}{\\pi^{2}}$ \u6574\u4f53\u6807 `[T]$`\uff1b`FORK3-R37` \u4fee\u6b63\u4e3a\u300c\u4e0b\u754c `[T]$` + \u7b49\u5f0f `[C]$`\u300d\uff0c\u968f\u540e `FORK3-R44`/`R45` \u8865\u4e0a\u7f3a\u53e3\uff08\u4e09\u6bb5\u8986\u76d6\uff09\u3002**\u73b0\u72b6\uff1a\u5b8c\u6574 `[T]$`\u3002**\n\n",
"docs/FORK3-R37-CORRECT-R36-GRADE.md":
"> **\u2705 \u72b6\u6001\uff1a\u7f3a\u53e3\u5df2\u95ed\u3002** \u672c\u6587\u7559\u4e0b\u7684 `C_\\infty\\le\\frac14-\\frac{1}{\\pi^{2}}$ \u4e0a\u754c\u7f3a\u53e3\uff08`\\max_{[1,2]}G_2=G_2(1)$\uff09\u5df2\u7531 `FORK3-R44`\uff08\u4e24\u5206\u91cf\u6781\u7aef\u70b9\uff09+ `FORK3-R45`\uff08`\\arcsin$` \u51f8\u6027\uff09\u8bc1\u5b8c\u3002**\u73b0\u72b6\uff1a\u5b8c\u6574 `[T]$`\u3002**\n\n",
"docs/FORK3-R40-THEOREM-CLOSED.md":
"> **\u26a0\ufe0f \u72b6\u6001\uff1a\u90e8\u5206\u64a4\u56de\u3002** \u672c\u6587\u7684\u300c\u5b8c\u6574 `[T]$`\u300d\u88ab `FORK3-R43` \u64a4\u56de\uff08\u5f52\u7ea6 `T\\le h(S)$` \u53ea\u5728 `S\\le1$` \u6709\u6548\uff09\uff1b`FORK3-R44`/`R45` \u8865\u4e0a `S\\in(1,2)$`\u3001`FORK3-R43` \u8865\u4e0a `S\\ge2$`\u3002**\u73b0\u72b6\uff1a\u5b8c\u6574 `[T]$`\uff08\u4e09\u6bb5\u8986\u76d6\uff09\u3002**\n\n",
"docs/FORK3-R42-ANISOTROPY-EXPLICIT.md":
"> **\u2705 \u72b6\u6001\uff1a\u7f3a\u53e3\u5df2\u95ed\u3002** \u672c\u6587\u7559\u4e0b\u7684 `r\\gt\\pi/2$` \u6bb5 `[C]$` \u5df2\u7531 `FORK3-R46`\uff08`S_{\\min}\\ge\\max(1,\\frac{4r^{2}}{\\pi^{2}})$`\uff09+ `FORK3-R47`/`R48`/`R49`\uff08`h'\\lt0$`\uff09\u8bc1\u5b8c\u3002**\u73b0\u72b6\uff1a\u5b8c\u6574 `[T]$`\u3002**\n\n",
"docs/FORK3-R46-CLOSE-R42-GAP.md":
"> **\u2705 \u72b6\u6001\uff1a\u7f3a\u53e3\u5df2\u95ed\u3002** \u672c\u6587\u7684 `h$` \u4e2d\u95f4\u5355\u8c03\u6027 `[C]$` \u5df2\u7531 `FORK3-R47`\uff08`\\Phi\\gt1$`\uff09+ `R48`/`R49`\uff08`\\Phi$` \u9012\u589e\uff09\u8bc1\u5b8c\u3002**\u73b0\u72b6\uff1a\u5b8c\u6574 `[T]$`\u3002**\n\n",
"docs/FORK3-R48-PHI-MONOTONE.md":
"> **\u2705 \u72b6\u6001\uff1a\u7f3a\u53e3\u5df2\u95ed\u3002** \u672c\u6587\u7684 `L\\gt0$` \u53ea\u6709\u6570\u503c\uff1b`FORK3-R49` \u7528 `t=\\tan u$` \u4e09\u9636\u5bfc\uff08`F''\\ge\\frac{\\pi}{2}$`\u3001`F'\\ge\\frac{\\pi}{2}-1$`\u3001`F\\ge\\pi-3$`\uff09\u5b8c\u6574\u8bc1\u4e86\u5b83\u3002**\u73b0\u72b6\uff1a\u5b8c\u6574 `[T]$`\u3002**\n\n",
"docs/FORK3-R50-SPECTRAL-UV-INPUT.md":
"> **\u2705 \u72b6\u6001\uff1a\u5df2\u964d\u7ea7\u3002** \u672c\u6587\u7559\u4e0b\u7684 `\\sup_a a\\Delta_a\\lt\\infty$` \u5df2\u7531 `FORK3-R51`\uff08\u53d8\u5206\u539f\u7406\uff1a`\\lambda_1\\ge R(a)\\to1$`\uff09\u964d\u4e3a**\u77ed\u8ddd\u4e24\u70b9\u51fd\u6570\u8fde\u7eed\uff08`C^{0}$`\uff09**\u3002\n\n",
}
done=0
for f,note in notes.items():
    s=io.open(f,encoding="utf-8").read()
    if "\u72b6\u6001\uff1a" in s.split("\n")[2] if len(s.split("\n"))>2 else False:
        print("skip (already has status):",f); continue
    lines=s.split("\n")
    # insert after the title line and the following blank line
    idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx, note.rstrip("\n"))
    lines.insert(idx+1, "")
    io.open(f,"w",encoding="utf-8").write("\n".join(lines))
    done+=1
    print("noted:",f)
print("total:",done)
