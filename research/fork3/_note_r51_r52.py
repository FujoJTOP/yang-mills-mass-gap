import io
# add retraction header to R51 and R52
notes = {
"docs/FORK3-R51-SPECTRAL-CLOSED.md":
"> **\u26a0\ufe0f \u72b6\u6001\uff1a\u7ed3\u8bba\u6210\u7acb\u3001\u7406\u7531\u90e8\u5206\u9519\u8bef\u3002** \u672c\u6587\u7684 `R(a)\\to1$` \u662f**\u9519\u7684**\uff08\u81ea\u7531\u6807\u91cf\u5168\u573a\u7ed9 `R(a)\\to0.10876$`\uff0c\u89c1 `FORK3-R53`\uff09\uff1b"
"**\u6b63\u786e\u8981\u6c42\u662f `R(a)\\ge c\\gt0$`**\uff0c\u5b83\u4ecd\u7ed9 `a\\Delta_a\\le-\\ln c\\lt\\infty$` \u21d2 `\\sup_a a\\Delta_a\\lt\\infty$ **\u7ed3\u8bba\u4e0d\u53d8**\u3002\n\n",
"docs/FORK3-R52-SPECTRAL-WEIGHT.md":
"> **\u26a0\ufe0f \u72b6\u6001\uff1a\u95f8\u5206\u4e0d\u591f\u3002** \u672c\u6587\u7684 `W_{\\rm high}/W\\to0$` \u662f**\u9519\u7684**\uff08\u95f8\u70b9 `a^{-1/2}$` \u843d\u5728\u8c31\u7684\u4e2d\u6bb5\uff0c\u9ad8\u80fd\u6743\u5360 `O(1)$`\uff0c\u89c1 `FORK3-R53` \u00a73\uff09\uff1b"
"**\u6b63\u786e\u7684\u7b2c\u4e09\u6761 `[U]$` \u662f `R(a)\\ge c\\gt0$`**\u3002\n\n",
}
for f,h in notes.items():
    s=io.open(f,encoding="utf-8").read()
    head="\n".join(s.split("\n")[:6])
    if "\u72b6\u6001\uff1a" in head: print("skip:",f); continue
    lines=s.split("\n"); idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx,h); io.open(f,"w",encoding="utf-8").write("\n".join(lines))
    print("noted:",f)
