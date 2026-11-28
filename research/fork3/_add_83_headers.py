import io
hdrs = {
"docs/FORK3-CONSOLIDATED-STATE.md":
"> goal `goal-d3cebe0c` \u00b7 \u7b2c 1\u201355 \u8f6e\uff08\u6301\u7eed\u66f4\u65b0\uff09\u00b7 2026-11-28\n"
"> \u72b6\u6001: \u5168\u6587\u9010\u6761\u6807\u8bb0 `[T]/[C]/[U]` \u00b7 \u524d\u7f6e: \u65e0\uff08\u672c\u6587\u662f\u5206\u53c9 3 \u7684**\u4e3b\u5165\u53e3**\uff09\n"
"> \u82e5\u672c\u6587\u63a8\u7ffb\u4e86\u67d0\u7ed3\u8bba\uff1a\u89c1 \u00a78 \u66f4\u6b63\u53f0\u8d26\uff0820 \u6761\uff09\n"
"> \u5f15\u7528\u89c4\u5219\uff08AGENTS.md \u00a78.2\uff09\uff1a\u5f15\u7528\u672c\u6587\u7ed3\u8bba\u65f6\u8bf7\u8fde\u6587\u4ef6\u5168\u540d\uff1b\u5df2\u64a4\u56de\u7ed3\u8bba\u89c1 \u00a78\u3002\n",
"docs/FORK3-FINAL-SUMMARY.md":
"> goal `goal-d3cebe0c` \u00b7 \u7b2c 50\u201355 \u8f6e \u00b7 2026-11-28\n"
"> \u72b6\u6001: \u4e00\u9875\u603b\u7ed3\uff1b\u5168\u90e8 `[T]` \u7ed3\u679c + \u7cbe\u786e\u7f3a\u53e3 \u00b7 \u524d\u7f6e: `FORK3-CONSOLIDATED-STATE.md`\n"
"> \u82e5\u672c\u6587\u63a8\u7ffb\u4e86\u67d0\u7ed3\u8bba\uff1a\u65e0\uff08\u672c\u6587\u4e0d\u63a8\u7ffb\uff0c\u53ea\u6c47\u603b\uff09\n"
"> \u590d\u6838\u811a\u672c: `research/fork3/_final_verify_all.py`\n",
"docs/FORK3-DELIVERABLE-UV-COMPACTNESS.md":
"> goal `goal-d3cebe0c` \u00b7 \u7b2c 1\u201340 \u8f6e \u00b7 2026-11-28\n"
"> \u72b6\u6001: **\u4ea4\u4ed8\u4ef6 1**\uff08UV \u7d27\u6027\u5b9a\u7406 + \u9010\u6761\u964d\u7ea7\u8bf4\u660e\uff09\u00b7 \u524d\u7f6e: `FORK3-CONSOLIDATED-STATE.md`\n"
"> \u82e5\u672c\u6587\u63a8\u7ffb\u4e86\u67d0\u7ed3\u8bba\uff1a\u65e0\n"
"> \u26a0\ufe0f \u672c\u6587\u7684 `C_\\infty` \u5df2\u7531 `FORK3-R45` \u5347\u7ea7\u4e3a\u5b8c\u6574 `[T]`\uff08`\\frac14-\\frac{1}{\\pi^{2}}`\uff09\u3002\n",
}
for f,h in hdrs.items():
    s=io.open(f,encoding="utf-8").read()
    head="\n".join(s.split("\n")[:5])
    if "> goal `goal-d3cebe0c`" in head:
        print("skip (has 8.3 header):",f); continue
    lines=s.split("\n")
    idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx,h)
    io.open(f,"w",encoding="utf-8").write("\n".join(lines))
    print("header added:",f)
# also fix the stale title of the consolidated doc
f="docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
s=s.replace("# \u5206\u53c9 3 \u00b7 **\u6700\u7ec8\u72b6\u6001\u56fa\u5316**\uff08\u7b2c 13 \u8f6e\u672b\uff09",
            "# \u5206\u53c9 3 \u00b7 **\u72b6\u6001\u56fa\u5316\uff08\u4e3b\u5165\u53e3\uff0c\u7b2c 1\u201355 \u8f6e\uff09**")
io.open(f,"w",encoding="utf-8").write(s)
print("title updated")
