import io
for f,note in [
 ("docs/FORK3-R86-GOAL-FINAL.md",
  "> **\u26a0\ufe0f \u72b6\u6001\uff1a\u90e8\u5206\u64a4\u56de\u3002** \u672c\u6587 \u00a73.2 \u7684\u300c`(G)$` \u7684\u9648\u8ff0\u4e0d\u5b8c\u6574\uff08\u9700\u5148\u9489\u91cd\u6574\u5316\u65b9\u6848\uff09\u300d**\u9519\u8bef**\uff1a"
  "`(G)$` \u7684\u7cfb\u6570\u662f `\\Phi$` \u7684**\u56fa\u5b9a** Taylor \u7cfb\u6570\uff08\u65e0 `\\ln$` \u56e0\u5b50\uff09\uff1b`\\ln^{n}$` \u5c5e\u4e8e\u7528\u56fa\u5b9a\u53c2\u8003\u8026\u5408\u5c55\u5f00\u7684\u5e8f\u5217\u3002\u4e14 `\\mathcal C(a,0)=1/12$` \u6709\u9650\u3002\u89c1 `FORK3-R88-CORRECT-R86-R87.md`\u3002\n\n"),
 ("docs/FORK3-R87-REFUTE-LOG-O1.md",
  "> **\u26a0\ufe0f \u72b6\u6001\uff1a\u90e8\u5206\u64a4\u56de\u3002** \u672c\u6587 \u00a74 \u7684\u300c`(G)$` \u9700 RG \u91cd\u6c42\u548c\u7684\u9644\u52a0\u58f0\u660e\u300d**\u8fc7\u5ea6**\uff1a"
  "`(G)$` \u7684\u7cfb\u6570\u662f `\\Phi$` \u7684\u56fa\u5b9a Taylor \u7cfb\u6570\uff08\u4e0e `a$` \u65e0\u5173\uff09\uff0c**\u4e0d\u542b `\\ln$`**\u3002\u672c\u6587 \u00a72 \u7684 `I(m)\\sim\\ln(1/m)$` \u5bf9\u683c\u70b9\u5fae\u6270\u7cfb\u6570\u6210\u7acb\uff0c\u4f46\u90a3\u4e0d\u662f `(G)$` \u7684\u5bf9\u8c61\u3002\u89c1 `FORK3-R88`\u3002\n\n"),
]:
    s=io.open(f,encoding="utf-8").read()
    head="\n".join(s.split("\n")[:6])
    if "\u72b6\u6001\uff1a" in head: print("skip:",f); continue
    lines=s.split("\n"); idx=1
    while idx<len(lines) and lines[idx].strip()=="": idx+=1
    lines.insert(idx,note); io.open(f,"w",encoding="utf-8").write("\n".join(lines)); print("noted:",f)
