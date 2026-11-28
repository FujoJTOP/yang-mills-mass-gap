import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
# add R53 to the correction ledger (section 8)
old="## \u00a78 \u66f4\u6b63\u53f0\u8d26\uff08**14 \u6761**\uff09"
if old in s:
    s=s.replace(old,"## \u00a78 \u66f4\u6b63\u53f0\u8d26\uff08**21 \u6761**\uff09",1); print("ledger count -> 21")
# append R53 row after the R32 row
anchor="`32$` | **R27 \u7684\u300c\u672a\u53d6\u5f97\u300d\u64a4\u9500**"
if anchor in s:
    idx=s.find(anchor); end=s.find("\n",idx)
    row="\n`60$` | **\u64a4\u56de R51/R52 \u7684 `R(a)\\to1$`**\uff1a\u81ea\u7531\u6807\u91cf\u5168\u573a\u7ed9 `R(a)\\to0.10876$`\uff1b\u6b63\u786e\u8981\u6c42\u662f `R(a)\\ge c\\gt0$`\uff1b`\\sup a\\Delta_a\\lt\\infty$` \u7684\u7ed3\u8bba\u4ecd\u6210\u7acb |"
    s=s[:end]+row+s[end:]
    io.open(f,"w",encoding="utf-8").write(s); print("R53 row appended")
else:
    print("R32 row not found; showing ledger tail")
    i=s.find("## \u00a78")
    print(s[i:i+1200])
