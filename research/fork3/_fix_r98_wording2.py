import io
f="docs/FORK3-R98-WEAKER-ARTIFACT-BOUND.md"
s=io.open(f,encoding="utf-8").read()
old="\u5f31 3 \u4e2a\u91cf\u7ea7"
new="\u5f31 4 \u4e2a `a` \u7684\u5e42\u6b21"
n=s.count(old); s=s.replace(old,new)
# bump ledger count 43 -> 44 and add a row
s=s.replace("## \u00a76 \u66f4\u6b63\u53f0\u8d26\uff08\u5206\u53c9\u0033 \u7d2f\u8ba1 **43** \u6761\uff09",
            "## \u00a76 \u66f4\u6b63\u53f0\u8d26\uff08\u5206\u53c9\u0033 \u7d2f\u8ba1 **44** \u6761\uff09")
row=("**`\u672c\u6587\u00a73$`** | **\u63aa\u8f9e\u66f4\u6b63\uff1a\u672c\u6587 \u00a73 \u5199\u300c\u5f31 3 \u4e2a\u91cf\u7ea7\u300d**\u9519\u8bef**\u2014\u2014"
     "`p$` \u4ece `2$` \u5230 `-2$` \u662f\u3010**4 \u4e2a `a$` \u7684\u5e42\u6b21**\u3011\uff0c\u4e14\u4e0d\u80fd\u6362\u6210\u300c\u91cf\u7ea7\u300d"
     "\uff08`a=10^{-2}$` \u65f6\u662f 8 \u4e2a\u6570\u91cf\u7ea7\u3001`10^{-6}$` \u65f6 24 \u4e2a\uff09** |\n")
if "**`\u672c\u6587\u00a73$`**" not in s:
    s=s.replace("**`R96$`** | **\u7cbe\u5316", row+"**`R96$`** | **\u7cbe\u5316")
io.open(f,"w",encoding="utf-8").write(s)
print("replaced 3-count:",n)
