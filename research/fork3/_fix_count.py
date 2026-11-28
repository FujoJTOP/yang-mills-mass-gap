import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
old="## \u00a78 \u66f4\u6b63\u53f0\u8d26\uff08**27 \u6761**\uff09"
new="## \u00a78 \u66f4\u6b63\u53f0\u8d26\uff08**28 \u6761**\uff09"
if old in s:
    s=s.replace(old,new,1); io.open(f,"w",encoding="utf-8").write(s); print("ledger count -> 28")
else: print("anchor miss")
