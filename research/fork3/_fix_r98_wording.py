import io
f="docs/FORK3-R98-WEAKER-ARTIFACT-BOUND.md"
s=io.open(f,encoding="utf-8").read()
old="**\u5f31 3 \u4e2a\u91cf\u7ea7**"
new="**\u5f31 4 \u4e2a `a` \u7684\u5e42\u6b21**"
n=s.count(old)
s=s.replace(old,new)
# also fix the hbox occurrence
old2="\uff08\u5f31 3 \u4e2a\u91cf\u7ea7\uff09"
new2="\uff08\u5f31 4 \u4e2a `a` \u7684\u5e42\u6b21\uff09"
n2=s.count(old2)
s=s.replace(old2,new2)
io.open(f,"w",encoding="utf-8").write(s)
print("replaced:",n,"and",n2)
