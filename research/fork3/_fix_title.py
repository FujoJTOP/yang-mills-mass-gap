import io
f="docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
old="\uff08\u7b2c 13 \u8f6e\u672b\uff09"
new="\uff08\u4e3b\u5165\u53e3\uff0c\u7b2c 1\u201355 \u8f6e\uff09"
print("occurrences of old title fragment:", s.count(old))
if old in s:
    s=s.replace(old,new,1)
    io.open(f,"w",encoding="utf-8").write(s); print("TITLE FIXED")
else:
    print("not found; first line is:"); print(repr(s.split("\n")[0]))
