import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
old="$$\\boxed{\\ \\textbf{GAP-1}\\ =\\ \\underbrace{\\text{\u5b9a\u7406 A}}_{[T],\\ \\text{\u65e0\u6761\u4ef6}}\\ +\\ \\underbrace{\\text{\u5b9a\u7406 B+C+9+18+19}}_{[T],\\ \\text{\u7ed9\u5b9a (H-rot) \u975e\u5fae\u6270}}\\ +\\ \\underbrace{[\\text{(H-rot) \u975e\u5fae\u6270}]}_{[U]}\\ +\\ \\underbrace{[\\text{\u975e\u5e73\u51e1\u6027}]}_{[U]} }$$"
new="$$\\boxed{\\ \\textbf{GAP-1}\\ =\\ \\underbrace{\\text{\u5b9a\u7406 A}}_{[T],\\ \\text{\u65e0\u6761\u4ef6}}\\ +\\ \\underbrace{\\text{B+C+9+18+19+40..62}}_{[T],\\ \\text{\u7ed9\u5b9a\u4e09\u6761 }[U]}\\ +\\ \\underbrace{[(H\\text{-rot})\\ \u975e\u5fae\u6270]}_{[U]}\\ +\\ \\underbrace{[\\text{\u975e\u5e73\u51e1\u6027}]}_{[U]}\\ +\\ \\underbrace{[\\text{\u8c31\u4e0d\u584c\u7f29\u5f31\u5f62\u5f0f}]}_{[U]} }$$"
if old in s:
    s=s.replace(old,new,1); print("boxed fixed")
else: print("boxed miss")
old2="**\u21d2 \u4e24\u8005\u90fd\u5c5e Balaban \u578b / \u6784\u9020\u6027 QFT \u7684\u6838\u5fc3\u96be\u70b9\uff1b\u672c\u6587\u4e0d\u58f0\u79f0\u8bc1\u4e86\u5b83\u4eec\u3002**"
new2="**\u21d2 \u4e09\u6761\u90fd\u5c5e Balaban \u578b / \u6784\u9020\u6027 QFT \u7684\u6838\u5fc3\u96be\u70b9\uff1b\u672c\u6587\u4e0d\u58f0\u79f0\u8bc1\u4e86\u5b83\u4eec\u3002**"
if old2 in s:
    s=s.replace(old2,new2,1); print("closing fixed")
else: print("closing miss")
io.open(f,"w",encoding="utf-8").write(s)
