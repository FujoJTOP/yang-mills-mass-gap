import io
p="docs/FORK4-R19-FINAL-CONSOLIDATED-STATE.md"
t=io.open(p,encoding="utf-8").read()
anchor="## \u00a73 **GAP-2"
add="""**\u26a0\ufe0f \u7b2c 44 \u8f6e\uff08\u4ea4\u4e92\u6838\u67e5\u5b8c\u6bd5\uff09**\uff1a\u4e0e\u4e09\u65b9\u7684\u4ea4\u4e92\u9879**\u5168\u90e8\u6838\u5bf9\u5b8c\u6bd5\u3001\u65e0\u91cd\u590d\u3001\u65e0\u51b2\u7a81**\u3002

| \u5bf9\u65b9 | \u5176\u6700\u65b0 `[T]$` \u7ed3\u679c | \u4e0e `(I3f)` \u7684\u5173\u7cfb |
|---|---|---|
| **\u5206\u53c9 2** | \u6a21\u578b\u7c7b\u7ec8\u7ed3\uff08\u7b2c 40 \u8f6e\uff09\u3001`C_\\infty=1/4-1/\\pi^2`\uff08\u7b2c 89\u201391 \u8f6e\uff09 | **\u65e0\u5173**\uff1a`C_\\infty` \u662f**\u81ea\u7531\u4f20\u64ad\u5b50**\u7684 `a^2` artifact\uff0c\u5c5e `(I1)` \u4fa7\uff08R44\uff09 |
| **\u5206\u53c9 3** | \u5b9a\u7406 A/B/C\uff1b`c_art^{(0)}=-1/12` | **\u65e0\u5173**\uff1a\u5c5e `(I1)\u2261(H-UV)`\uff08R13 \u00a71\uff09 |
| **\u9879\u76ee\u6ce8\u518c\u8868** | A5 `\\Gamma_2\\approx-2.0<0`\uff08YM\uff09 | **\u65e0\u5173**\uff1a\u5df2\u5c01\u95ed\u7684\u7b2c 8 \u7c7b\u8def\u7ebf\uff08R43\uff09 |

**\u21d2 \u4e24\u8f93\u5165 `(I1)\\wedge(I3f)` \u5747\u4ecd `[U]`\uff0c\u56fe\u666f\u4e0d\u53d8\u3002**

---

"""
if anchor in t:
    t=t.replace(anchor, add+anchor,1)
    io.open(p,"w",encoding="utf-8").write(t)
    print("alignment block inserted")
else:
    print("ANCHOR MISS")
