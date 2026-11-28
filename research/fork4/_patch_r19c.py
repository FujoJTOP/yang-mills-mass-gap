import io
p="docs/FORK4-R19-FINAL-CONSOLIDATED-STATE.md"
t=io.open(p,encoding="utf-8").read()
fixes=[
 ("**\u8bca\u65ad\u4e8c\uff08\u4f53\u79ef\uff0cR38/R39\uff09**\uff1a**\u9762 \u76ee\u6807 `(I3f)` \u4e0d\u5e26 `N`/`L`\uff1b\u90e8\u5206\u754c\u5e26\u3002**",
  "**\u8bca\u65ad\u4e8c\uff08\u4f53\u79ef\uff0cR38/R39\uff09**\uff1a**\u76ee\u6807 `(I3f)` \u4e0d\u5e26 `N`/`L`\uff1b\u90e8\u5206\u754c\u5e26\u3002**"),
 (r"$$\boxed{\ \textbf{七类全失效，但\textbf{不是}同一个原因};\quad \textbf{共同点 = 没有一类能同时 (a) 给下界、(b) 体积一致}\ }$$",
  r"$$\boxed{\ \text{七类全失效，但不是同一个原因};\quad \text{共同点 = 没有一类能同时 (a) 给下界、(b) 体积一致}\ }$$"),
 ("**\u21d2 \u7ed3\u8bba\u4e0d\u53d8\uff1a**GAP-2 \u5fc5\u987b\u7528\u591a\u5c3a\u5ea6\uff08RG\uff09**\uff1b\u4f46\u7406\u7531\u62c6\u6210\u4e24\u53e5\u3002**",
  "**\u21d2 \u7ed3\u8bba\u4e0d\u53d8\uff1aGAP-2 \u5fc5\u987b\u7528\u591a\u5c3a\u5ea6\uff08RG\uff09\uff1b\u4f46\u7406\u7531\u62c6\u6210\u4e24\u53e5\u3002**"),
]
n=0
for a,b in fixes:
    if a in t:
        t=t.replace(a,b); n+=1
    else:
        print("MISS:",a[:40])
io.open(p,"w",encoding="utf-8").write(t)
print("fixed",n,"of",len(fixes))
