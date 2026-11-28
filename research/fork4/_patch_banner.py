import io
p="docs/FORK4-R19-FINAL-CONSOLIDATED-STATE.md"
t=io.open(p,encoding="utf-8").read()
lines=t.split("\n")
banner=("> **\u26a0\ufe0f\u26a0\ufe0f \u64a4\u56de\u58f0\u660e\uff08\u7b2c 50 \u8f6e\uff0c`FORK4-R50-RETRACT-L7-SEMICLASSICAL.md`\uff09**\uff1a"
        "\u672c\u6587\u53ca `FORK4-R7/R9/R10/R12/R14(L7)/R15/R17/R36/R43/R45` \u4e2d"
        "\u300c\u8981\u6c42\u7684\u673a\u5236**\u975e\u534a\u7ecf\u5178**\u300d\u4e0e"
        "\u300c`c_{\\rm req}\\notin\\{0\\}\\cup\\{2n\\pi^2/k\\}$`\u300d**\u5747\u4f5c\u5e9f**\u3002"
        "**\u6b63\u786e**\uff1a`c_{\\rm req}=2\\cdot3\\pi^2/22=3\\pi^2/11$`\uff08`n=3,\\ k=11h^\\vee=22$`\uff09\u2192 **\u534a\u7ecf\u5178\u65cf\u4e0d\u88ab\u6392\u9664**\u3002"
        "**\u771f\u5b9e\u969c\u788d\u662f `\\rho\\lt1$`**\uff08\u9879\u76ee `INDEX-CANONICAL.md` \u00a73 \u7b2c 6 \u6761\uff0c\u4e0e\u672c\u6587 **L14** \u4e00\u81f4\uff09\u3002\n")
# insert after the first heading line
out=[lines[0],""]+[banner]+lines[1:]
io.open(p,"w",encoding="utf-8").write("\n".join(out))
print("R19 banner inserted at top")
t2=io.open(p,encoding="utf-8").read()
print("banner present:", "撤回声明（第 50 轮" in t2)
