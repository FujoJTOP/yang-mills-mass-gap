import io
def fix(p, subs, tag):
    t=io.open(p,encoding="utf-8").read(); n=0; miss=0
    for a,b in subs:
        if a in t: t=t.replace(a,b); n+=1
        else: miss+=1
    io.open(p,"w",encoding="utf-8").write(t)
    print(tag,"fixed",n,"miss",miss)

fix("docs/FORK4-R14-MINIMAL-LEMMA-LIST.md",[
 ("**L7\uff08\u975e\u534a\u7ecf\u5178\uff09** | \u2717 | \u6392\u9664\u673a\u5236\u65cf\uff0c\u4e0d\u7ed9\u5b58\u5728\u6027 |",
  "**L7**\uff08**\u5df2\u64a4\u56de**\uff09 | \u2717 | \u5b83\u672c\u6765\u5c31\u4e0d\u6210\u7acb\uff08`c_{\\rm req}\\in\\mathcal C$`\uff09 |"),
], "R14 table")

fix("docs/FORK4-R19-FINAL-CONSOLIDATED-STATE.md",[
 ("**\u21d2 \u4e0e\u6211\u7684 L7 \u4e00\u81f4\uff08`c_{\\rm req}\\notin\\{0\\}\\cup\\{2n\\pi^2/k\\}$`\uff09\u3002**",
  "**\u26a0\ufe0f \u7b2c 50 \u8f6e\u64a4\u56de\uff1a\u672c\u6761\u4e0d\u6210\u7acb\u3002`c_{\\rm req}=2\\cdot3\\pi^2/22$`\uff08`n=3,k=11h^\\vee$`\uff09\u5728\u534a\u7ecf\u5178\u65cf\u5185\u3002**"),
 ("| **L6 / L7** | **\u2713** | \u5e38\u6570 `c_req`\u3001`k=22/3\u2209\u2124`\uff08\u00a70\uff09 |",
  "| **L6** | **\u2713** | \u5e38\u6570 `c_req`\uff08\u00a70\uff09 |\n| **L7** | **\u64a4\u56de** | `c_{\\rm req}=2\\cdot3\\pi^2/22$` \u2192 \u534a\u7ecf\u5178\u65cf\u4e0d\u88ab\u6392\u9664 |"),
], "R19 align+cov")
