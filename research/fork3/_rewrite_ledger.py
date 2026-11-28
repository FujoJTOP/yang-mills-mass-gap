import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
i=s.find("## \u00a78 \u66f4\u6b63\u53f0\u8d26")
j=s.find("## \u00a79 ")
if i<0 or j<0: print("anchor fail"); raise SystemExit(1)
rows = [
("R1","\u5206\u53c9 2 \u7684 OS1 `[T]$` \u2192 `[U]$`\uff08`H_4$` \u6709\u9650\uff09"),
("R2","\u53cd\u4f8b `\\widehat C(p)=1/(p^{2}+\\cdots)$` \u53cd\u5c04\u6b63\u6027\u4e0d\u663e\u7136 \u2192 \u6362\u5e7f\u4e49\u81ea\u7531\u573a"),
("R5","\u6570\u503c\u811a\u672c\u6f0f `a^{-2}$` \u5f52\u4e00\u5316"),
("R7","\u6f84\u6e05 `c_{\\rm art}$` \u53ea\u5728 `\\beta\\to\\infty$` \u7aef\u6709\u5b9a\u4e49"),
("R8","\u5206\u6bcd\u538b `m^{4}$` \u5f97 `O(a^{-2})$` \u2192 \u6539\u7528 `\\widehat p^{2}\\ge p^{2}/\\pi^{2}$`"),
("R10","\u6f84\u6e05 R9 \u7684\u300cRG \u4e0d\u53d8\u300d\u5b9e\u4e3a\u7ef4\u6570\u8bba\u8bc1"),
("R11","\u6f84\u6e05 `\\kappa=\\ln2/(8\\pi^{2})$` \u662f sharp-cutoff \u7248"),
("R12","**\u64a4\u56de R10 \u5b9a\u7406 17 \u7684\u754c**\uff08`\\sum_k g^2$` \u5bf9\u6570\u53d1\u6563\uff09\u21d2 \u6362 `a^{2}c_{\\rm art}\\to0$`"),
("R16","\u66f4\u6b63 R15\uff1arenormalon \u6b67\u4e49\u662f `O(a^{2})$`\uff0c\u4e0d\u662f `O(1)$`"),
("R20","\u64a4\u56de R13 \u7684\u300c\u5355\u5708 artifact\u300d\u89e3\u91ca\uff08**\u5df2\u88ab R21 \u64a4\u9500**\uff09"),
("R21","**\u64a4\u9500 R20 \u7684\u64a4\u56de**\uff08\u8fc7\u5f3a\uff09\uff1aR13 \u7684 bubble \u6b63\u662f setting-sun\u3001\u5bf9\u8c61\u6b63\u786e\uff1b`m$`-\u4f9d\u8d56\u662f\u7269\u7406\u7684"),
("R22","**\u66f4\u6b63 `c_{\\rm art}^{(0)}$`\uff1a\u6309 R7 \u5b9a\u4e49\u5e94\u4e3a `+1$`\uff0c\u4e0d\u662f `-\\tfrac1{12}$`**\uff08\u5dee\u56e0\u5b50 `-12$`\uff09\uff1b\u6240\u6709\u7ed3\u8bba\u4e0d\u53d7\u5f71\u54cd"),
("R24","**\u6982\u5ff5\u62c6\u5206\uff1a`c_{\\rm kin}\\equiv1+O(a^{2}p^{2})$`\uff08\u8fd0\u52a8\u5b66\u3001\u65e0\u5185\u5bb9\uff09vs `c_{\\rm dyn}=1+O(g^{2})$`\uff08\u52a8\u529b\u5b66\u3001\u6709\u5185\u5bb9\uff09**"),
("R27","**\u65b9\u6cd5\u6ce8\u8bb0\uff1a\u4e09\u6b21\u9876\u70b9\u7684\u6570\u503c\u63d0\u53d6\u9047\u7b26\u53f7\u7ffb\u8f6c\u7b80\u5e76\uff08\u5e73\u9762\u6ce2\u7684\u5076\u7136\u62b5\u6d88\uff09**"),
("R28","**R27 \u7684\u300c\u672a\u53d6\u5f97\u300d\u64a4\u9500**\uff1a\u968f\u673a\u573a\u4e0b SU(2) `a_3\\ne0$`\u3001\u963f\u8d1d\u5c14 `a_3\\approx0$` \u5df2\u53d6\u5f97\uff0810 \u914d\u7f6e\u3001\u5c3a\u5ea6\u5206\u79bb 679\u00d7\uff09"),
("R30","**\u65b9\u6cd5\u5b66\u66f4\u6b63\uff1a\u53d8 `a$` \u7684\u683c\u70b9\u8ba1\u7b97\u5fc5\u987b\u4fdd\u6301 `Na$` \u56fa\u5b9a**\uff1bR26 \u7684\u8d1f `c_4$` \u662f\u6b20\u5206\u8fa8\u566a\u58f0"),
("R32","**\u64a4\u56de R31 \u7684\u300c\u7b26\u53f7\u968f `m$` \u53d8\u300d**\uff1a\u90a3\u662f `c_4(0.5,N)$` \u7684\u6709\u9650\u5c3a\u5bf8\u672a\u6536\u655b\uff1bR25 \u7684\u516c\u5f0f\u5728\u6bcf\u4e2a `(m,N)$` \u4e0a\u7cbe\u786e"),
("R36","**\u64a4\u56de R35 \u7684 `C_\\infty=0.1428578$`**\uff08\u504f\u79fb\u7f51\u683c\u4e0d\u542b `\\pi/2$` \u7684\u4f2a\u5f71\uff09\uff1b\u771f\u503c `\\frac14-\\frac{1}{\\pi^{2}}$`"),
("R37","**\u4fee\u6b63 R36 \u7684\u7b49\u7ea7**\uff1a`C_\\infty=\\frac14-\\frac1{\\pi^{2}}$` \u7684\u4e0b\u754c `[T]$`\u3001\u7b49\u5f0f `[C]$`\uff08\u4e0d\u7b49\u5206\u91cf\u7684\u5f52\u7ea6\u672a\u8bc1\uff09"),
("R41","**\u672c\u8282\u521d\u7248\u7684 `r=\\pi$` \u53d1\u6563\u662f\u8fdd\u53cd\u7ea6\u675f `\\lvert x_\\mu\\rvert\\le\\pi/2$` \u7684\u4f2a\u5f71**"),
("R43","**\u64a4\u56de R40 \u7684\u300c\u5b8c\u6574 `[T]$`\u300d**\uff1a\u5f52\u7ea6 `T\\le h(S)$` \u53ea\u5728 `S\\le1$` \u6709\u6548\uff1b`S\\in(1,2)$` \u53ea\u5269 `[C]$`"),
("R53","**\u64a4\u56de R51/R52 \u7684 `R(a)\\to1$`**\uff1a\u81ea\u7531\u6807\u91cf\u5168\u573a\u7ed9 `R(a)\\to0.10876$`\uff1b\u6b63\u786e\u8981\u6c42\u662f `R(a)\\ge c\\gt0$`\uff1b`\\sup a\\Delta_a\\lt\\infty$` \u7684\u7ed3\u8bba\u4ecd\u6210\u7acb"),
]
new = "## \u00a78 \u66f4\u6b63\u53f0\u8d26\uff08**%d \u6761**\uff09\n\n| \u8f6e | \u66f4\u6b63 |\n|---|---|\n"%len(rows)
for r,t in rows: new += "`%s` | %s |\n"%(r,t)
new += "\n"
s = s[:i] + new + s[j:]
io.open(f,"w",encoding="utf-8").write(s)
print("ledger rewritten with", len(rows), "rows")
