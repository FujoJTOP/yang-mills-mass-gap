import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
old="7. **`\\Phi(u)=\\frac{\\pi^{2}\\tan u\\sin^{2}u}{4u^{3}}$` \u9012\u589e\uff1a`\\frac{d}{du}\\ln\\Phi=\\frac{2}{\\sin2u}+2\\cot u-\\frac{3}{u}\\ge4-\\frac{12}{\\pi}=0.1803\\gt0$**\uff08R48\uff09"
new=("7. **`\\Phi(u)=\\frac{\\pi^{2}\\tan u\\sin^{2}u}{4u^{3}}$` \u9012\u589e\uff08R48+R49\uff09\uff1a\u4ee4 `t=\\tan u\\in[1,\\infty)$`\uff0c"
"`L=\\frac{d}{du}\\ln\\Phi=\\frac{t^{2}+3}{t}-\\frac{3}{\\arctan t}$`\uff0c"
"`L\\gt0\\iff F(t):=(t^{2}+3)\\arctan t-3t\\gt0$`\uff1b"
"**`F''=2\\arctan t+\\frac{2t(t^{2}-1)}{(1+t^{2})^{2}}\\ge\\frac{\\pi}{2}\\gt0$` \u21d2 `F'\\ge F'(1)=\\frac{\\pi}{2}-1\\gt0$` \u21d2 `F\\ge F(1)=\\pi-3\\gt0$`**")
if old in s:
    s=s.replace(old,new,1)
    io.open(f,"w",encoding="utf-8").write(s); print("6.11 updated")
else:
    print("anchor miss"); print(repr(s[s.find("7. **`\\Phi"):s.find("7. **`\\Phi")+200]))
