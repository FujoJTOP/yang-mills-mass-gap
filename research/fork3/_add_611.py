import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
anchor="## \u00a77 **\u5269\u4f59 `[U]$\uff08\u4e24\u6761\uff09**"
add = """## \u00a76.11 **\u5404\u5411\u5f02\u6027\u5e38\u6570 `A_\\infty=\\frac18$`\uff08R41\u2013R48\uff09**

$$\\boxed{\\ A_\\infty:=\\lim_{a\\to0}\\max_{\\lvert p\\rvert=\\lvert p'\\rvert}\\frac{\\big\\lvert G_a(p)-G_a(p')\\big\\rvert}{a^{2}}=\\frac18\\ }$$

**\u4e03\u6b65\u94fe\uff08\u5168 `[T]$`\uff09\uff1a**

1. **\u6362\u5143 `x=ap/2$` \u21d2 `\\frac{\\lvert G_a(p)-G_a(p')\\rvert}{a^{2}}\\to\\frac{\\lvert S-S'\\rvert}{4SS'}$**\uff08`\\lvert x\\rvert=\\lvert x'\\rvert=r$`\uff09
2. **`A_\\infty=\\max_r\\frac{\\lvert S_{\\max}-S_{\\min}\\rvert}{4S_{\\max}S_{\\min}}$**
3. **`S_{\\max}=4\\sin^{2}(r/2)$**\uff08Schur-\u51f9\uff0cR41\uff09
4. **`r\\le\\pi/2$`\uff1a`S_{\\min}=\\sin^{2}r$` \u21d2 `f=\\frac{1}{16\\cos^{2}(r/2)}$`\uff0c\u9012\u589e\u5230 `\\frac18$`**\uff08R42\uff09
5. **`r\\gt\\pi/2$`\uff1a`S_{\\min}\\ge\\max\\big(1,\\frac{4r^{2}}{\\pi^{2}}\\big)$`**\uff08`\\sin^{2}u\\ge\\frac{4u^{2}}{\\pi^{2}}$`\uff0cR46\uff09
6. **\u21d2 `f\\le h(r)$`\uff1b`h'\\lt0\\iff\\Phi(u)\\gt1$`\uff08`u=r/2$`\uff09**\uff08R47\uff09
7. **`\\Phi(u)=\\frac{\\pi^{2}\\tan u\\sin^{2}u}{4u^{3}}$` \u9012\u589e\uff1a`\\frac{d}{du}\\ln\\Phi=\\frac{2}{\\sin2u}+2\\cot u-\\frac{3}{u}\\ge4-\\frac{12}{\\pi}=0.1803\\gt0$**\uff08R48\uff09

$$\\boxed{\\ \\Phi\\Big(\\frac\\pi4\\Big)=\\frac{8}{\\pi}=2.5464790895\\gt1\\ }$$

**\u7b49\u53f7\u5728 `r=\\pi/2$`\u3001`x_1=(\\pi/2,0,0,0)$`\uff08`S=1$`\uff09\u4e0e `x_2=(\\pi/4,\\pi/4,\\pi/4,\\pi/4)$`\uff08`S=2$`\uff09\uff1a`f=\\frac{\\lvert2-1\\rvert}{4\\cdot2\\cdot1}=\\frac18$`\u3002**

---

"""
if "6.11" not in s:
    s=s.replace(anchor,add+anchor,1)
    io.open(f,"w",encoding="utf-8").write(s); print("added 6.11")
else: print("already")
