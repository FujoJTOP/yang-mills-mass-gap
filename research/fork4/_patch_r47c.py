import io
p="docs/FORK4-R47-RG-TRANSPORT-SELFREF.md"
t=io.open(p,encoding="utf-8").read()
subs=[
 (r"$$\boxed{\ \textbf{⇒ }m_0\ \textbf{自己出现在 }k\ \textbf{里（}k=\log_b(1/m_0)\textbf{），输运方程是}\textbf{自指的}\ }$$",
  r"$$\boxed{\ \textbf{（第 49 轮更正）}\textbf{不是自指}:\quad \textbf{代 }b^k=1/m_0\ \textbf{后 }m_0\ \textbf{消掉，得}\ m_k^2=\prod(1-r_j)\ }$$"),
 ("**⇒ 这**不是**一个「从粗到细」的单向不等式；它是一个**自洽方程**。**",
  "**⇒ \u26a0\ufe0f \u7b2c 49 \u8f6e\u66f4\u6b63\uff1a\u5b83**\u4e0d\u662f**\u81ea\u6070\u65b9\u7a0b\u3002\u4ee3\u5165 `b^k=1/m_0` \u540e `m_0` \u6d88\u6389\uff0c\u5f97\u5230\u7684\u662f**\u663e\u5f0f**\u5173\u7cfb `m_k^2=\\prod(1-r_j)`\u3002**"),
 ("**⇒ 它**不能**直接给 `m_0$` 的下界**（要先知道 `m_0$` 才能定 `k$`）；但它是 `(I3f)$` 的**正确代数形状**。**",
  "**⇒ \u26a0\ufe0f \u7b2c 49 \u8f6e\u66f4\u6b63\uff1a\u5b83**\u4e0d\u7ed9** `m_0` \u7684\u4efb\u4f55\u4fe1\u606f\uff08`m_0` \u6d88\u6389\u4e86\uff09\u3002\u5b83\u53ea\u544a\u8bc9\u6211\u4eec\uff1a\u5728\u76f8\u5173\u957f\u5ea6\u90a3\u4e00\u5c42\uff0c\u6709\u6548\u8d28\u91cf\u7684\u5e73\u65b9 = `\\prod(1-r_j)`\u3002\u8fd9**\u6b63\u662f** GL2b \u7684\u5b9e\u8d28\uff08\u8de8\u5c3a\u5ea6\u5173\u7cfb\u3001\u4e0d\u7ed9\u7ec6\u5c3a\u5ea6\u754c\uff09\u3002**"),
 ("**§3 自指结构 `m_0^4=m_k^2\\prod(1-r_j)$** | **`[T]$`** |",
  "**§3 \u4ee3\u5165\u540e `m_k^2=\\prod(1-r_j)$\u3001`m_0` \u6d88\u6389\uff08\u7b2c 49 \u8f6e\u66f4\u6b63\uff1b\u300c\u81ea\u6307\u300d\u5df2\u64a4\uff09** | **`[T]$`** |"),
]
n=0
for a,b in subs:
    if a in t: t=t.replace(a,b); n+=1
    else: print("R47 MISS:",a[:50])
io.open(p,"w",encoding="utf-8").write(t)
print("R47 prose fixed:",n,"/",len(subs))

p2="docs/FORK4-R48-RG-TRANSPORT-CORRECTED.md"
u=io.open(p2,encoding="utf-8").read()
subs2=[
 ("**由 `m_0^2=m_k^2\\prod/b^{2k}$` 与 `b^k=1/m_0$`（`k$` 的定义）：**",
  "**\u26a0\ufe0f \u7b2c 49 \u8f6e\u66f4\u6b63\uff1a\u6b63\u786e\u5f0f\u662f `m_0^2=m_k^2/(b^{2k}\\prod)`\uff08`\\prod` \u5728**\u5206\u6bcd**\uff09\u3002\u7531\u5b83\u4e0e `b^k=1/m_0`\uff1a**"),
 (r"$$m_0^2=m_k^2\prod\cdot m_0^2\quad\Longrightarrow\quad 1=m_k^2\prod\quad\Longrightarrow\quad m_k^2=\frac{1}{\prod(1-r_j)}$$",
  r"$$m_0^2=\frac{m_k^2\,m_0^2}{\prod}\quad\Longrightarrow\quad 1=\frac{m_k^2}{\prod}\quad\Longrightarrow\quad m_k^2=\prod(1-r_j)$$"),
 ("**\u21d2 \u8fd9**\u6b63\u662f** GL2b \u7684\u5b9e\u8d28\uff1a`\\Delta_{\\rm coarse}\\ge\\Delta_{\\rm fine}$` \u2014\u2014 \u8de8\u5c3a\u5ea6\u7684\u5173\u7cfb\u5b58\u5728\uff0c\u4f46\u5b83**\u4e0d**\u7ed9\u7ec6\u5c3a\u5ea6\u7684\u754c\u3002**",
  "**\u21d2 \u8fd9**\u6b63\u662f** GL2b \u7684\u5b9e\u8d28\uff1a`\\Delta_{\\rm coarse}\\ge\\Delta_{\\rm fine}$` \u2014\u2014 \u8de8\u5c3a\u5ea6\u7684\u5173\u7cfb\u5b58\u5728\uff0c\u4f46\u5b83**\u4e0d**\u7ed9\u7ec6\u5c3a\u5ea6\u7684\u754c\u3002\uff08\u7b2c 49 \u8f6e\uff1a\u4e14\u4ee3\u5165\u540e `m_0` \u76f4\u63a5\u6d88\u6389\uff0c\u8fde\u9690\u5f0f\u65b9\u7a0b\u90fd\u4e0d\u662f\u3002\uff09**"),
]
m=0
for a,b in subs2:
    if a in u: u=u.replace(a,b); m+=1
    else: print("R48 MISS:",a[:50])
io.open(p2,"w",encoding="utf-8").write(u)
print("R48 prose fixed:",m,"/",len(subs2))
