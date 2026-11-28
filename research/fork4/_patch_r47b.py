import io
p="docs/FORK4-R47-RG-TRANSPORT-SELFREF.md"
t=io.open(p,encoding="utf-8").read()
subs=[
 (r"$$m_0^2\ =\ m_k^2\ \frac{\prod(1-r_j)}{(1/m_0)^2}\ \Longrightarrow\ \boxed{\ m_0^4\ =\ m_k^2\prod_{j=1}^{k}(1-r_j)\ }$$",
  r"$$m_0^2\ =\ \frac{m_k^2}{(1/m_0^2)\prod(1-r_j)}\ \Longrightarrow\ 1=\frac{m_k^2}{\prod(1-r_j)}\ \Longrightarrow\ \boxed{\ m_k^2\ =\ \prod_{j=1}^{k}(1-r_j)\ }$$"
  "\n\n**\u26a0\ufe0f \u7b2c 49 \u8f6e\u66f4\u6b63**\uff1a\u5f52\u5e76\u540e `m_0` **\u6052\u7b49\u6d88\u6389**\uff0c\u4e0d\u4ea7\u751f `m_0^4`\u3002\u4e0b\u9762 \u00a73 \u53ca\u672c\u8282\u540e\u6587\u7684\u300c\u81ea\u6307\u300d\u6807\u7b7e**\u5df2\u64a4**\uff08\u5b83\u662f\u663e\u5f0f\u5173\u7cfb\uff0c\u4e0d\u542b `m_0`\uff09\u3002"),
 (r"$$\boxed{\ \textbf{输运是}\textbf{自指的}:\quad m_0^4=m_k^2\prod_{j=1}^{k}(1-r_j),\quad k=\log_b\frac1{m_0}\ }$$",
  r"$$\boxed{\ \textbf{（第 49 轮更正）}\quad m_0^2=\frac{m_k^2}{b^{2k}\prod(1-r_j)}\ ;\qquad \textbf{代 }b^k=\frac1{m_0}\ \Longrightarrow\ m_k^2=\prod_{j=1}^{k}(1-r_j)\ }$$"
  "\n\n**\u26a0\ufe0f \u300c\u81ea\u6307\u300d\u6807\u7b7e\u5df2\u64a4**\uff1a\u4ee3\u5165\u540e `m_0` \u6d88\u6389\uff0c\u5f97\u5230\u7684\u662f**\u663e\u5f0f**\u5173\u7cfb `m_k^2=\\prod`\u3002**"),
]
n=0
for a,b in subs:
    if a in t: t=t.replace(a,b); n+=1
    else: print("MISS:",a[:60])
io.open(p,"w",encoding="utf-8").write(t)
print("R47 sec3 fixed:",n)
# R48 sec.4
p2="docs/FORK4-R48-RG-TRANSPORT-CORRECTED.md"
u=io.open(p2,encoding="utf-8").read()
a=r"$$m_k^2=\frac{1}{\prod(1-r_j)}$$"
b=r"$$m_k^2=\prod(1-r_j)\qquad(\textbf{第 49 轮更正：原写 }1/\prod\textbf{，错；代 }b^k=1/m_0\textbf{ 后 }m_0\textbf{ 消掉，得 }m_k^2=\prod)$$"
if a in u: u=u.replace(a,b); print("R48 sec4 fixed")
else: print("R48 MISS")
io.open(p2,"w",encoding="utf-8").write(u)
