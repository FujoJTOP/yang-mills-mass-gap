import io
p="docs/FORK4-R48-RG-TRANSPORT-CORRECTED.md"
t=io.open(p,encoding="utf-8").read()
subs=[
 ("**\u7531 `m_0^2=m_k^2\\prod/b^{2k}$` \u4e0e `b^k=1/m_0$`\uff08`k$` \u7684\u5b9a\u4e49\uff09\uff1a**",
  "**\u26a0\ufe0f \u7b2c 49 \u8f6e\u66f4\u6b63\uff1a\u6b63\u786e\u5f0f\u662f `m_0^2=m_k^2/(b^{2k}\\prod)`\uff08`\\prod` \u5728**\u5206\u6bcd**\uff09\u3002\u7531\u5b83\u4e0e `b^k=1/m_0`\uff1a**"),
 (r"$$m_0^2=m_k^2\prod\cdot m_0^2\quad\Longrightarrow\quad 1=m_k^2\prod\quad\Longrightarrow\quad m_k^2=\frac{1}{\prod(1-r_j)}$$",
  r"$$m_0^2=\frac{m_k^2\,m_0^2}{\prod}\quad\Longrightarrow\quad 1=\frac{m_k^2}{\prod}\quad\Longrightarrow\quad m_k^2=\prod(1-r_j)$$"),
]
n=0; miss=[]
for a,b in subs:
    if a in t: t=t.replace(a,b); n+=1
    else: miss.append(1)
io.open(p,"w",encoding="utf-8").write(t)
print("R48 fixed",n,"of",len(subs),"; misses:",len(miss))
