import io
# patch R47 sec.2/3 and R48 sec.4
p="docs/FORK4-R47-RG-TRANSPORT-SELFREF.md"
t=io.open(p,encoding="utf-8").read()
subs=[
 (r"m_0^2\ =\ m_k^2\ \frac{\prod_{j=1}^{k}(1-r_j)}{b^{2k}}",
  r"m_0^2\ =\ \frac{m_k^2}{b^{2k}\prod_{j=1}^{k}(1-r_j)}"),
 (r"$$m_0^2\ =\ m_k^2\ \frac{\prod_{j=1}^{k}(1-r_j)}{b^{2k}}\ $$",
  r"$$m_0^2\ =\ \frac{m_k^2}{b^{2k}\prod_{j=1}^{k}(1-r_j)}\qquad(\textbf{第 49 轮更正：}\prod\textbf{ 在分母})$$"),
]
n=0
for a,b in subs:
    if a in t: t=t.replace(a,b); n+=1
io.open(p,"w",encoding="utf-8").write(t)
print("R47 formula fixed:",n)
