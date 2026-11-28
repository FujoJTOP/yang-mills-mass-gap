import io
def fix(p, subs, tag):
    t=io.open(p,encoding="utf-8").read(); n=0; miss=[]
    for a,b in subs:
        if a in t: t=t.replace(a,b); n+=1
        else: miss.append(a[:45])
    io.open(p,"w",encoding="utf-8").write(t)
    print(tag,"fixed",n,"miss",len(miss))
    for m in miss: print("   MISS:",m.encode("ascii","replace").decode("ascii"))

fix("docs/FORK4-R19-FINAL-CONSOLIDATED-STATE.md",[
 (r"`5$` | `k_{R7}=2\pi^2/c_{\rm req}$` | `22/3=7.3333$` | 同上 |",
  r"`5$` | `k_{R7}=2\pi^2/c_{\rm req}$`（`n=1$`） | `22/3=7.3333$`（**非整数 ⇒ 旧推断**；**第 50 轮已撤回**：`n=3$` 时 `k=22$` 整数） | 同上 |"),
 (r"$$\boxed{\ \textbf{十条 }[T]\textbf{ 引理固定 (I3f) 的形状；六类工具定量失效；半经典族精确排除（}k=22/3\notin\mathbb Z\textbf{）}\ }$$",
  r"$$\boxed{\ \textbf{十四条 }[T]\textbf{ 引理固定 (I3f) 的形状；六类工具定量失效；{半经典族\textbf{不}被排除}（}c_{\rm req}=2\cdot3\pi^2/22\textbf{，第 50 轮撤回 L7）}\ }$$"),
], "R19")

fix("docs/FORK4-R45-ATTRIBUTION-CORRECTION.md",[
 (r"**`c_{\rm req}\notin\{0\}\cup\{2n\pi^2/k\}$`（`k=22/3$`）** | **否** | **新的半经典族排除**（分叉2 提供机制集，我提供判据） |",
  r"~~**`c_{\rm req}\notin\{0\}\cup\{2n\pi^2/k\}$`（`k=22/3$`）**~~ | **—** | **\u5df2\u64a4\u56de\uff08\u7b2c 50 \u8f6e\uff09**\uff1a`n=3,k=22$` \u7ed9\u9010\u4f4d\u76f8\u540c \u21d2 \u534a\u7ecf\u5178\u65cf\u4e0d\u88ab\u6392\u9664 |"),
], "R45")

fix("docs/FORK4-R7-UNIFIED-MECHANISM-TABLE.md",[
 (r"**§3.2 `c_{\rm req}/\pi^2=6/22$`、`k=22/3\notin\mathbb Z$`（精确核验）** | **`[T]$`** |",
  r"**§3.2 **~~`c_{\rm req}/\pi^2=6/22$`、`k=22/3\notin\mathbb Z$`~~** | **`[NG]$`（第 50 轮撤回）**：`n=3$` 时 `k=22$` **是整数**、`2\cdot3\pi^2/22=c_{\rm req}$` **逐位相同** ⇒ **半经典族不被排除** |"),
], "R7")
