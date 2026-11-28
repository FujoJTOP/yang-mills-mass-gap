
---

## §6.14 **(H-rot) 非微扰部分的完整归约（R67–R81，本 goal）**

> goal `goal-b6167876` 的产物。目标：`a^{2}c_{\rm dyn}(a)\to0$` 沿连续极限轨迹。

### 6.14.1 主定理（`[T]$`，条件于 (G)）

$$\boxed{\ \exists\sigma\gt0,\ K\lt\infty:\ \lvert c_n\rvert\le K^{n}(n!)^{\sigma}\quad\Longrightarrow\quad a^{2}c_{\rm dyn}(a)=O(a^{2})\ \xrightarrow[a\to0]{}\ 0\ }$$

**速率 `O(a^{2})$`；显式 `\varepsilon=4$`（`c_{\rm dyn}=O(a^{2})=O(a^{-2+4})$`），远超所需的 `\varepsilon=2$`。**

### 6.14.2 归约链（全 `[T]$`）

| 步 | 内容 | 出处 |
|---|---|---|
**(i)** | `(H-rot)\iff a^{2}c_{\rm dyn}\to0$` | R24/R68 |
**(ii)** | `c_{\rm dyn}(a)=\Phi(g(a))$`（**量纲**：无量纲 + 纯 SU(2) 只有 `g$` 一个参数；`a\Lambda$` 也是 `g$` 的函数） | R67/R68 |
**(iii)** | `c_{\rm dyn}$` **规范不变**（R24 定义在 `S^{(a)}_m$` 上） | R78 |
**(iv)** | 目标 ⟺ `\Phi(g)=o(e^{1/(b_0g^{2})})$` | R68 |
**(v)** | 渐近级数最优截断：`n_*=u^{-1/\sigma}$`（`u=Kg^{2}$`），`S\le1+n_*u$` | R75/R79 |
**(vi)** | `\sigma\ge1:\ n_*u=u^{1-1/\sigma}\le1$ ⇒ `S\le2$ ⇒ `\lvert\Phi\rvert\le3$` | R79 |
**(vii)** | 余项 `\le Ce^{-\sigma n_*}$`（超指数小）⇒ 不影响 | R70/R79 |

### 6.14.3 唯一缺口：(G)

$$\boxed{\ \textbf{(G)}:\quad\exists\sigma\gt0:\ \lvert c_n\rvert\le K^{n}(n!)^{\sigma}\qquad\textbf{`[C]$}}$$

**支持：**
- **图计数 `\le K_1^{n}n!$`（`[T]$`，组合）**
- **0 维四次模型上 `\sigma=1$`、`K=16$`（`[T]$`，R80 修正后）**
- **物理文献的 renormalon 分析（`n!$` 是正确阶，非严格；R73）**

**证明路线（R77）：**S2（图枚举，组合）+ S3（逐图 UV 减除，标准）+ **S4（一致界，研究级 —— 唯一真障碍）**。

### 6.14.4 `(C2)$` 与非平凡性的关系（R81 更正）

$$\boxed{\ (C2)\ \Longrightarrow\ S\ne S^{\rm free}\qquad\textbf{但}\qquad (C2)\ \not\Longrightarrow\ \text{非平凡性} }$$

**反例：`\mathrm{spec}H=\{0\}$`（空隙空真、非自由、但 `\chi=0$`）。**
**正确链：`\textbf{Clay}\Longleftarrow(I1)\wedge(C2)\wedge[\chi_{\rm phys}\gt0]$。**

**⚠️ 但 7.3（`a\Delta_a=O(1)$`）确由 `(C2)$` 蕴含（`\Delta_a\to m$` 有限 ⇒ `a\Delta_a=am\to0$`）。**

---

