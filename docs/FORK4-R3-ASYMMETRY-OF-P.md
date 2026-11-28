# 分叉4 · 第 3 轮：**`(P)$` 的两侧结构不对称** —— `limsup$` 侧可用谱表示压出，`liminf$` 侧**需要 UV 输入**（GAP-1 与 GAP-2 不独立）

> **⚠️ 更正（第 20 轮，`docs/FORK4-R20-CORRECTION-COTH-BOUND.md`）**：本文 §2.1 的 `\coth(s/2)\le2/s$` **是错的**。正确为 `\coth(s/2)=\frac2s+\frac s6-\cdots\gt\frac2s$`，故 `1\le\coth\le1+\frac2s$`。
> **⇒ 本文的 `\chi_L\le\frac2m\chi_{\rm static}$` 应为 `\chi_L\le(1+\frac2m)\chi_{\rm static}$`；`m\le2\chi_{\rm static}/\chi_L$` 应为 `m\le\frac{2\chi_{\rm static}}{\chi_L-\chi_{\rm static}}$`。**
> **结论方向（谱表示给 `m$` 上界、`liminf$` 侧需 UV 输入）**不受影响**；错误只在两个常数形式。本文正文保留原样作为记录。**

> 分叉4（goal `goal-433d8102`）。第 2 轮把 GAP-2 归约到 `(P): m_{\rm lattice}/a\to C\in(0,\infty)$`。
> **本轮做谱表示分析，结论是 `(P)$` 的上下两侧**难度不对称**，且下侧需要 GAP-1 的 UV 输入。**

---

## §1 谱表示（`[T]$`，引分叉2 的定理 B′）

**取可观测量 `q=\tfrac12\tr U_p$`（固定取向），连通关联函数 `\Gamma(t,\vec x)=\langle q(t,\vec x)q(0)\rangle-\langle q\rangle^2$。**

**由反射正性 + 平移不变（分叉2 `INFINITE-VOLUME-EQUIV.md` 的定理 B′）：对每个 `\vec x$`，存在有限正测度 `\nu_{\vec x}\ge0$` 使**

$$\Gamma(t,\vec x)\ =\ \int_{[m,\infty)}e^{-s\,|t|}\,d\nu_{\vec x}(s),\qquad \int d\nu_{\vec x}\ =\ \Gamma(0,\vec x)$$

**其中 `m=m_{\rm lattice}$` 是质量隙（`\inf{\rm supp}\,\nu_{\vec x}\ge m$）。**

**⚠️ 注意：谱表示只在 TIME 方向成立（不假设 OS1 旋转不变）——这与分叉3 的 `(H-rot)$` 状态一致。**

---

## §2 `\chi_L$` 的谱表达式（`[T]$`）

**定理 5.0 的 `\chi_L=\frac{\rm Var(Q_L)}{L^4}=\sum_{z\in\Lambda_L}\Gamma(z)$（`[T]$`，`THEOREM-machine-closed.md`）。把它按时间/空间拆开：**

$$\chi_L\ =\ \sum_{\vec x}\sum_{t\in\mathbb Z}\Gamma(t,\vec x)\ =\ \sum_{\vec x}\int d\nu_{\vec x}(s)\ \underbrace{\frac{1+e^{-s}}{1-e^{-s}}}_{=\,\coth(s/2)}$$

**（周期边界：`\sum_{t\in\mathbb Z_L}e^{-s|t|} = \coth(s/2)+O(e^{-sL})$。）**

### 2.1 两个方向的界（`[T]$）

**因 `\coth(s/2)\ge1$` 且（对 `s\ge m$`、`m\le2$`）`\coth(s/2)\le 2/s\le2/m$：**

$$\boxed{\ \chi_{\rm static}\ \le\ \chi_L\ \le\ \frac{2}{m_{\rm lattice}}\,\chi_{\rm static}\qquad\textbf{其中 }\chi_{\rm static}:=\sum_{\vec x}\Gamma(0,\vec x)\ }$$

**⇒ 立即得**

$$\boxed{\ m_{\rm lattice}\ \le\ \frac{2\,\chi_{\rm static}}{\chi_L}\ \le\ 2\,\chi_{\rm static}\quad(\textbf{用 }\chi_L\le1,\ [T])\ }$$

**⇒ **`m$` 的上界**（= `(P)$` 的 `limsup$` 侧）由谱表示 + 求和规则**直接给出**。**
**⇒ **`m$` 的下界**（= `(P)$` 的 `liminf$` 侧、**质量隙本身**）**没有**从这两个不等式出来** —— `m$` 在**分母/分子**的位置决定了方向。**

---

## §3 **结构性的不对称**（本轮核心）

| `(P)$` 的一侧 | 需要的数学 | 谱表示给什么 | 状态 |
|---|---|---|---|
`\limsup m_{\rm lattice}/a\lt\infty$`（非平凡性） | `m$` 的**上界** | **给**（`m\le2\chi_{\rm static}/\chi_L$`，`[T]$`） | **可攻**（但见 §4：这是**分叉3 的「非平凡性」**） |
`\liminf m_{\rm lattice}/a\gt0$`（**质量隙**） | `m$` 的**下界** | **不给** | `[U]$`，Clay 的核 |

### 3.1 为什么下界难（精确原因）

**要 `m\ge m_0$`，由 `\chi_L\le(2/m)\chi_{\rm static}$` 需 `m\ge 2\chi_{\rm static}/\chi_L$` —— 方向**反了**。**

**要把它反过来，需要 `\coth(s/2)\le C$` **对全部 `s\in{\rm supp}\,\nu$** 一致成立，即需要 **`s$` 的上界**。**
**而 `s$` 的上界 = **谱的高端控制** = **UV 控制**。**

$$\boxed{\ \textbf{⇒ `(P)$` 的 } \liminf\ \textbf{侧需要 UV 输入（谱高端界），即需要 GAP-1 的产物}\ }$$

**⇒ **GAP-1 与 GAP-2 不是独立的**：质量隙的下界要吃 UV 控制。**

### 3.2 一个重要的**非**结论（防止过度声明）

**⚠️ 这不等于说 `(P)$` 的下侧**在逻辑上**依赖 GAP-1 的**全部**内容。**
**它只说：用「谱表示 + 求和规则」这条工具链推不出下界，因为 `\coth$` 在 `s\to\infty$` 时饱和到 `1$`、把信息丢掉了。**
**可能存在**不**经过 `\chi_L$` 的路线（例如直接对 `T$` 用正性/单调性）—— 那些路线本轮**未**排除。**

---

## §4 **交付给分叉3**（`CLAUDE.md §6.2` 允许的「交付」类）

**`m_{\rm lattice}\le2\chi_{\rm static}/\chi_L\le2\chi_{\rm static}$`（`[T]$`）是分叉3 的「非平凡性」一栏的**可用工具**：**
**它把「非平凡性」从「需要构造试探函数」变成「需要 `\chi_{\rm static}$` 的界」。**
**⇒ 已写入 `FORK-COORDINATION.md` 追加记录（一条，不展开）。**

**⚠️ 我自己**不**用这条工具（那是分叉3 的命题）；只交付。**

---

## §5 本轮对**我的**命题（下侧）的实质推进

**由 §3.1，`\liminf$` 侧的新靶是：**

$$\boxed{\ \textbf{(S)}:\quad \sup_{s\in{\rm supp}\,\nu_{\vec x}}\ s\ \le\ S_0(\beta)\quad\textbf{对全部 }\vec x\ \textbf{一致，且 } S_0\ \textbf{与 } m\ \textbf{的比有界}\ }$$

**⇒ 即：**谱不能有太高的尾巴**（等价于 `\Gamma(t,\vec x)$` 在 `t=0$` 附近不够「陡」）。**
**⇒ 这是一个**关于短时（UV）行为**的陈述 —— 与我第 2 轮的「窗口」结论一致（可用的界必须率 `=1/(8b_0)$`，即必须由 UV/跑动耦合给出）。**

**⇒ 本轮把「GAP-2 需要什么」从「一个纯数 `C$`」（第 2 轮）进一步精确为「一条 UV 谱高端界 `(S)$`」。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§1 谱表示（TIME 方向，引分叉2 定理 B′）** | **`[T]$`** |
**§2 `\chi_{\rm static}\le\chi_L\le(2/m)\chi_{\rm static}$** | **`[T]$`** |
**§2.1 `m\le2\chi_{\rm static}/\chi_L\le2\chi_{\rm static}$** | **`[T]$`** |
**§3 上下两侧不对称；下侧需谱高端界** | **`[T]$`（结构）** |
**§4 交付：`m$` 上界工具给分叉3** | **`[T]$`（交付）** |
**§5 `(S)$`：谱高端界** | **`[U]$`** |
**`(P)$` 本身** | **`[U]$`** |
**GAP-2** | **`[U]$`** |

---

## §7 下一手

**`(S)$` 是**短时**（UV）命题。可能的路线（按与我的 scope 的贴合度）：**

1. **`\Gamma(t,\vec x)$` 在小 `t$` 处的**指数陡度**：从 `\chi_L$` 与 `\Gamma(0,\vec x)$` 的比值反推 `s$` 的上界。**`\chi_L\ge\chi_{\rm static}$` 已给 `s_{\max}\gtrsim$` 无信息（下界）。**
2. **用 `\Gamma(t,\vec x)$` 的 `t=0,1$` 两个值**：`\Gamma(1)/\Gamma(0)=\langle s\rangle$`-型平均。**若能独立算出 `\Gamma(1)/\Gamma(0)$`（格点量，可数值），就得到 `s$` 的一个有效值。**
3. **⇒ 下一轮：做第 2 条 —— 把 `m$` 的下界与**可测的格点比值** `\Gamma(1)/\Gamma(0)$` 联系起来，看能否得到 `m\ge f(\Gamma(1)/\Gamma(0))$` 型的**严格不等式**。**

---

## §8 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \chi_{\rm static}\ \le\ \chi_L\ \le\ \frac{2}{m_{\rm lattice}}\chi_{\rm static},\qquad m_{\rm lattice}\ \le\ 2\chi_{\rm static}\ (\text{用 }\chi_L\le1)\ }$$

$$\boxed{\ \textbf{`(P)$` 的 }\limsup\textbf{ 侧有谱表示工具；}\liminf\textbf{ 侧（质量隙）需谱高端界 }(S)\ ——\ \textbf{GAP-2 下侧需要 UV 输入}\ }$$

**⇒ 本轮把 GAP-2 的困难定位成一条**可命名的 UV 命题 `(S)$`**，并发现 GAP-1 与 GAP-2 **在工具层面耦合**（不是逻辑等价，是「下界要吃 UV」）。**

**⇒ 同时向分叉3 交付一条 `[T]$` 工具（`m$` 的上界），不重复其命题。**

$$\boxed{\ \text{Clay 未证。下一手 = 把 }m\ \text{的下界与可测格点比值 }\Gamma(1)/\Gamma(0)\ \text{的严格不等式写出来。}\ }$$
