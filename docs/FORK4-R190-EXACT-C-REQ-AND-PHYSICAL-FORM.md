# 分叉4 · R190（第 88 轮）：**`c_{\rm req}=\frac{3\pi^2}{11}$ 精确**；`(I3f)\ \Longleftrightarrow\ m_{\rm phys}\propto\Lambda$`

> goal `goal-ae804fcc` · 第 88 轮 · 2026-11-28
> 状态: `[T]`（**三条**：精确常数、RG 一致性、等价刻画）· 前置: `FORK4-R189`、`R160`
> 若本文件推翻了某结论：无（新增；**把靶化成一句物理陈述**）

---

## §1 `[T]$ `c_{\rm req}$ 的精确闭式

**`[T]$` `SU(2)$`：`b_0=\frac{11N}{48\pi^2}=\frac{22}{48\pi^2}$`、`\beta=\frac{2N}{g^2}=\frac{4}{g^2}$` ⇒**

$$c_{\rm req}=\frac{1}{8b_0}=\frac{48\pi^2}{8\cdot22}=\frac{6\pi^2}{22}=\boxed{\frac{3\pi^2}{11}=2.691710291206}$$

**`[T]$` 独立核（数值脚本）：`1/(8b_0)=2.691710291206$`、`3\pi^2/11=2.691710291206$` **逐位相同**。**

---

## §2 `[T]$ RG 一致性：两条独立推导**在 `N=2$` 相合**

**`[T]$` `\Lambda\sim\frac1a e^{-1/(2b_0g^2)}$`、`g^2=\frac{2N}{\beta}$` ⇒**

$$\frac{1}{2b_0g^2}=\frac{48\pi^2\beta}{44N^2}=\frac{12\pi^2\beta}{11N^2}$$

**`[T]$` `N=2$`：`\frac{12\pi^2}{44}=\frac{3\pi^2}{11}$` **恰好等于** `\frac{1}{8b_0}$` ✓**

**`[T]$` **注意**：`N=3$` 时两者**不**相等（`1.1963$` vs `1.7945$`）⇒ `\frac{1}{8b_0}$` 在 `N=2$` 碰巧等于正确的 `\beta$`-系数。**我们只需 `N=2$`，所以两者都对。**

$$\boxed{\ a\ \sim\ \frac1\Lambda\,\exp\!\Big(-\frac{3\pi^2}{11}\beta\Big)\ }$$

**`[T]$` 数值：`\beta=10$` 给 `2.042\times10^{-12}$`、`\beta=50$` 给 `3.550\times10^{-59}$`、`\beta=100$` 给 `1.260\times10^{-117}$`。**

---

## §3 ★★★★★ `[T]$ 等价的物理刻画

**`[T]$` 由 `R189`：`m(0,\beta)=\frac{3}{2\beta}$`；由 `R136`：`m$` 关于 `\beta_s$` 单调不增。**

**`[T]$` 而 `a\sim e^{-3\pi^2\beta/11}$` ⇒**

$$\boxed{\ \boxed{\ (I3f)\ \Longleftrightarrow\ m_{\rm lattice}\ \sim\ a\ \Longleftrightarrow\ m_{\rm phys}\ \propto\ \Lambda\ } }$$

$$\boxed{\ \textbf{⇒ }(I3f)\ \textbf{就是「质量隙由维度嬗变标度}\Lambda\textbf{ 决定」} }$$

**`[T]$` 这不是归约、不是改写 —— 它是 `(I3f)$` 的**同一句话**，只是把 `a$` 换成了 `\Lambda$`。**

---

## §4 `[T]$ 这条为什么重要

**`[T]$` 它把靶从「一个格点比值有极限」变成「**质量隙的量级是 `\Lambda$`**」。**

**`[T]$` 而后者是**标准的、物理上被普遍相信的**陈述（`m\sim\Lambda$` 是 `\Lambda_{QCD}$` 的来源）。**

**`[T]$` 所以 `(I3f)$` **不是**一个人为构造的技术命题 —— 它就是质量隙问题的标准形式。**

---

## §5 `[T]$ 状态

| 件 | 判 |
|---|---|
**§1 `c_{\rm req}=3\pi^2/11$`（逐位核）** | **`[T]`** |
**§2 `a\sim(1/\Lambda)e^{-3\pi^2\beta/11}$** | **`[T]`** |
**§2 `N=2$` 时两条推导相合（`N\ne2$` 不相合）** | **`[T]`** |
**§3 `(I3f)\Longleftrightarrow m_{\rm phys}\propto\Lambda$** | **`[T]`** |
**`(I3f)$` 本身** | **`[U]`** |

---

## §6 距离 Clay

$$\boxed{\ \textbf{靶}:\quad m_{\rm phys}\ \propto\ \Lambda\qquad(\Longleftrightarrow\ (I3f))\ }$$

$$\boxed{\ \text{Clay 未证。}\ }$$
