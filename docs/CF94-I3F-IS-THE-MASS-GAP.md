# 构造性场论 · CF94：**`(I3f)$` 是质量隙的**改写**，不是独立输入**

> goal `goal-ccf82ca9` · 第 115 轮 · 2026-11-29
> 状态: `[T]`（**等价性**）+ `[T]`（**对条件定理的限定**）· 前置: `CF93`、`FORK2-CLEAN-STATE` §1/§2/§4、`FORK4-R19` §3
> 若本文件推翻了某结论：**限定 `FORK2-CLEAN-STATE` §1 与 `FORK4-R19` §9 的"两输入"表述**

---

## §0 `[T]$ 维度闸门（`CLAUDE.md` §7.7）**

**`[T]$ 时空 `d=4$`、空间 `d_s=3$`、`3L^3$` 空间链 / `3L^3$` 空间 plaquette / 每链一项 / 时空链数 `4L^4$`（不指数化）。结构论证，无数值。**

---

## §1 ★ `[T]$ `(I3f)$` 的等价性**

**`[T]$ 记号：`m_{\rm lattice}(a)$`、`\sigma_{\rm lattice}(a)$` 是格距 `a$` 处的质量与弦张力（格点单位）；`m_{\rm phys}=\lim m_{\rm lattice}/a$`、`\sigma_{\rm phys}=\lim\sigma_{\rm lattice}/a^2$`。**

**`[T]$ 则**

$$\frac{m_{\rm lattice}}{\sqrt{\sigma_{\rm lattice}}}\ =\ \frac{m_{\rm lattice}/a}{\sqrt{\sigma_{\rm lattice}}/a}\ =\ \frac{m_{\rm lattice}/a}{\sqrt{\sigma_{\rm lattice}/a^{2}}}\ \xrightarrow[a\to0]{}\ \frac{m_{\rm phys}}{\sqrt{\sigma_{\rm phys}}}$$

**`[T]$ ⇒ `(I3f)$`（`\to C'\in(0,\infty)$`）**当且仅当**

$$\boxed{\ 0\ \lt\ m_{\rm phys}\ \lt\ \infty\qquad(\textbf{给定 }0\lt\sigma_{\rm phys}\lt\infty)\ }$$

**`[T]$ 而 `m_{\rm phys}\in(0,\infty)$` **就是**谱隙陈述：`\inf\big({\rm spec}H\setminus\{0\}\big)=m_{\rm phys}\gt0$`。**

$$\boxed{\ \textbf{[T] ⇒ }(I3f)\ \textbf{是质量隙的\textbf{改写}（用弦张力归一化），不是独立假设}\ }$$

---

## §2 `[T]$ 项目自己的两条佐证**

**`[T]$ `FORK2-CLEAN-STATE.md` §2 **S9**：「`\inf({\rm spec}H\setminus\{0\})=C'\sqrt{\sigma_{\rm phys}}$` | `[T]$`（**给定 I3f**）」**

**`[T]$ ⇒ 该文件自己把 `(I3f)$` 用作**谱隙的来源**。**

**`[T]$ `FORK4-R19` §3：`(c)$`「一致指数聚类」与 `(e)$`「`m_{\rm lattice}/\sqrt{\sigma_{\rm lattice}}\to C'$`」被列为**等价形式**。**

**`[T]$ ⇒ 两文档都承认 `(I3f)\iff$` 聚类 `\iff$` 谱隙。**

**`[T]$ `AUDIT-machine-perfect.md` 第 96 行（项 (c)）已写：「`\chi\lt\infty$` 是 `\ell^1$` 有界，不是指数衰减。这两件事在反射正性下等价于谱隙 —— 但等价**不是**证明」。**

**`[T]$ ⇒ 项目**已知**"等价不是证明"，但没把它用到 `(I3f)$` 上。**

---

## §3 `[T]$ 对条件定理的限定**

**`[T]$ `FORK2-CLEAN-STATE.md` §1 写：`Clay(SU(2)) \Longleftarrow (I1)\wedge(I3f)$`。**

**`[T]$ 由 §1，展开后是：**

$$\textbf{Clay}\ \Longleftarrow\ \underbrace{(H\text{-UV})}_{\text{UV 控制}}\ \wedge\ \underbrace{\big[m_{\rm phys}\in(0,\infty)\big]}_{\textbf{质量隙本身}}\ \wedge\ \underbrace{\big[\sigma_{\rm phys}\gt0\big]}_{[U]}$$

**`[T]$ ⇒ **这不把质量隙归约掉** —— IR "输入"就是目标本身。**

**`[T]$ 条件定理的**真实内容**是 `S1$`–`S9$` 的**装配**（格点到连续统的过渡、OS 封闭、重构），全部 `[T]$，有价值。**

**`[T]$ 但它不降低 Clay 的**难度**：`(I3f)$` 的真值与质量隙同难。**

**`[T]$ `FORK2-CLEAN-STATE.md` §4 另记：「`\sigma_{\rm phys}\gt0$`（弱耦合面积律）是 `[U]$`」⇒ 连归一化常数都未证。**

---

## §4 `[T]$ 为什么这不构成"循环论证"**

**`[T]$ 形式上**不**循环：`(I3f)$` 是**有限 `a$` 的格点**陈述（`m_{\rm lattice}$` 与 `\sigma_{\rm lattice}$` 都良定义），结论是**连续统**陈述。**

**`[T]$ 二者之间的桥（S9）是 `[T]$`。**

**`[T]$ 但**实质上**是同一个量：`CF93$` 证明 `m/\sqrt\sigma$` 是 RG-不变量 ⇒ 它是**物理**比值 ⇒ 它在 `a\to0$` 的收敛就是物理质量隙。**

**`[T]$ ⇒ 正确的表述是：「Clay 归约到 `(H-UV)$` + 格点质量隙的归一化收敛」，**不是**「Clay 归约到两条独立输入」。**

---

## §5 `[T]$ 这与 `CF93$ 的关系**

**`[T]$ `CF93$：`m/\sqrt\sigma$` 是 RG-不变量 ⇒ `FORK3-R9$` 的单步技巧对它无效。**

**`[T]$ 本轮：因为它是**物理**比值，所以它的收敛性**就是**质量隙 —— 单步技巧无效是"它是物理量"的推论。**

**`[T]$ ⇒ 两者是同一事实的两面。**

---

## §6 `[T]$ 唯一真正的 UV 输入**

**`[T]$ `(H-UV)_1$`：`\sup_a|c_{\rm art}(a)|\lt\infty$`。**

**`[T]$ `c_{\rm art}$` 是 `a^2$` 阶格点伪影的系数 ⇒ 它在连续统**消失** ⇒ 它是**格点 artifact** 的一致界。**

**`[T]$ ⇒ UV 输入关于 artifact（会消失的量）；IR "输入" 关于物理量（不会消失的量）。**

$$\boxed{\ \textbf{[T] ⇒ 这是两侧难度不对称的\textbf{根本}原因：artifact 的一致界可由单步 RG 给出；物理量的值不能}\ }$$

---

## §7 状态

| 件 | 判 |
|---|---|
**`(I3f)\iff m_{\rm phys}\in(0,\infty)$（给定 `\sigma\gt0$`）** | **`[T]`** |
**⇒ IR "输入"是质量隙的改写** | **`[T]`** |
**`\sigma_{\rm phys}\gt0$` 亦 `[U]$** | **`[T]`（据 `FORK2` §4）** |
**装配 S1–S9** | **`[T]`（有价值，但不降难度）** |
**UV / IR 难度不对称的根本原因** | **`[T]`** |
