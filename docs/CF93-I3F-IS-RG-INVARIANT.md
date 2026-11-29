# 构造性场论 · CF93：**`(I3f)$` 是 RG-不变量** —— `FORK3-R9$` 的有限步技巧**不适用**于 IR 侧

> goal `goal-ccf82ca9` · 第 114 轮 · 2026-11-29
> 状态: `[T]`（**结构事实**）· 前置: `FORK3-R9`（`(H-1)$` 有限步）、`FORK4-R19`（`(I3f)$` 六等价形式）、`FORK3-CONSOLIDATED-STATE`
> 若本文件推翻了某结论：无（解释 `FORK3-R9` 为何不能照搬到 `(I3f)$`）

---

## §0 `[T]$ 维度闸门（`CLAUDE.md` §7.7）**

**`[T]$ 时空 `d=4$`、空间 `d_s=3$`；空间链数 `3L^3$`；空间 plaquette `3L^3$`；每链一项；时空链数 `4L^4$`（不指数化）。**

**`[T]$ 本文件是结构论证，不涉及数值计算 ⇒ 闸门仅作声明。**

---

## §1 `[T]$ 三线终态的交叉核对**

**`[T]$ `FORK2-CLEAN-STATE.md` §1：`Clay(SU(2)) ⟸ (I1)\wedge(I3f)$`，两输入皆 `[U]$`。**

**`[T]$ `FORK3-CONSOLIDATED-STATE.md` §COMPLETE：`(C1)_{\rm UV} = \underbrace{\text{C.1}+\text{C.2}+\text{C.3 的 UV 部分}}_{[T]} + \underbrace{[\Delta_a\to m\gt0]}_{(C2),\ \text{GAP-2}}$`。**

$$\boxed{\ \textbf{[T] ⇒ UV 侧的 C-1 只剩 }[\Delta_a\to m\gt0]\ =\ (I3f)\ \textbf{一条};\quad \textbf{整条链只有 }\textbf{一个}\textbf{真缺口}\ }$$

**`[T]$ ⇒ `(H-UV)$` 的残余只影响 `(H\text{-UV})_1$`（`c_{\rm art}$` 的一致界），而 C-1 的紧性/OS0/OS2/OS3 全部 `[T]$`。**

---

## §2 ★ `[T]$ `(I3f)$` 是 RG-不变量**

**`[T]$ 一次 RG 步（分块因子 `b$`）：格距 `a\mapsto a'=ba$`。**

**`[T]$ 质量在**新**格点单位：`m'\cdot a' = m\cdot a$` ⇒ `m'=m/b$`。**

**`[T]$ 弦张力（`\text{energy}/\text{length}$`）：`\sigma'\cdot a'^2=\sigma\cdot a^2$` ⇒ `\sigma'=\sigma/b^2$`。**

**`[T]$ ⇒**

$$\frac{m'}{\sqrt{\sigma'}}\ =\ \frac{m/b}{\sqrt{\sigma}/b}\ =\ \frac{m}{\sqrt{\sigma}}\qquad\textbf{对一切 }b$$

$$\boxed{\ \textbf{[T] ⇒ }m_{\rm lattice}/\sqrt{\sigma_{\rm lattice}}\ \textbf{在 RG 下严格不变}\ }$$

---

## §3 `[T]$ 这解释了两侧的**难度不对称**

**`[T]$ `FORK3-R9$ 的关键技巧：`c_{\rm art}$` 是**无量纲 RG-不变量** ⇒ 它的**一步**值就等于任意步的值 ⇒ 整套 Balaban 压成**一条单步不等式**。**

**`[T]$ 而 `m/\sqrt\sigma$` **也是** RG-不变量。**

**`[T]$ ⇒ `FORK3-R9$ 的技巧**不能**给出任何信息：单步不变 ⇒ 一步「验证」等于同义反复。**

$$\boxed{\ \textbf{[T] ⇒ UV 侧可压成单步、IR 侧\textbf{不可以};\quad 这是两侧难度不对称的\textbf{结构性原因}\ }$$

---

## §4 `[T]$ `(I3f)$` 的等价刻画（用 RG 语言重述）**

**`[T]$ 因 `m/\sqrt\sigma$` 不变，`(I3f)$` 等价于：**

> **在 RG 流的不动点邻域，`m_{\rm lattice}/\sqrt{\sigma_{\rm lattice}}$ 的**极限值**属于 `(0,\infty)$`。**

**`[T]$ 而高斯不动点（自由场）给 `m=0$` ⇒ 若流趋向高斯，`(I3f)$` 失败。**

**`[T]$ ⇒ `(I3f)$` 要求：RG 流**离开**高斯不动点，且离开的速率使 `m/\sqrt\sigma$` 有限非零。**

**`[T]$ 渐近自由 + `m\sim\Lambda$` 的物理图像正是这个（`\Lambda$` 是 RG-不变量、量纲湮灭）。**

**`[U]$ 严格化 —— 正是 Balaban 的 IR 部分。**

---

## §5 `[T]$ 一个可检验的推论**

**`[T]$ 若 `(I3f)$` 成立，则 `m_{\rm lattice}/\sqrt{\sigma_{\rm lattice}}$` 对一切 `\beta$` 都有界（不只在 `\beta\to\infty$`）。**

**`[T]$ 反之，若某 `\beta_0$` 使该比值为零或发散，则 `(I3f)$` 失败。**

**`[T]$ ⇒ 这是一个**有限 `\beta$` 的可否证条件**（原则上可用蒙卡检验）。**

**`[C]$ 文献值（未逐字核）：`SU(2)$` 的 `m_{0^{++}}/\sqrt\sigma\approx3.5$`（`FORK4-R94` §1.2 引用）。**

**`[U]$ 本项目无 `SU(2)$` 蒙卡。**

---

## §6 `[T]$ 对"继续研究"的具体含义**

**`[T]$ 三条独立路线（`FORK4-R19` §9、`FORK4-R87`、`FORK4-R94`）一致：`(I3f)$` 只能由 RG 型多尺度界给出。**

**`[T]$ 本轮补充：**为什么** UV 侧有捷径（`c_{\rm art}$` 的不变性 + 单步）而 IR 侧没有（`m/\sqrt\sigma$` 的不变性 ⇒ 单步无信息）。**

**`[T]$ ⇒ 缩短 IR 侧必须做**真**多尺度（`N\sim\ln(1/a)$` 步的累积），不是找更好的单步不等式。**

---

## §7 状态

| 件 | 判 |
|---|---|
**UV 侧 C-1 只剩 `[\Delta_a\to m\gt0]$** | **`[T]`** |
**`m/\sqrt\sigma$` 是 RG-不变量** | **`[T]`** |
**⇒ `FORK3-R9$ 的单步技巧对 IR 无效** | **`[T]`** |
**⇒ 两侧难度不对称的结构性原因** | **`[T]`** |
**`(I3f)$` 的 RG 形式** | **`[T]`（重述）** |
**有限 `\beta$` 的可否证条件** | **`[T]`（原则）、`[U]`（无 `SU(2)$` 蒙卡）** |
