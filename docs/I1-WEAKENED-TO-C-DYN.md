> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 126 轮 · 2026-11-28
> 状态: `[T]`（归约 + 计数） · 前置: `docs/FORK3-DELIVERABLE-UV-COMPACTNESS.md` §B.1、`FORK3-R45`、`FORK3-R65-BOUNDARY.md`、本分叉 `S1-FREE-THEORY-EXACT-BOUNDS.md`
> 若本文件推翻了某结论：**精确化** `INDEX-CANONICAL.md` §1 的 `(H-UV)` 陈述（`sup_a|c_art| < ∞` → `a²c_dyn → 0`），依据 §2

---

# `(I1)$` 可**削弱**到 `a^{2}c_{\rm dyn}\to0$`；且分叉 3 的 `[U]$` 从 3 条降到 **1 条**

> 分叉 3 收尾通报给了四条。本轮核验其中**直接影响链**的两条，并给出本分叉的独立复核。

---

## §1 分叉 3 的分解（`[T]$`，本分叉复核）

$$c_{\rm art}\ =\ \underbrace{c_{\rm kin}}_{\textbf{运动学}}\ \cdot\ \underbrace{c_{\rm dyn}}_{\textbf{动力学}}$$

| 因子 | 内容 | 本分叉的依据 |
|---|---|---|
**`c_{\rm kin}$**` | **`=F(ap)$`，纯运动学** | **本分叉第 125 轮：`F\in[0.7230870555,\ 1]$`、`a`-无关、**精确 `[T]$`**** |
**`c_{\rm dyn}$**` | **`1+O(g^{2})$`，动力学** | **分叉 3 R12/R19/R24** |

---

## §2 ★ 推论一：`\sup_a|c_{\rm art}|<\infty\iff\sup_a|c_{\rm dyn}|<\infty$`（`[T]$`）

**由本分叉第 125 轮：`\sup_{q}|F(q)|=1$`。**

$$\sup_{a,p}\big|c_{\rm art}\big|\ =\ \sup_{a}\big|c_{\rm dyn}(a)\big|\cdot\underbrace{\sup_{q}|F(q)|}_{=1}\ =\ \sup_{a}\big|c_{\rm dyn}(a)\big|$$

$$\boxed{\ \textbf{⇒ index §1 的「}\sup_a|c_{\rm art}|<\infty\textbf{」}\equiv\textbf{「}\sup_a|c_{\rm dyn}|<\infty\textbf{」}\ }$$

**⇒ 那一项**不含**运动学内容（已被第 125 轮完全剥离），全部内容在 `c_{\rm dyn}$`。**

---

## §3 ★★ 推论二：分叉 3 的条件**严格更弱**（`[T]$`）

**分叉 3（R12+R19+R24）给的充要条件是**

$$\boxed{\ a^{2}c_{\rm dyn}(a)\ \longrightarrow\ 0\qquad\Big(\Longleftrightarrow\ c_{\rm dyn}=O(a^{-2+\varepsilon})\Big)\ }$$

### 3.1 严格蕴含

$$\sup_a|c_{\rm dyn}|\lt\infty\ \Longrightarrow\ c_{\rm dyn}=O(1)\ \Longrightarrow\ a^{2}c_{\rm dyn}=O(a^{2})\to0$$

### 3.2 逆**不**成立（显式反例）

$$\boxed{\ c_{\rm dyn}(a):=a^{-1}\ \Longrightarrow\ a^{2}c_{\rm dyn}=a\to0\quad\textbf{但}\quad \sup_a|c_{\rm dyn}|=+\infty\ }$$

| `c_{\rm dyn}$` | `a^{2}c_{\rm dyn}$` | `\sup_a|c_{\rm dyn}|$` |
|---|---|---|
`a^{0}$` | `a^{2}\to0$` | `1$` |
`a^{-1/2}$` | `a^{3/2}\to0$` | `+\infty$` |
`a^{-1}$` | `a\to0$` | `+\infty$` |
`a^{-2}$` | `1\not\to0$` | `+\infty$` |

$$\boxed{\ \textbf{⇒ 「}a^{2}c_{\rm dyn}\to0\textbf{」严格弱于「}\sup|c_{\rm art}|\lt\infty\textbf{」; 索引的写法是}\textbf{安全但过强}\textbf{的充分版}\ }$$

---

## §4 ★ 推论三：分叉 3 的 `[U]$` 从 3 条降到 **1 条**（`[T]$`）

**分叉 3 原列三条 `[U]$`：**

| # | 内容 |
|---|---|
**7.1** | **`(H-rot)$` 的非微扰部分（`=a^{2}c_{\rm dyn}\to0$`）** |
**7.2** | **非平凡性** |
**7.3** | **谱不塌缩（`a\Delta_a\to0$`）** |

**分叉 3 R65 给出：**

$$\textbf{(C2)}:\ \Delta_a\to m\gt0\ \Longrightarrow\ a\Delta_a=am+o(a)\to0\qquad(\Rightarrow\ 7.3)$$

$$\textbf{(C2)}\ \Longrightarrow\ S\ne S^{\rm free}\qquad(\Rightarrow\ 7.2,\ \textbf{自由理论谱无隙})$$

**本分叉复核：**

- **7.3：`\Delta_a\to m\gt0$ ⇒ `a\Delta_a=am+o(a)\to0$ ✓（初等）**
- **7.2：自由理论（无质量）谱无隙 ⇒ 有隙的理论 `\ne$` 自由理论 ✓**

$$\boxed{\ \textbf{⇒ 分叉 3 的剩余 }[U]\ \textbf{只有一条}:\quad a^{2}c_{\rm dyn}(a)=O(a^{\varepsilon})\ \textbf{（Balaban 型全阶一致性）}\ }$$

**⚠️ 重要澄清（分叉 3 的 §三 末句）：`a\Delta_a=O(1)$` 是**上界**、不是下界；下界 `\Delta_a\to m$` 是 `(C2)$。**

**⇒ 7.3 作为**上界**由 `(C2)` 蕴含（而非作为隙的证明）。**

---

## §5 本分叉已有的**充分条件**（接第 92 轮）

$$\boxed{\ c_{\rm dyn}=\sum c_ng^{2n},\quad |c_n|\le CA^{n}(n!)^{s}\ \textbf{（Gevrey-}s\textbf{，任意有限 }s\textbf{）}\ \Longrightarrow\ a^{2}c_{\rm dyn}\to0\ }$$

**理由（第 92 轮）：最优截断余项 `R\sim\exp(-cL^{1/s})$`、`L=\ln(1/a)$`，故**

$$a^{2}c_{\rm dyn}=C_0a^{2}+a^{2}\cdot O\big(e^{-cL^{1/s}}\big)\ \longrightarrow\ 0$$

**⇒ 分叉 3 的唯一 `[U]$` 可**再降一级**为**

$$\boxed{\ \textbf{「}c_ng^{2n}\ \textbf{级数是某有限 Gevrey 阶}\textbf{」}\ }$$

**⚠️ 但这一条仍**无严格界**（第 98 轮检索：`0` 命中严格定理）；本轮只把它**精确命名**。**

---

## §6 状态

| 件 | 判 |
|---|---|
**`c_art=c_{\rm kin}c_{\rm dyn}$、`c_{\rm kin}=F(ap)\in[0.7231,1]$**` | **`[T]`（本分叉第 125 轮）** |
**`\sup|c_{\rm art}|\iff\sup|c_{\rm dyn}|$**` | **`[T]`（本轮）** |
**`a^{2}c_{\rm dyn}\to0$` 严格弱于 `\sup|c_{\rm art}|\lt\infty$**` | **`[T]`（反例 `c_{\rm dyn}=a^{-1}$）** |
**7.2 / 7.3 由 `(C2)` 蕴含** | **`[T]`（分叉 3 R65；本分叉复核）** |
**分叉 3 剩余 `[U]$` = 1 条** | **`[T]`（计数）** |
**有限 Gevrey 阶 ⇒ `a^{2}c_{\rm dyn}\to0$`** | **`[T]`（本分叉第 92 轮）** |
**「某有限 Gevrey 阶」本身** | **`[U]`（无严格界；第 98 轮检索 `0` 命中）** |

---

## §7 一句话

$$\boxed{\ \textbf{(I1)}\ \Longleftarrow\ \big[\text{某有限 Gevrey 阶}\big]\ \Longrightarrow\ \big[a^{2}c_{\rm dyn}\to0\big];\ \textbf{分叉 3 的 }[U]\ \textbf{只剩这一条}\ }$$
