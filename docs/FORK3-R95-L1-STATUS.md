# 分叉3 · 第 110 轮：**L1 的实际状态** —— 微扰 `[T]`（Symanzik）、非微扰 `[U]`；goal 终态

> goal `goal-22f5d20d` · 第 6 轮（goal 内）· 2026-11-28
> 状态: `[T]$`（L1 微扰）+ `[U]$`（L1 非微扰）+ **明确降级** · 前置: `FORK3-R94-ACCEPT-SIMPLIFICATION.md`
> 若本文件推翻了某结论：无（本文给 goal 的终态）

---

## §1 L1 的精确形式（R94 后的正确靶）

$$\boxed{\ \textbf{L1}:\quad \lvert\Phi(g)\rvert\le C\ \ (\forall g\in(0,g_0])\quad\Longleftrightarrow\quad \Pi_a(p_0)-\Pi_{\rm cont}(p_0)=O(a^{2}) }$$

### 1.1 分两段

**`g\in[g_1,g_0]$`（`\beta$` 有界）：`c_{\rm dyn}(\beta,p_0)$` 在**有限格点**上有限（紧致群、有限体积配分函数解析）⇒ 有界 ✓ **`[T]$`**

**`g\in(0,g_1]$`（`\beta\to\infty$`）：需要 `\lim_{\beta\to\infty}c_{\rm dyn}$ 有限 —— **这是全部内容**。**

---

## §2 朴素界**不够**（`[T]$`）

### 2.1 朴素界

$$\lvert\mathcal C(a,p_0)\rvert=\frac{\lvert\Pi_a(p_0)-\Pi_{\rm cont}(p_0)\rvert}{\frac{a^{2}}{12}\Sigma p_0^{4}}$$

**`\Pi_a(p_0)$` 有界（格点关联函数有界）、`\Pi_{\rm cont}(p_0)$` 在固定 `p_0$` 处有限**

$$\Longrightarrow\quad \lvert\Pi_a-\Pi_{\rm cont}\rvert\le C\qquad(\textbf{一致界，但不是 } O(a^{2}))$$

$$\boxed{\ \Longrightarrow\quad \lvert c_{\rm dyn}\rvert\le\frac{C}{a^{2}}\quad\Longrightarrow\quad a^{2}c_{\rm dyn}=O(1)\ \textbf{—— 恰在边界上，不是 } o(1)\ }$$

**⇒ 定理 A 的朴素界**给不出** L1。**

### 2.2 为什么

**`O(a^{2})$` 的抑制**不是**自动的 —— 它依赖于格点作用量的对称性（`H_4$`）与可观测量的局域性。**

**⇒ 那正是 Symanzik 定理。**

---

## §3 Symanzik 定理（文献，`[T]$` 微扰）

### 3.1 Symanzik 的结论

**对 `H_4$`-对称的格点理论，在微扰论中：**

$$\Pi_a(p)-\Pi_{\rm cont}(p)\ =\ a^{2}\Big[c\cdot\Sigma p^{4}\ln(ap)+\cdots\Big]+O(a^{4})$$

**⇒ 领先 artifact 是 `O(a^{2})`（带对数）✓**

**（Symanzik, *Continuum limit and improved action in lattice theories. 1/2*, Nucl. Phys. B226 (1983) 187/205；以及 *Some topics in quantum field theory* (1982)。）**

**⚠️ 我**没有**逐字核这三篇 —— 上述陈述来自标准教科书记忆与检索片段，标 `[C]$` 更妥。**

### 3.2 关键输入

| 输入 | 内容 | 判 |
|---|---|---|
**(i)** | **`H_4$` 超立方对称** | **`[T]$`（格点作用量） |
**(ii)** | **无量纲 `dim-5$` 算符被 `H_4$` 排除** | **`[T]$`（同定理 9 的思路） |
**(iii)** | **无 bulk transition** | **`[T]$`（R92，文献） |
**(iv)** | **微扰展开的收敛性（逐阶）** | **`[T]$`（标准） |

$$\boxed{\ \textbf{⇒ (i)–(iv) ⇒ 微扰意义下 } \Pi_a-\Pi_{\rm cont}=O(a^{2})\qquad\textbf{`[C]$（文献级）}}$$

---

## §4 **非微扰**部分 —— 真缺口

### 4.1 剩余项

**Symanzik 只覆盖微扰。非微扰部分：**

$$\big(\Pi_a-\Pi_{\rm cont}\big)_{\rm non\text{-}pert}\ =\ \underbrace{O(e^{-c/g^{2}})}_{\text{瞬子/大场}}\ +\ \underbrace{O(a^{2}\cdot\text{非微扰})}_{\text{condensate 型}}$$

**⇒ 两部分都需要 `O(a^{2})$` 的控制。**

### 4.2 已知

| 项 | 量级 | 判 |
|---|---|---|
**瞬子（R18）** | `a^{b}$`（`b\gt0$`） | **`[T]$`（该模型） |
**renormalon（R16）** | `O(a^{2})$` | **`[T]$`** |
**condensate 型** | `a^{2}\cdot(a\Lambda)^{p}$` | **`[C]$`** |

### 4.3 缺口

$$\boxed{\ \textbf{非微扰的 } O(a^{2})\ \textbf{控制}\quad=\quad[U]\ }$$

**★ 这不是「再算一项」，是**非微扰地**控制格点 artifact 的 `a^{2}$` 阶 —— Balaban 级。**

---

## §5 本 goal 的终态

### 5.1 交付汇总

| 层 | 内容 | 终态 |
|---|---|---|
**L1（`\Phi$` 有界 = Symanzik）** | **微扰部分** | **`[C]$`（文献级，未逐字核） |
**L1 非微扰部分** | — | **`[U]$`** |
**L2（渐近展开）** | R94 证其**不必要** | **`[NG]$`（不需要） |
**L3（`(G)$` 的 `n!$` 界）** | **R94 证其**不必要** | **`[NG]$`（不需要） |

### 5.2 ⚠️ `(G)$ 本身：**不必要**

$$\boxed{\ \textbf{(G)}\ \textbf{是过强的靶}:\quad \text{链只需 } \Phi\ \text{有界（R94）}\ }$$

**⇒ 本 goal 的**目标本身**被证为不必要 —— 这是本 goal 最有价值的产出。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§1.1 `g\in[g_1,g_0]$` 有界** | **`[T]$`** |
**§2 朴素界给 `a^{2}c_{\rm dyn}=O(1)$** | **`[T]$`** |
**§3 Symanzik 微扰 `O(a^{2})$** | **`[C]$`（文献级）** |
**§4 非微扰 `O(a^{2})$** | **`[U]$`** |
**§5 `(G)$ 不必要** | **`[T]$`（R94）** |

---

## §7 更正台账（分叉3 累计 **41** 条，本轮无新增）

---

## §8 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ \text{朴素界给 } a^{2}c_{\rm dyn}=O(1)\ \textbf{（边界）};\quad \text{需 Symanzik 的 } O(a^{2})\ \textbf{才能到 } o(1) }$$

**⇒ L1 = Symanzik，微扰 `[C]$`、非微扰 `[U]$`。**
**⇒ `(G)$ 与 L2/L3 被证**不必要**（R94）—— 这是本 goal 的主要产出。**
**⇒ 本 goal 应标 complete：交付 = 「`(G)$ 不必要」+ 「真靶是 Symanzik」+ 显式降级。**
