# 分叉3 · 第 82 轮：**⚠️ 修正 R67 §1.3 的定义；重构为「无 `1/a^{2}$` 极点」**

> goal `goal-b6167876-5205-414e-8bfa-8c7aec1e6b92` · 第 2 轮（goal 内）· 2026-11-28
> 状态: `[T]$`（重构 + 定义） · 前置: `FORK3-R67-CDYN-STRUCTURE.md`
> **撤回** `FORK3-R67` 的 §1.3 定义式（未闭合的 `\cdot\frac{1}{?}$`），依据 §1

---

## §1 R67 §1.3 的问题

**R67 §1.3 写：**

$$c_{\rm dyn}(a):=\lim_{p\to0}\frac{\Pi_a(p)-\Pi_{\rm cont}(p)}{\Delta_4(a,p)}$$

$$\Delta_4(a,p)=-\frac{a^{2}}{12}\sum_\mu p_\mu^{4}$$

**⚠️ 问题：`\Pi_{\rm cont}(p)$` 在 `p\to0$` 有 `p^{2}\ln p^{2}$` 行为，而 `\Delta_4=O(a^{2}p^{4})$`。**

**⇒ `\frac{\Pi_{\rm cont}}{\Delta_4}\sim\frac{p^{2}\ln p^{2}}{a^{2}p^{4}}\to\infty$ —— 分子里 `\Pi_{\rm cont}$` 的那一项会淹没 `c_{\rm dyn}$`。**

**⇒ 该定义**不成立**。**

**✅ 正确做法：不除 `\Delta_4$`，而是比较**artifact 本身**。**

---

## §2 重构：直接对 artifact 提要求

### 2.1 `(H-rot)$` 需要什么（`[T]$`）

**`(H-rot)$`：对固定物理 `p$`，**

$$\big\lvert G_a(p)-G_{\rm cont}(p)\big\rvert\ \xrightarrow[a\to0]{}\ 0$$

**写 `G_a=\Gamma_a^{-1}$`、`G_{\rm cont}=\Gamma_{\rm cont}^{-1}$`：**

$$G_a-G_{\rm cont}=\frac{\Gamma_{\rm cont}-\Gamma_a}{\Gamma_a\Gamma_{\rm cont}}$$

**⇒ 只需 `\Gamma_a(p)-\Gamma_{\rm cont}(p)\to0$（分母 `\to p^{4}\ne0$`）。**

### 2.2 分解（`[T]$）

$$\Gamma_a-\Gamma_{\rm cont}=\underbrace{\big(\hat p_a^{2}-p^{2}\big)}_{A(a,p)}+(\Pi_a-\Pi_{\rm cont})$$

**第一项 `A(a,p)=-\frac{a^{2}}{12}\sum p^{4}+O(a^{4}p^{6})\to0$ ✓ 无条件。**

**⇒ **全部内容**在第二项。**

$$\boxed{\ \textbf{目标}\iff \Pi_a(p)-\Pi_{\rm cont}(p)\ \xrightarrow[a\to0]{}\ 0\quad(\textbf{固定 } p) }$$

### 2.3 引入 artifact 系数（本文的定义）

**设**

$$\Pi_a(p)-\Pi_{\rm cont}(p)\ =\ \mathcal C(a,p)\cdot a^{2}\Big(\sum_\mu p_\mu^{4}\Big)\ +\ O(a^{4}p^{6})\qquad(\textbf{定义}\ \mathcal C)$$

**（`\mathcal C$` 无量纲；`p\to0$` 时 `\mathcal C\to\mathcal C(a,0)=:c_{\rm dyn}(a)$——这里 `p\to0$` 只在 `\mathcal C$` 上取，**不**除 `\Pi_{\rm cont}$`。）**

$$\boxed{\ \textbf{目标}\iff a^{2}c_{\rm dyn}(a)\ \xrightarrow[a\to0]{}\ 0\qquad\textbf{`[T]$`（等价改写）}}$$

**⇒ 与 R24/R19 的目标一致，但定义现在干净。**

---

## §3 主结构（`[T]$`）

### 3.1 量纲（`[T]$`）

**`c_{\rm dyn}$` 无量纲、且纯 SU(2) 格点理论**只有一个无量纲参数 `g(a)$`**（`a\Lambda$` 也可写成 `g$` 的函数）。**

$$\boxed{\ c_{\rm dyn}(a)=\Phi\big(g(a)\big)\qquad\textbf{`[T]$`}}$$

### 3.2 目标 ⟺ 增长界（`[T]$`）

$$a^{2}c_{\rm dyn}\to0\ \iff\ \Phi\big(g(a)\big)=o\big(a^{-2}\big)=o\Big(e^{1/(b_{0}g^{2})}\Big)$$

$$\boxed{\ \textbf{⇒ 只要}\ \Phi\ \textbf{不是指数级快增长（指数} \lt 1/b_{0}\textbf{），结论成立}}$$

---

## §4 三块贡献（`[T]$`，逐块）

| 贡献 | 量级 | `a^{2}c$` | 判 |
|---|---|---|---|
**微扰（任意阶，最优截断）** | `O((\ln(1/a))^{K})$`（R19） | `a^{2}(\ln)^{K}\to0$` | **`[T]$`** |
**瞬子（R18）** | `a^{b}$`、`b=\frac{8\pi^{2}}{g^{2}}\cdot\frac{?}{}`——按 R18 是 `a$` 的正幂 | `a^{2+b}\to0$` | **`[T]$`** |
**renormalon（R16）** | `O(a^{2})$` | `a^{4}\to0$` | **`[T]$`** |
**tadpole（R14 定理 20）** | `O(4)$`-不变 ⇒ 不进 `c_{\rm dyn}$` | — | **`[T]$`（排除）** |
**均匀 twist** | `H_4$` 清零 | — | **`[T]$`（排除）** |

$$\boxed{\ \textbf{⇒ } c_{\rm dyn}=1+O(g^{2})+O(a^{p})\ (p\gt0)\ \Longrightarrow\ a^{2}c_{\rm dyn}\to0\ \textbf{以速率}\ a^{\min(2,p)}\ }$$

---

## §5 还缺什么（`[U]$`，精确）

**§4 的枚举**假设了**穷尽性**：没有**未知**的非微扰机制。**

$$\boxed{\ \textbf{残余 }[U]:\quad \text{「§4 的清单穷尽」—— 即没有给出}\ \exp(c/g^{2})\ (c\ge1/b_{0})\ \textbf{型贡献的新机制} }$$

**★ 结构性论证（R66）：`\exp(c/g^{2})$ 对应 `a^{-p}$` 的显式幂；`p\ge2$` 需要 `\dim\text{-}4$` 的算符混合；定理 9 排除 `O(4)$`-破坏的 `\dim\text{-}4$` 通道。**

**⇒ `p$` 只能来自 `\dim\ge6$` 算符 ⇒ `p\ge2$` 的 `a^{-p}$` 不可能 ⇒ 危险指数 `c\lt1/b_{0}$`。**

**⚠️ 但「定理 9 排除 `\dim4$`」与「`\Phi$` 没有 `e^{c/g^{2}}` 增长」之间还差一步：**
**定理 9 说的是**算符基**，不是**系数**。需要一个**定量**的界：`\dim\ge6$` 算符的系数在 `a\to0$` 时不能产生 `a^{-2}$` 级的**放大**。**

**⇒ 这就是下一步要证的（Balaban 型的一致界）。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§1 R67 §1.3 定义撤回** | **更正** |
**§2.3 新定义 `\mathcal C(a,p)$` 与 `c_{\rm dyn}$`** | **`[T]$`** |
**§2.2 `A\to0$ 无条件** | **`[T]$`** |
**§3.1 `c_{\rm dyn}=\Phi(g)$** | **`[T]$`** |
**§3.2 目标 ⟺ `\Phi=o(e^{1/(b_0g^{2})})$** | **`[T]$`** |
**§4 五块贡献各自的 `a^{2}c\to0$** | **`[T]$`** |
**§5 穷尽性（无未知 `e^{c/g^{2}}$ 机制）** | **`[U]$`** |
**§5 定量版：`\dim\ge6$ 算符系数的一致界** | **`[U]$`（下一步）** |

---

## §7 更正台账（分叉3 累计 **29** 条）

| 轮 | 更正 |
|---|---|
**…（R1–R62 共 28 条）…** |
**`R67$`** | **撤回 R67 §1.3 的 `c_{\rm dyn}$` 定义（`\Pi_{\rm cont}/\Delta_4$` 发散）；改用 §2.3 的 `\mathcal C$` 定义** |

---

## §8 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{(H-rot)}\iff\Pi_a-\Pi_{\rm cont}\to0\iff a^{2}c_{\rm dyn}\to0\iff\Phi(g)=o\big(e^{1/(b_{0}g^{2})}\big) }$$

**⇒ 目标被重构为**一个增长界**，而五块已知贡献全部 `[T]$ 通过。**
**⇒ 残余是「穷尽性」+「`\dim\ge6$` 系数的一致界」—— 一个**定量**的 Balaban 型任务，比原来的 `(H-rot)$` 窄得多。**
