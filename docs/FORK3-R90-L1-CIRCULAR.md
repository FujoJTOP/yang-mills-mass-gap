# 分叉3 · 第 105 轮：**L1 开工** —— 固定 `p_0$` **不解决**问题（定义是循环的）

> goal `goal-22f5d20d` · 第 1 轮（goal 内）· 2026-11-28
> 状态: `[T]$`（诊断） · 前置: `FORK3-R89-CORRECT-R88-CA0.md`
> 若本文件推翻了某结论：无（本文诊断 goal 的 L1）

---

## §1 先试 L1：`\Phi$` 在 `g\in(0,g_0]$` 上有界？

### 1.1 按 R89 改正后的定义

$$\mathcal C(a,p)\ :=\ \frac{\Pi_a(p)-\Pi_{\rm cont}(p)}{-\frac{a^{2}}{12}\Sigma p^{4}},\qquad c_{\rm dyn}(a):=\mathcal C(a,p_0)\quad(p_0\ \textbf{固定})$$

**L1 要证：`\lvert\Phi(g)\rvert=\lvert c_{\rm dyn}(a)\rvert\le C$`（`a\le a_0$`）。**

### 1.2 ⚠️ 发现：这个定义**循环**

**`\mathcal C$` 的分子 `\Pi_a-\Pi_{\rm cont}$ 被**假定**为 `O(a^{2})$`（否则 `\mathcal C$` 不有限）。**

$$\boxed{\ c_{\rm dyn}\ \textbf{有限}\quad\Longleftrightarrow\quad \Pi_a-\Pi_{\rm cont}=O(a^{2})\quad\Longleftrightarrow\quad \textbf{artifact 是 } a^{2}\ \textbf{阶} }$$

**⇒ `c_{\rm dyn}$` 有限 ⟺ `(H-rot)$` 所需的**同一件事**（在 fixed `p_0$` 下）。**

$$\boxed{\ \textbf{⇒ 固定 } p_0\ \textbf{只是把问题搬了个位置，没解决} }$$

**⚠️ R89 §2 我以为「固定 `p_0$` ⇒ `\mathcal C$` 有限」，那是**错的** —— 有限性正是要证的东西。**

---

## §2 问题的真正形状

### 2.1 `(H-rot)$` 的内容

$$\big\lvert S^{(a)}(f)-S^{(a)}(f\circ R)\big\rvert\ \xrightarrow[a\to0]{}\ 0$$

**定理 A 给 `\lvert S^{(a)}\rvert\le2^{m}\prod\|f_i\|$`（**一致有界**）。但**有界不等于破缺消失**。**

### 2.2 破缺的两个来源

| 来源 | `a\to0$` 行为 | 判 |
|---|---|---|
**运动学**（`\hat p^{2}-p^{2}=-\frac{a^{2}}{12}\Sigma p^{4}+\cdots$） | `O(a^{2})\to0$` | **`[T]$`（恒等式） |
**动力学**（`c_{\rm dyn}$`） | **未知** | **`[U]$`** |

**⇒ 全部内容在动力学部分。**

### 2.3 自由情形为什么平凡

**自由场：`\Pi=0$` ⇒ 无动力学破缺 ⇒ `(H-rot)$` 由运动学部分直接给出（`O(a^{2})$`）✓（R8 定理 14）**

**⇒ 交互情形的**全部**困难是：`\Pi_a-\Pi_{\rm cont}$ 是否真的 `O(a^{2})$`（在 fixed `p_0$` 下）。**

---

## §3 这等价于什么

$$\boxed{\ \textbf{要证}:\quad\Pi_a(p_0)-\Pi_{\rm cont}(p_0)=O(a^{2})\qquad(p_0\ \textbf{固定物理动量}) }$$

**★ 这是一条**关于格点自能与连续自能之差**的陈述。**

**★★ 在 fixed `p_0$` 下，`\Pi_a(p_0)\to\Pi_{\rm cont}(p_0)$`（格点收敛到连续），所以差**确实**趋于 0。**

**⚠️ 但「`\to0$`」不等于「`O(a^{2})$`」！差可能是 `O(a^{2}\ln a)$` 或 `O(a)$`。**

**⇒ 需要的是**速率**，不是极限。**

### 3.1 可能的速率

| 假设 | 后果 |
|---|---|
**`\Pi_a-\Pi_{\rm cont}=O(a^{2})$** | `c_{\rm dyn}=O(1)$` ⇒ `a^{2}c_{\rm dyn}=O(a^{2})\to0$` ✓ |
**`=O(a^{2}\ln a)$** | `\mathcal C=O(\ln a)$` ⇒ `a^{2}c_{\rm dyn}=O(a^{2}\ln a)\to0$` ✓ **仍够** |
**`=O(a)$`** | `\mathcal C=O(a^{-1})$` ⇒ `a^{2}c_{\rm dyn}=O(a)\to0$` ✓ **仍够** |
**`=O(a^{2-\varepsilon})$** | `\mathcal C=O(a^{-\varepsilon})$` ⇒ `a^{2}c_{\rm dyn}=O(a^{2-\varepsilon})\to0$` ✓ **仍够！** |

$$\boxed{\ \textbf{⇒ 只要 } \mathcal C=O(a^{-\varepsilon})\ (\varepsilon\lt2)\ \textbf{就够；} \mathcal C\ \textbf{有限不是必需的} }$$

**★ 这是**好消息**：`(H-rot)$` 只需要 `\mathcal C$` 增长慢于 `a^{-2}$`，不需要有界。**

**⇒ 这正是 R12 的原始形式 `c_{\rm art}=O(a^{-2+\varepsilon})$` ✓**

---

## §4 所以 L1 应该改成

$$\boxed{\ \textbf{L1'}\ (\textbf{修正后}):\quad c_{\rm dyn}(a,p_0)\ =\ O\big(a^{-\varepsilon}\big)\quad(\exists\varepsilon\in(0,2)) }$$

**⚠️ 这比「有界」弱，但**仍**需要真论证。**

**★ 且它**不再循环**：不需要 `\mathcal C$` 有限，只要它增长慢于 `a^{-2}$`。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1.2 「固定 `p_0$` 使 `\mathcal C$` 有限」** | **✗ 撤回（循环）** |
**§2.1 定理 A 给一致有界但不给破缺消失** | **`[T]$`** |
**§2.2 运动学部分 `O(a^{2})$** | **`[T]$`** |
**§3 「`\mathcal C=O(a^{-\varepsilon})$ 就够」** | **`[T]$`** |
**§4 L1' 的正确形式** | **`[T]$`（目标重述）** |
**§4 证 L1'** | **`[U]$`** |

---

## §6 更正台账（分叉3 累计 **39** 条）

| 轮 | 更正 |
|---|---|
**…（R1–R88 共 38 条）…** |
**`R89$`** | **撤回 R89 §2 的「固定 `p_0$` ⇒ `\mathcal C$` 有限」：那正是要证的东西（循环）；正确的目标是 `\mathcal C=O(a^{-\varepsilon})$`（`\varepsilon\lt2`），比有界弱** |

---

## §7 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{要证的不是「}c_{\rm dyn}\ \textbf{有界」，而是 }\ c_{\rm dyn}=O(a^{-\varepsilon})\ (\varepsilon\lt2)\ }$$

**⇒ 这把目标**放松**了（从有界到慢增长），且**消掉了循环**。**
**⇒ 下一步：找 `\Pi_a-\Pi_{\rm cont}$` 的速率界。**
