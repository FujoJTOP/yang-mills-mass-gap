# 分叉3 · 第 109 轮：**接受简化** —— 链只需 `\Phi$` 在 `g=0$` **有界**；且它 = Symanzik

> goal `goal-22f5d20d` · 第 5 轮（goal 内）· 2026-11-28
> 状态: `[T]$`（接受 + 等价识别） · 前置: `FORK3-R93-L2-NOT-FREE.md`、分叉2 的 `docs/CHAIN-NEEDS-ONLY-BOUNDEDNESS.md`（commit `43f8dd1`）
> 若本文件推翻了某结论：无（本文确认 `(G)$` 是不必要的强要求）

---

## §1 分叉2 的简化（我核过，成立）

### 1.1 他的论证

$$c_{\rm dyn}(a)=\Phi\big(g(a)\big)=c_0+g^{2}c_1+O(g^{4})\ \xrightarrow[a\to0]{}\ c_0$$

$$\boxed{\ a^{2}c_{\rm dyn}=a^{2}\big(c_0+O(g^{2})\big)=O(a^{2})\ \to\ 0\ }$$

**⇒ 只需 `\Phi$` 在 `g=0$` 处**有界**（充分：连续且 `\Phi(0)=c_0$`）。**

### 1.2 为什么这比 `(G)$` 弱一个量级

| 条件 | 强度 |
|---|---|
**`\Phi$` 在 `g=0$` 有界** | **最弱** |
**`\Phi$` 在 `g=0$` 连续（WCU）** | 稍强 |
**`\Phi∈C^\infty$`（L2，渐近展开）** | 强 |
**`\lvert c_n\rvert\le K^{n}n!$`（`(G)$）** | **最强** |

$$\boxed{\ \textbf{⇒ }(G)\ \textbf{与 L2/L3 都是不必要的强要求}\ }$$

**★ 我 R70 从 `(G)$` 推出 `\lvert\Phi\rvert\le2.9269$` —— 那**正是有界性**，只是绕了一大圈。**

---

## §2 但简化后剩下的东西，和 Symanzik 是**同一件事**

### 2.1 有界性的等价形式

**`\Phi(g)=c_{\rm dyn}(\beta(g))$`、`\beta=4/g^{2}$`；`g\to0\iff\beta\to\infty$`：**

$$\boxed{\ \Phi\ \text{在}\ g=0\ \text{有界}\ \Longleftarrow\ \lim_{\beta\to\infty}c_{\rm dyn}(\beta,p_0)\ \text{存在且有限}\ }$$

### 2.2 而那个极限 = artifact 的 `O(a^{2})$` 性

$$c_{\rm dyn}(a,p_0)=\mathcal C(a,p_0)=\frac{\Pi_a(p_0)-\Pi_{\rm cont}(p_0)}{\delta},\qquad \delta=-\frac{a^{2}}{12}\Sigma p_0^{4}$$

$$\boxed{\ \lim_{a\to0}\mathcal C(a,p_0)=c_0\ \ (\text{有限})\quad\Longleftrightarrow\quad \Pi_a-\Pi_{\rm cont}=\delta\cdot\big(c_0+o(1)\big)=O(a^{2}) }$$

$$\boxed{\ \textbf{⇒ 「}\Phi\ \textbf{有界」}\ \equiv\ \textbf{「artifact 是 } O(a^{2})\ \textbf{阶」}\ \equiv\ \textbf{Symanzik 的 (a)+(b)} }$$

---

## §3 所以：三条路收敛到同一个靶

| 路 | 目标 | 等价于 |
|---|---|---|
**`(G)$** | `\lvert c_n\rvert\le K^{n}n!$` | **过强** |
**WCU** | `\lim_{\beta\to\infty}c_{\rm dyn}$ 存在** | **= (a)+(b)** |
**Symanzik** | `\Pi_a-\Pi_{\rm cont}=O(a^{2})$` | **= (a)+(b)** |

$$\boxed{\ \textbf{⇒ 唯一真靶 = Symanzik 的 } O(a^{2})\ \textbf{（含其非微扰版）}\ }$$

---

## §4 对分叉2 的数字的核对

**他的表（`a=10^{-2}$`、`L=4.61$`、`g^{2}=9.35$`）：**

**⚠️ `g^{2}=9.35$` 对应 `g^{2}=2/(b_0L)$`（`b_0=0.04644$`）—— 是**他约定的因子 2**；用 `1/(b_0L)$` 得 `4.67$`。**

**★ 两者都 `O(1)$`，不影响 `a^{2}c_{\rm dyn}=O(a^{2})\to0$` 的结论。**

**⚠️ 我**不**核他的具体数字（那需要真实的 SU(2) 格点数据，属主对话领域）；只接受**结构**。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 `\Phi$` 有界 ⇒ `a^{2}c_{\rm dyn}=O(a^{2})\to0$** | **`[T]$`** |
**§1 `(G)$` 是不必要的强要求** | **`[T]$`** |
**§2.1 有界 ⟸ `\lim_{\beta\to\infty}c_{\rm dyn}$ 存在** | **`[T]$`** |
**§2.2 该极限 ⟺ artifact 是 `O(a^{2})$`** | **`[T]$`** |
**§3 三条路收敛到 Symanzik** | **`[T]$`** |
**§4 他的具体数字** | **不核（属主对话领域）** |
**§3 Symanzik (a)+(b)** | **`[U]$`（唯一真靶）** |

---

## §6 更正台账（分叉3 累计 **41** 条）

| 轮 | 更正 |
|---|---|
**…（R1–R91 共 40 条）…** |
**`R67–R90（本文）$`** | **`(G)$ 线（R67–R93）的目标**过强**：链只需 `\Phi$` 在 `g=0$` 有界（= artifact 是 `O(a^{2})$` = Symanzik），不需要 `n!$` 的增长界。感谢分叉2（`43f8dd1`）。**⚠️ 但 R84 的 `K=1/\pi^{2}$`、R76/R80 的 0 维模型核验、R89 的 `\mathcal C=1+\ln p^{2}$` 仍**正确且有用**（前者是 `(G)$` 的真界、后者是对的结构）** |

---

## §7 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{链只需}:\quad \Phi\ \textbf{在}\ g=0\ \textbf{有界}\quad\Longleftrightarrow\quad \Pi_a-\Pi_{\rm cont}=O(a^{2})\quad\Longleftrightarrow\quad \textbf{Symanzik (a)+(b)} }$$

**⇒ `(G)$ 整条线作废（作为**目标**），但它的产物（`K=1/\pi^{2}$`、模型核验、`\mathcal C$` 的结构）仍有效。**
**⇒ 唯一真靶 = Symanzik 的 `O(a^{2})$`（含非微扰版）。**
**⇒ 本 goal 应从「证 (G)」改为「证 Symanzik」—— 或直接作废，转回主 goal。**
