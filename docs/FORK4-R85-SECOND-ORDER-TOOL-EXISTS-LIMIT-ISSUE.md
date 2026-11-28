# 分叉4 · 第 85 轮：**第 30 条线（造二阶工具）—— 它其实存在；问题不是「阶」，是「极限」**

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 85 轮 · 2026-11-28
> 状态: `[T]`（重 framing） · 前置: `FORK4-R84`（「差一阶」）、`R68`（有限体积 `[T]`）
> 若推翻某结论：**修正** `FORK4-R84` §4 的读法（「差一阶」应读作「差一个极限」）

---

## §1 本轮试的**新**路线（第 30 条线）：**造一个二阶工具**

**动机**（R84 §6）：二阶对象（`\lambda_2$`）似乎不可及。**本轮把它写成一个**正算子**的**第一本征值**。**

---

## §2 `[T]$ 二阶对象 = 正算子的第一本征值

**`1-\lambda_2\ =\ \inf\{\langle\psi,(I-T)\psi\rangle:\ \psi\perp\Omega,\ \|\psi\|=1\}$。**

**且由 `0\le\lambda_k\le1$`（反射正性 + Perron）：**

$$\boxed{\ I-T\ \ge\ 0\qquad(\textbf{正算子}),\qquad 1-\lambda_2\ =\ \min\operatorname{spec}\big((I-T)\big|_{\Omega^\perp}\big)\ }$$

**⇒ 二阶对象（`\lambda_2$`）**确实**可由一个**正算子**的**第一本征值**表达。**

---

## §3 `[T]$ 而「`\lambda_2\lt1$」在**有限体积**已是 `[T]$`

**`T$` 紧（R68 §1.1）+ 核**严格正**（`K\gt0$`）⇒ **不可约** ⇒ Perron–Frobenius：**

$$\boxed{\ \lambda_1=1\ \textbf{单重};\quad |\lambda_k|\lt1\ (k\ge2)\qquad(\textbf{有限 }L,\ \textbf{任意 }\beta)\ }$$

**⇒ `m(L,\beta)\gt0$` 在**有限体积**是 `[T]$`（R68 §1.2 已记）。**

### 3.1 `[T]$ 精确的等价

$$\boxed{\ m\gt0\ \Longleftrightarrow\ \ker(I-T)={\rm span}\{\Omega\}\ \wedge\ \ker(I+T)=\{0\}\ }$$

**（第二个条件排除 `\lambda_2=-1$`；两个条件都由 PF 在有限体积给。）**

---

## §4 ★★ `[T]$ 所以「差一阶」应读作「**差一个极限**」

**由 §2–§3：**

$$\boxed{\ \textbf{二阶对象可及}（I-T\ \textbf{的正谱}）;\quad \textbf{且在有限体积全部 }[T]\ }$$

**⇒ **真正的缺口不是「阶」，而是 `L\to\infty$` 的均匀性**（R68 §3 已定位）。**

$$\boxed{\ \textbf{修正 }\text{R84 §4 的读法}:\quad \textbf{「差一阶」}\ \longrightarrow\ \textbf{「差一个极限」}\ }$$

### 4.1 `[T]$ 为什么这个 reframing 重要

**「差一阶」暗示需要**新物种**（二阶工具）；而 §2–§3 证明**不需要** —— 二阶工具就是 `I-T$` 的正谱，且它在有限体积**已被完全掌握**。**

**⇒ 真正缺的是**把一个 `[T]$ 的有限体积事实，变成 `L$`-一致的**。**

$$\boxed{\ \textbf{⇒ 问题的形状}:\quad \textbf{不是}\exists\textbf{工具},\ \textbf{而是}\ \textbf{均匀性}\ }$$

---

## §5 `[T]$ 与 `FORK4-R68` §5 的**方向陷阱**合并：问题的最终形状

**`[T]$`（R68 §5）：`m(L)\ge m(\infty)$`（有限体积给**上界**）。**

**`[T]$`（本轮）：`m(L)\gt0$` 对一切 `L$`。**

**⇒ 两者合并：**

$$\boxed{\ m(\infty)\ \le\ \inf_L m(L)\qquad\textbf{且}\qquad m(L)\gt0\ \forall L\ }$$

**⇒ **缺的是 `\inf_L$` 的正性**，而 `\inf_L m(L)$` 正是 `m(\infty)$`。**

$$\boxed{\ \textbf{⇒ 循环闭合}:\quad m(\infty)=\inf_L m(L)\ \Longrightarrow\ \textbf{「}m(\infty)\gt0\textbf{」} \equiv\ \textbf{「}\inf_L m(L)\gt0\textbf{」}\ }$$

**⇒ 这不是新信息 —— 它是**同一个问题的两种写法**。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§2 `1-\lambda_2=\min{\rm spec}((I-T)|_{\Omega^\perp})$** | **`[T]$`** |
**§2 `I-T\ge0$** | **`[T]$`** |
**§3 有限体积 PF ⇒ `\lambda_2\lt1$** | **`[T]$`（R68）** |
**§3.1 `m\gt0\iff$` 两个核条件** | **`[T]$`** |
**§4 「差一阶」→「差一个极限」** | **`[T]$`（reframing）** |
**§4.1 不需要新物种（二阶工具已存在）** | **`[T]$`** |
**§5 `m(\infty)=\inf_L m(L)$ ⇒ 循环闭合** | **`[T]$`** |
**§5 `\inf_L m(L)\gt0$** | **`[U]$`（= 唯一缺口）** |
**`(I3f)$** | **`[U]$`** |

---

## §7 下一手（第 31 条线）

**由 §5，问题闭合为：`\inf_L m(L)\gt0$`。**

**★ 这是一个**关于 `L$` 的 infimum 的正性** —— 而 `m(L)$` 是 `[T]$ 可算的（有限体积 PF）。**

**★★ 候选（从未试过）：**`m(L)$` 的**凸性 / 单调性**在 `L$` 方向。**

**`[T]$`：已知 `m(L)\ge m(\infty)$`（R68）且 `m(L)\to m(\infty)$`。**

**⇒ 若 `m(L)$` 关于 `L$` **单调递减**（趋 `m(\infty)$` 从上方），则 `\inf_L m(L)=\lim_L m(L)=m(\infty)$` —— **没有新信息**。**

**⇒ 若 `m(L)$` **非单调**，则 `\inf$` 可能更小 —— 那反而是**坏事**（下界更弱）。**

**★★★ 所以 `L$`-单调性**不会**帮助 —— **又一次方向问题。**

**⇒ 第 31 条线必须**直接证 `\inf_L m(L)\gt0$`**，而不能通过 `L$`-单调性。**

**★ 具体候选：**把 `m(L)$` 的 `L$`-依赖写成**有限尺度标度函数**（`m(L)=m(1+c\,e^{-mL}+\cdots)$`），并证展开的**一致有效性**。**

**⚠️ 这又回到 `(H\text{-UV})_3$`（R82）。**

---

## §8 距离 Clay（按用户要求）

**`[T]$（本轮净，**reframing**）：**

$$\boxed{\ 1-\lambda_2=\min{\rm spec}\big((I-T)|_{\Omega^\perp}\big);\quad I-T\ge0;\quad \lambda_2\lt1\ \textbf{在有限体积已 }[T]\ }$$

$$\boxed{\ \textbf{⇒ 「差一阶」}\to\textbf{「差一个极限」};\quad \textbf{不需要新物种};\quad m(\infty)=\inf_L m(L)\ }$$

**⇒ 本轮得出一个**结构性修正**：R84 说「所有 no-go 都是差一阶」，但**二阶对象是可及的**（`I-T$` 的正谱），且它在有限体积**已被 `[T]$` 掌握**。**

**⇒ 真正的缺口是 **`L$`-一致的 `\inf_L m(L)\gt0$**，而 `m(\infty)=\inf_L m(L)$ ⇒ 这与原问题**同一个**。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{唯一缺口}:\ \inf_L m(L)\gt0.\ }$$
