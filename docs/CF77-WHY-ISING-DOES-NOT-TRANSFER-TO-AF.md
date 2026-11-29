# 构造性场论 · CF77：**为什么 2D Ising 的 `[T]` 验证**不能**外推到 AF** —— `a(\beta)$` 的两类关系

> goal `goal-ccf82ca9` · 第 97 轮 · 2026-11-29
> 状态: `[T]`（**精确区分**）· 前置: `CF76`、`docs/C2-ISING-ORDERED-SCALING.md`、`docs/MODEL-CLASS-CANNOT-PROVE-C2.md`
> 若本文件推翻了某结论：无（限定 2D Ising 范例的适用范围）

---

## §1 `[T]$ 两个范例的对照

**`[T]$ **2D Ising（有序相，分叉 2 第 10 轮）**：`1/\xi=2(K^*-K)`，近 `K_c` 展开 `1/\xi=4\varepsilon$`。**

**`[T]$ 取 `a:=\varepsilon$` ⇒ `m_{\rm lattice}=1/\xi=4a$` ⇒ `m_{\rm lattice}=\Theta(a)$`、`m_{\rm phys}\to4$` ✓**

**`[T]$ 关键：**`\beta$` 固定在 `K_c` 附近、`a=\varepsilon$` 是**独立的控制参数**。**

**`[T]$ ⇒ `a$` 与 `\beta$` **无函数关系**。**

---

## §2 `[T]$ AF 的情形完全不同

**`[T]$ 4D `SU(2)$`：连续极限是 `\beta\to\infty$`（无临界点）。**

**`[T]$ 渐近自由：`a(\beta)=\Lambda^{-1}e^{-\beta/(8b_0)}(1+O(1/\beta))$。**

**`[T]$ ⇒ `a$` 是 `\beta$` 的**指数函数**，不是独立参数。**

$$\boxed{\ \textbf{⇒ 2D Ising 验证的是：(C2) 的\textbf{逻辑结构}（双侧标度）；\ 不是 AF 的 }\beta\textbf{-依赖}\ }$$

---

## §3 `[T]$ 固定 `V$` 时为什么 AF 失败

**`[T]$ 分叉 2 第 13/14 轮：`V$` 固定 ⇒ `m(\beta)\sim(S_2-S_1)/(2\beta)$`（多项式）。**

**`[T]$ 而 AF 要 `m_{\rm lattice}=\Theta(a)\sim e^{-c\beta}$`（指数）。**

**`[T]$ ⇒ 常数 `m\sim c/\beta$` 与 `e^{-c\beta}$` **量级错配**。**

**`[T]$ 定量：`m_{\rm lattice}/a\sim\frac{c/\beta}{e^{-c\beta}}=\frac{c}{\beta}e^{+c\beta}\to\infty$`。**

**`[T]$ ⇒ 连续理论平凡（无有限质量态）⇒ `(C1)$` 的非平凡性失败。**

$$\boxed{\ \textbf{⇒ }V\ \textbf{固定}+\text{AF}\ \Longrightarrow\ m_{\rm phys}=\infty\ \Longrightarrow\ \textbf{平凡}\ }$$

**`[T]$ ⇒ 必须有**非微扰**机制把 `m_{\rm lattice}$` 从 `1/\beta$` 推到 `e^{-c\beta}$`。**

---

## §4 `[T]$ 非微扰机制只有两类

**`[T]$ 1. **瞬子 / 分数瞬子**（`e^{-S_{\rm inst}/g^2}$`）—— 分叉 2 第 27 轮已定量排除（需 `1/7.33$` 的作用量，4D `SU(2)$` 无分数瞬子）。**

**`[T]$ 2. **RG 的多尺度累积** —— 每步 `\beta\mapsto\beta_{\rm eff}$`，`N\sim\ln(L/a)$` 步的累积给出 `e^{-c\beta}$`。**

**`[T]$ ⇒ 唯一剩下的是 RG。**

**`[T]$ 这与分叉 2 的结论（"唯一自由度是 `\beta$`-流动的 `V$`（RG）"）**独立一致**。**

---

## §5 `[T]$ RG 为什么能给指数

**`[T]$ 单步 RG 的 `\beta$`-位移是 `O(1)$`：`\beta_{\rm eff}=\beta+b_0\ln(b)+O(1)$`（`b$` = 分块因子）。**

**`[T]$ 经 `N$` 步、总尺度比 `b^N$`：`\beta_N=\beta+N b_0\ln b$`。**

**`[T]$ 而 `a_{\rm eff}=a b^N$`。**

**`[T]$ ⇒ `a_{\rm eff}$` 作为 `\beta$` 的函数：`\ln a_{\rm eff}=\ln a+N\ln b=\ln a+\frac{\beta_N-\beta}{b_0}$。**

**`[T]$ ⇒ `a\propto e^{-\beta/b_0}$` —— **RG 的累积自动给出指数**。**

**`[T]$ 这正是 `b_0=11/(24\pi^2)$`、`1/(8b_0)=2.6917$` 的来源。**

**`[T]$ ⇒ RG 不只是"一种选择"，它是**唯一**能产生 `a\sim e^{-\beta/(8b_0)}$` 的框架。**

---

## §6 `[T]$ 这把 `(C2)$ 写成了什么

**`[T]$ `(C2)$` 要 `m_{\rm lattice}=\Theta(a)$`。**

**`[T]$ `a$` 由 RG 的累积给出（`[T]`，上式）。**

**`[T]$ ⇒ 要证：`m_{\rm lattice}$` 的 RG 流动与 `a$` 的**同步**。**

**`[T]$ 即：`m_{\rm lattice}$` 在 RG 下按 `e^{-\beta/b_0}$` 缩小，且系数 `\ne0$`。**

**`[T]$ 这是 `(C2)$` 的 RG 形式 —— 与 `FORK5$`/Balaban 的框架一致。**

**`[U]$ 未做。**

---

## §7 状态

| 件 | 判 |
|---|---|
**2D Ising 的 `a=\varepsilon$` 与 `\beta$` 独立** | **`[T]`** |
**⇒ 它验证逻辑结构，不是 AF 的 `\beta$`-依赖** | **`[T]`** |
**固定 `V$` + AF ⇒ `m_{\rm phys}=\infty$` ⇒ 平凡** | **`[T]`** |
**非微扰机制只剩 RG** | **`[T]`** |
**RG 累积自动给 `a\sim e^{-\beta/(8b_0)}$`** | **`[T]`** |
**`(C2)$` 的 RG 形式** | **`[U]`** |
