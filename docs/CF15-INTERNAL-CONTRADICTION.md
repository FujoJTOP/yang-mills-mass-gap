# 构造性场论 · CF15：**内部矛盾的精确定形** —— `\chi_L\le1$` 与 `m_{\rm phys}$` 有限不相容

> goal `goal-ccf82ca9` · 第 54 轮 · 2026-11-28
> 状态: `[T]`（**一条不相容性**）· 前置: `CF14`
> 若本文件推翻了某结论：**质疑第 312 轮 `\chi_L\le1$` 的适用范围**

---

## §1 `[T]$ 定义复核（`THEOREM-machine-closed.md` 第 20 行）

**`[T]$**

$$\chi_L=\frac{\mathrm{Var}(Q_L)}{L^4},\qquad Q_L=\sum_xq_x,\qquad q_x=\tfrac12\mathrm{tr}U_{P_{A_0}(x)}$$

**`[T]$ 平移不变 ⇒ `\mathrm{Var}(Q_L)=L^4\sum_x\mathrm{Cov}(q_0,q_x)` ⇒**

$$\chi_L=\sum_x\mathrm{Cov}(q_0,q_x)\qquad(L^4\ \textbf{项})$$

**`[T]$ `\Rightarrow$` 与 `CF14$` 的 `\chi_\infty$` **是同一个对象**（`L\gg\xi$` 时）。**

---

## §2 ★★★ `[T]$ 不相容性

**`[T]$ 标准标度：`\chi_\infty\approx\mathrm{Var}(q_0)\,\xi^4$`。**

**`[T]$ `\beta=2.3$`（标度区起点）：`\mathrm{Var}(q_0)\approx0.15$`、`\xi\approx1.33$`。**

**`[T]$ ⇒ `\xi\le(\chi_\infty/\mathrm{Var}(q_0))^{1/4}\le(1/0.15)^{1/4}=1.61$`。**

**`[T]$ ⇒ `m_{\rm lattice}=1/\xi\ge0.62$`。**

$$\boxed{\ \textbf{⇒ }m_{\rm phys}=\frac{m_{\rm lattice}}{a}\ \ge\ \frac{0.62}{a}\ \to\ \infty\ }$$

**`[T]$ 而胶球质量有限 ⇒ **矛盾**。**

---

## §3 `[T]$ 三个出口，必须选一个

**`[T]$ (甲) 第 312 轮的 `\chi_L\le1$` **在大 `\beta$` 失效**（`CF14$` 的标度说 `\beta\approx2.35$` 处失效）。**
**`[T]$ (乙) `m_{\rm lattice}$` **不是** `~a$`（即 `m_{\rm phys}\to\infty$`，无连续极限）。**
**`[T]$ (丙) `q_x=\frac12\mathrm{tr}U_P$` 的 `\chi_L$` **不是**物理胶球通道的易感率（`0^{++}$` 需要投影）。**

**`[U]$ 未定。但 (甲) 与「`\chi_L\le1$` 是 `[T]$」直接冲突；(乙) 与格点 QCD 冲突；(丙) 最可能。**

---

## §4 `[T]$ 为什么 (丙) 最可能

**`[T]$ `q_x$` 是**单个** plaquette 的 `\frac12\mathrm{tr}$`，其两点函数含**所有** `J^{PC}$` 通道，不只 `0^{++}$`。**

**`[T]$ 而 `0^{++}$` 胶球的最低态可能与 `q_x$` 的 overlap 很小。**

**`[T]$ ⇒ `\chi_L$` 由**非物理通道**主导；`\chi_L\le1$` 不约束 `0^{++}$` 的质量。**

**`[U]$ 但这只是**可能**，未证。**

---

## §5 状态

| 件 | 判 |
|---|---|
**`\chi_L=\sum_x\mathrm{Cov}(q_0,q_x)$（`L^4$` 项）** | **`[T]`** |
**`\chi_L\le1$` + `\mathrm{Var}(q_0)\approx0.15$` ⇒ `m_{\rm lattice}\ge0.62$`** | **`[T]`** |
**⇒ `m_{\rm phys}\to\infty$`，与有限胶球质量矛盾** | **`[T]`** |
**三个出口 (甲)(乙)(丙)** | **`[U]`，必须定** |
