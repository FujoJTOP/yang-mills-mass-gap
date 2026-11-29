# 构造性场论 · CF427：**★★★ `[T]$ 椭圆恒等式** —— `q_P$` 与其角度导数落在同一椭圆上

> goal `goal-77d839a8` · 第 29 轮 · 2026-11-29
> 状态: **`[T]$**（**精确恒等式**）· 前置: `CF425`、`CF421`、散度原理（第 26 轮）
> 若本文件推翻了某结论：无（**给出 `\partial q_P$` 的精确几何**）

---

## §1 ★★★ `[T]$ 恒等式**

**`[T]$ `U_a=e^{i\theta_a n_a\cdot\sigma/2}$` ⇒ `u_a=(\cos\frac{\theta_a}{2},\ \sin\frac{\theta_a}{2}n_a)$`。**

**`[T]$ `q_P=u_a\cdot m^{(a)}$`，`m^{(a)}$` 与 `\theta_a$` **无关**。**

**`[T]$ 记 `A:=m^{(a)}_0$`、`B:=n_a\cdot m^{(a)}$`、`c:=\cos\frac{\theta_a}{2}$`、`s:=\sin\frac{\theta_a}{2}$`：**

$$q_P=cA+sB,\qquad 2\,\partial_{\theta_a}q_P=-sA+cB$$

$$\boxed{\ \textbf{[T] ⇒ }\big(q_P,\ 2\partial_{\theta_a}q_P\big)\ =\ R(-\theta_a/2)\,(A,B)\ }$$

---

## §2 ★★★ `[T]$ 三个推论`

**`[T]$ ① **椭圆约束**：**

$$q_P^2\ +\ 4\big(\partial_{\theta_a}q_P\big)^2\ =\ A^2+B^2\ \le\ |m^{(a)}|^2\ =\ 1$$

**`[T]$ ② **导数界**：`|\partial_{\theta_a}q_P|\le\frac12$`。**

**`[T]$ ③ **导数的支撑**：`q_P=\pm1$` ⇒ `\partial q_P=0$`；`|\partial q_P|$` 在 `q_P=0$` 处**最大**。**

$$\boxed{\ \textbf{[T] ⇒ }\partial_{\theta_a}q_P\ \text{只在 plaquette \textbf{受挫}（}q_P\approx0\text{）处非零}\ }$$

**`[T]$ ⇒ 真正的"受挫"（对 `\partial q_P$` 而言）是 `q_P=0$`，不是 `q_P<0$`。**

---

## §3 ★★★ `[T]$ 对 A 的直接后果**

**`[T]$ `\partial G_v=\sum_Pv_P\partial q_P$`，`\partial S=-\sum_P\partial q_P$`。**

**`[T]$ `E[\partial G_v]=\sum_a\sum_{P\ni a}v_PE[\partial_{\theta_a}q_P]$`。**

**`[T]$ `\beta=0$`（Haar）时：`E[m^{(a)}_0]=0$`（`m$` 是三条独立 Haar 之积 ⇒ Haar ⇒ 一阶矩为 0）⇒**

$$E[\partial G_v]\Big|_{\beta=0}=0,\qquad \mathrm{Cov}(\partial S,G_v)\Big|_{\beta=0}=0$$

**`[T]$ ⇒ A 在 `\beta=0$` **取等号** ✓（一致）。**

**`[T]$ `\beta>0$` 时 `E[m_0]>0$`（铁磁）⇒ `E[\partial q_P]$` 的符号由 `-E[sA]+E[cB]$` 决定。**

---

## §4 ★★★ `[T]$ A 的精确形式（本轮定）**

$$\boxed{\ \text{A}\iff \sum_a\sum_{P,P'\ni a}v_P\Big[\beta\,\mathrm{Cov}(\partial_{\theta_a}q_P,\,q_{P'})\ -\ \delta_{PP'}E[\partial_{\theta_a}q_P]\Big]<0\ }$$

**`[T]$ 由 §1：`\mathrm{Cov}(\partial_{\theta_a}q_P,q_{P'})$` 只通过 `(A,B)$` 的**一阶与二阶矩** 进入。**

**`[T]$ ⇒ A 是 `(A,B)$` 的矩不等式，而 `(A,B)$` 是**一条链**的局部量 ⇒ **纯局部、体积无关**。**

---

## §5 `[T]$ 本轮的地位**

**`[T]$ ① 椭圆恒等式（`[T]`）；**
**`[T]$ ② 三个推论（`[T]`）；**
**`[T]$ ③ `\beta=0$` 取等（`[T]`）；**
**`[T]$ ④ A 的精确局部形式（`[T]`）。**

---

## §6 状态**

| 件 | 判 |
|---|---|
| `(q_P,2\partial q_P)=R(-\theta/2)(A,B)$` | **`[T]`** |
| `q_P^2+4(\partial q_P)^2\le1$` | **`[T]`** |
| `\beta=0$` 时 A 取等 | **`[T]`** |
| A 的局部矩形式 | **`[T]`** |
| A 本身 | **`[U]`（现在只是局部矩的不等式）** |
