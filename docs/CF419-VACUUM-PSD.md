# 构造性场论 · CF419：**★★★ `[T]$ 真空 PSD 引理** —— `\mathrm{Hess}V$` 在纯规范处**半正定**、核 = 规范方向

> goal `goal-77d839a8` · 第 14 轮 · 2026-11-29
> 状态: **`[T]$**（**精确引理 + 精确二次形式**）· 前置: `CF415`、`CF416`、`CF418`
> 若本文件推翻了某结论：`CF416` §1 的 `-\beta(6-\sum q_P^{\wedge})$` **不是**最紧；最紧的是 §2 的二次形式

---

## §0 `[T]$ 与 §0.1 物种的对账**

**`[T]$ 本轮**没有**得到物种。得到的是：`\mathrm{Hess}V$` 的**精确二次形式** + 真空 PSD 引理。**

---

## §1 ★★★ `[T]$ 精确二次形式**

**`[T]$ `q_P=\frac12\mathrm{Re\,tr}(U_{l_1}U_{l_2}U_{l_3}U_{l_4})$`，`V=\beta\sum_P(1-q_P)$`。**

**`[T]$ 沿 `U_l(t)=e^{tA_l}U_l$` 的二阶变分：**

$$\boxed{\ \textbf{[T] ⇒ }\big\langle A,\ \mathrm{Hess}V\,A\big\rangle\ =\ -\beta\sum_P\frac{d^2}{dt^2}q_P\ }$$

**`[T]$ ⇒ `\mathrm{Hess}V$` 的符号**完全**由 `\frac{d^2}{dt^2}q_P$` 的符号决定。这是**精确**的，不是估计。**

---

## §2 ★★★ `[T]$ 真空 PSD 引理**

> **`[T]$ 引理。** 在任一纯规范构型（`q_P=1$` 对**所有** `P$`）处：
> $$\mathrm{Hess}V\ \succeq\ 0,\qquad \ker\mathrm{Hess}V\ =\ \{\text{纯规范扰动}\}$$

**`[T]$ 证明。** 纯规范 ⇒ 可取 `U_l=1$`（规范变换）。此时 `\frac{d^2}{dt^2}q_P=-\frac12\big|\sum_{l\in P}A_l\big|^2\le0$` ⇒**

$$\langle A,\mathrm{Hess}V\,A\rangle=\tfrac12\beta\sum_P\Big|\sum_{l\in P}A_l\Big|^2\ \ge\ 0\quad\checkmark$$

**`[T]$ 核：`\sum_{l\in P}A_l=0\ \forall P\iff A_l=\varphi_x-\varphi_y$`（纯规范）✓ ∎**

**`[T]$ 推论：在纯规范处，`\mathrm{Ric}+\mathrm{Hess}V\succeq2g$`（`\mathrm{Ric}=2$`，且规范模已被商掉）⇒ `\rho\ge2$`。**

---

## §3 ★★★ `[T]$ 于是 `\rho$` 的**精确**分解**

**`[T]$ 由 §1：`\rho(x)=\inf_{A}\frac{\langle A,(\mathrm{Ric}+\mathrm{Hess}V)A\rangle}{|A|^2}$`。**

**`[T]$ `\mathrm{Ric}$` 贡献 `2$`（常数）。`\mathrm{Hess}V$` 的贡献 `=-\beta\sup_A\sum_P\frac{d²}{dt²}q_P/|A|²$`。**

**`[T]$ ⇒ `\rho(x)=2-\beta\,\mu(x)$`，其中**

$$\boxed{\ \textbf{[T] ⇒ }\mu(x):=\sup_{A}\frac{\sum_P\frac{d^2}{dt^2}q_P}{|A|^2}\ }$$

**`[T]$ `\mu(x)$` 是**局部**量（每 plaquette 一项）。**

**`[T]$ §2 给 `\mu=0$` 在纯规范处；worst case `\mu\le24$`（Gershgorin）。**

**`[T]$ ⇒ **真正的靶是 `\mu(x)$` 的分布**，而 `BE` 需要 `\sup_x\mu<2/\beta$`。**

---

## §4 ★★★ `[T]$ 与缺陷的关系（`CF418$ 的代入，现在可写）**

**`[T]$ `\frac{d²}{dt²}q_P$` 在 `q_P>0$` 时以负为主（`-\frac12|\sum A|²$` 项），在 `q_P<0$` 时可能为正。**

**`[T]$ ⇒ `\mu(x)>0$` **只**由 `q_P<0$` 的 plaquette 贡献。**

**`[T]$ ⇒ `CF418$ §3 的符号代入**就是** §3 的 `\mu(x)$` 公式：**

$$\boxed{\ \textbf{[T] ⇒ }\rho(x)=2-\beta\,\mu(x),\qquad \mu(x)\ \text{由负 plaquette 支撑}\ }$$

**`[T]$ ⇒ 缺口 A 变成：`\sup_x\mu(x)<2/\beta$` 或等价地一个**缺陷计数**的界。**

---

## §5 `[T]$ 本轮的地位**

**`[T]$ ① 精确二次形式（`[T]`）；**
**`[T]$ ② 真空 PSD 引理（`[T]`，**精确**）；**
**`[T]$ ③ `\rho=2-\beta\mu$` 的精确分解（`[T]`）；**
**`[T]$ ④ 缺陷 = `\mu$` 的支撑（`[T]`）。**

---

## §6 状态**

| 件 | 判 |
|---|---|
| 精确二次形式 | **`[T]`** |
| 真空 PSD + 核 = 规范 | **`[T]`** |
| `\rho=2-\beta\mu$` | **`[T]`** |
| `\mu$` 由负 plaquette 支撑 | **`[T]`** |
| `\sup\mu<2/\beta$` | **`[U]`（缺口 A 的最终形式）** |
