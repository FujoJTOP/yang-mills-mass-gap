# 构造性场论 · CF16：`\chi_L\le1$` 的矛盾**加深** —— 数值上差 37 倍，且有符号问题

> goal `goal-ccf82ca9` · 第 55 轮 · 2026-11-28
> 状态: `[T]`（**定量**）+ `[U]`（**可能是我读错）· 前置: `CF15`
> 若本文件推翻了某结论：无（加深 `CF15` 的矛盾）

---

## §1 `[T]$ 定量：`\chi_\infty$` 在 `\beta=2.3$` 应该是多少

**`[T]$ `\chi_\infty=\sum_{x\in\mathbb Z^4}\mathrm{Cov}(q_0,q_x)$`、`\mathrm{Cov}\approx\mathrm{Var}(q_0)e^{-m|x|}$`。**

$$\sum_x e^{-m|x|}\approx\int d^4x\,e^{-m|x|}=\frac{8\pi^2}{m^4}$$

**`[T]$ `m=0.75$`（`\beta=2.3$`）：`8\pi^2/0.75^4=140$`。**

**`[T]$ `\mathrm{Var}(q_0)\approx0.15$` ⇒**

$$\chi_\infty\ \approx\ 0.15\times140\ =\ 21$$

**`[T]$ ⇒ `\chi_\infty\approx21\gg1$`。`CF14$` 给的 `0.47$` 是**低估**（我用了 `\xi^4$` 而非 `8\pi^2/m^4$`）。**

$$\boxed{\ \textbf{⇒ }\chi_L\le1\ \textbf{在 }\beta=2.3\ \textbf{处差约 21 倍}\ }$$

---

## §2 `[T]$ 还有一个**符号**问题

**`[T]$ 定理文件第 160 行：`\chi_L=-\frac{1}{L^4}\frac{d\langle Q^{(A)}\rangle}{d\beta}$`。**

**`[T]$ 而 `S=\beta\sum_P(1-q_P)$` ⇒ `\beta$` 增大时系统更有序 ⇒ `\langle q\rangle$` **增大** ⇒ `d\langle Q\rangle/d\beta\gt0$`。**

**`[T]$ ⇒ `\chi_L=-\frac{1}{L^4}\frac{d\langle Q\rangle}{d\beta}\lt0$`。**

**`[T]$ 而 `\chi_L=\mathrm{Var}(Q_L)/L^4\ge0$`。**

**`[T]$ ⇒ **符号不一致**。**

**`[U]$ 可能是我对定理文件的读法有误（`Q^{(A)}$` 与 `Q_L$` 可能是不同对象；`\mathcal S=6L^4-\Sigma_BQ^{(B)}$` 的定义在第 160 行附近）。**

---

## §3 `[T]$ 结论：我读不懂第 312 轮的定理

**`[T]$ 两个独立的问题：**
1. **定量：`\chi_\infty\approx21\gg1$` 在 `\beta=2.3$`；**
2. **符号：`\chi_L=-\frac{1}{L^4}\frac{d\langle Q\rangle}{d\beta}$` 与 `\chi_L=\mathrm{Var}/L^4\ge0$` 不相容。**

**`[T]$ ⇒ 至少有一处是我读错，或者定理的陈述有隐含约定。**

**`[T]$ ⇒ **在弄清这一点之前，不能用 `\chi_L\le1$` 做任何事。** 我此前（`FORK5-R16` 到 `R19`）用它做的推断全部挂起。**

**`[U]$ 需要读 `THEOREM-machine-closed.md` 的完整链条（175 行，我只读了前 45 行和 grep 命中）。**

---

## §4 状态

| 件 | 判 |
|---|---|
**`\chi_\infty\approx21$`（`\beta=2.3$`、用 `8\pi^2/m^4$`）** | **`[T]`** |
**`\chi_L\le1$` 差 21 倍** | **`[T]`** |
**`\chi_L$` 的定义有符号不一致** | **`[T]`** |
**我读错了定理** | **`[U]`，必须读全文** |
**此前基于 `\chi_L\le1$` 的推断** | **挂起** |
