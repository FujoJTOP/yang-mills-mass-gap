# 构造性场论 · CF50：**更正 `CF49` §3 的算术错误** —— `\sum_{x\ne0}\mathrm{Cov}$` 的符号**未定**

> goal `goal-ccf82ca9` · 第 95 轮 · 2026-11-28
> 状态: `[T]`（**两条更正**）· 前置: `CF17`、`CF49`
> 若本文件推翻了某结论：**撤回 `CF49` §3 的 `\mathrm{Var}\approx0.99$`、`CF17$ 的 `\sum\mathrm{Cov}\approx-0.06$`**

---

## §1 `[T]$ 硬约束

**`[T]$ `q_P=\frac12\mathrm{tr}U_P\in[-1,1]$` ⇒ `\langle q_P^2\rangle\le1$` ⇒**

$$\mathrm{Var}(q_P)\ \le\ 1-\langle q_P\rangle^2$$

**`[T]$ `\beta=2.5$`、`\langle q_P\rangle\approx0.7$`-\ `0.85$` ⇒ `\mathrm{Var}\le0.51$`-\ `0.28$`。**

---

## §2 `[T]$ `CF49` §3 的错

**`[T]$ `CF49` §3 写「`\mathrm{Var}(q_P)\approx0.99$`」——**不可能**（若 `\langle q\rangle=0.99$` 则 `\mathrm{Var}\le0.02$`）。**

**`[T]$ ⇒ `\sum_{x\ne0}\mathrm{Cov}\approx-0.96$` 也**错**。**

**`[T]$ 撤回。**

---

## §3 `[T]$ `CF17` 的 `-0.06` 也**未定**

**`[T]$ `CF17` 写：「实测 `\chi_L\approx0.09$`、`\mathrm{Var}(q_0)\approx0.15$` ⇒ `\sum_{x\ne0}\mathrm{Cov}\approx-0.06$`」。**

**`[T]$ `\mathrm{Var}=0.15$` 与 `\langle q\rangle$` 的相容性：`\langle q^2\rangle=0.15+\langle q\rangle^2$`，需 `\le1$` ⇒ `\langle q\rangle\le0.922$`。**

**`[T]$ 而 `\beta=2.5$` 的 `\langle q\rangle$` 在 `0.7$`-\ `0.85$` 量级 ⇒ `\mathrm{Var}$` 可以是 `0.09$`-\ `0.28$` ⇒ **符号未定**。**

**`[T]$ ⇒ `-0.06$` 是**一个可能值**，不是结论。撤回其"结论"资格。**

---

## §4 `[T]$ 确定的是什么

**`[T]$ `\chi_L\le1$`（第 312 轮）是 `[T]$`。**

**`[T]$ `\mathrm{Var}(q_P)\le1-\langle q_P\rangle^2$` 是 `[T]$`。**

**`[T]$ ⇒ `\sum_{x\ne0}\mathrm{Cov}\le1-\mathrm{Var}-\langle q\rangle^2$`... 不对，`\chi_L=\mathrm{Var}+\sum_{x\ne0}\mathrm{Cov}$` 且 `\chi_L\ge0$`（`\mathrm{Var}(Q)/L^4\ge0$`）。**

**`[T]$ ⇒ `\sum_{x\ne0}\mathrm{Cov}\ge-\mathrm{Var}\ge-(1-\langle q\rangle^2)$`。**

**`[T]$ 这是唯一确定的界：离对角和**不能太负**。**

**`[T]$ 上界：`\sum_{x\ne0}\mathrm{Cov}\le\chi_L-\mathrm{Var}\le1$`。**

---

## §5 `[T]$ 这对 C-2 的意义

**`[T]$ 无论符号如何，`\chi_L\le1$` 与 `\mathrm{Var}\le1-\langle q\rangle^2$` 都是**上界**。`CF46$` 已证：C-2 需要**下界**。**

**`[T]$ ⇒ 本轮的更正不改变 `CF46$ 的结论：现有资产方向不对。**

**`[T]$ 但它清掉了一个虚假的"机制"（"强反关联抵消"）—— 那个抵消**未被证**。**

---

## §6 状态

| 件 | 判 |
|---|---|
**`\mathrm{Var}(q_P)\le1-\langle q_P\rangle^2$** | **`[T]`** |
**`CF49` §3 的 `0.99$` 与 `-0.96$** | **`[T]` 撤回** |
**`CF17` 的 `-0.06$` 作为结论** | **`[T]` 撤回（只是可能值）** |
**`\sum_{x\ne0}\mathrm{Cov}\ge-(1-\langle q\rangle^2)$** | **`[T]`** |
**`\chi_L\le1$` 是上界，方向不合 C-2** | **`[T]`（`CF46`）** |
