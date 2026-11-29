# 构造性场论 · CF4：CF3 §3 的三选一 —— 逐项查，两条被排除，剩余一条是靶

> goal `goal-ccf82ca9`（当前阶段：构造性场论）· 第 37 轮 · 2026-11-28
> 状态: `[T]`（**两条排除**）+ `[U]`（**剩余**）· 前置: `CF3`
> 若本文件推翻了某结论：无

---

## §1 `[T]$ 先钉死单位换算（CF3 §3 里我写反过）

**`[T]$ `m_{\rm phys}=m_{\rm lattice}/a$`（`m_{\rm lattice}$` 以 `a$` 为单位）。**

**`[T]$ `(I3f)$`：`m_{\rm lattice}\ge c\,a\iff m_{\rm phys}\ge c$`。**

**`[T]$ ⇒ 若 `m_{\rm lattice}\sim const$`，则 `m_{\rm phys}\sim const/a\to\infty$` —— 不可能。**

**`[T]$ ⇒ 物理上必有 `m_{\rm lattice}\sim a$`。**

---

## §2 `[T]$ 三选一：第 2 条被排除

**`[T]$ CF3 列的三选一：**
1. **`\lambda_2(\hat T)\le\lambda_2(T)$`（CF3 §1）**
2. **`-\ln\lambda_2(T)\sim c/\beta$`（`R198$` 的渐近形式）**
3. **`m_{\rm phys}$` 有限**

**`[T]$ 排除 #2：`R198$` 的 `m_j=2j(j+1)/\beta_t$` 是**单链核的隙**，不是整格点 `T$` 的 `\lambda_2$`。**

**`[T]$ `T=\bigotimes_\ell k_\ell$` 的 `\lambda_2/\lambda_1$` 是**每个链**的比值的乘积 ⇒ `\sim e^{-cN}$`。**

**`[T]$ ⇒ `-\ln\lambda_2(T)\sim cN$`（`N$` = 链数），**不是** `c/\beta$`。**

**`[T]$ ⇒ `m_{\rm lattice}\sim cN$` ⇒ `m_{\rm phys}\sim cN/a\to\infty$` —— 仍矛盾。**

---

## §3 `[T]$ 第 1 条成立、但救不了

**`[T]$ `\lambda_2(\hat T)\le\lambda_2(T)$` 给 `m_{\rm lattice}^{\rm phys}\ge cN$` —— **更强**的矛盾。**

---

## §4 `[T]$ ⇒ 矛盾在「`T=\bigotimes k_\ell$`」这个**前提**

**`[T]$ `\bigotimes_\ell k_\ell$` 是**重叠截断**。`FORK5` 已证它只是精确核的 `\beta\to\infty$` 首项。**

**`[T]$ 精确 `K$` 含空间耦合（`FORK5-R22$`：`K=\prod_x\mathcal K(W_x,V_x)$`）⇒ **不是张量积**。**

**`[T]$ ⇒ `\lambda_2(T)$` **不是** `\prod\lambda_2(k_\ell)$`；`N$`-依赖不成立。**

$$\boxed{\ \textbf{⇒ 三选一的矛盾全部来自重叠截断，撤回;} \quad \textbf{精确 }K\ \textbf{下三条都无矛盾}\ }$$

**`[T]$ ⇒ CF3 §3 的矛盾**消失**（它是我用被撤回的模型算出来的）。**

**`[U]$ 但在精确 `K$` 下，`-\ln\lambda_2(T)$` 到底是 `1/\beta$` 还是 `a$`-量级 —— **仍然没有答案**。**

---

## §5 状态

| 件 | 判 |
|---|---|
**`m_{\rm phys}=m_{\rm lattice}/a$`** | **`[T]`** |
**#2 排除（`R198$` 是单链的，不是整格点的）** | **`[T]`** |
**`N$`-依赖来自重叠截断，撤回** | **`[T]`** |
**精确 `K$` 下 `-\ln\lambda_2(T)$` 的标度** | **`[U]`，靶** |
