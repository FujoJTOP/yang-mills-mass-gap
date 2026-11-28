# 分叉3 · 第 73 轮：**⚠️ 更正 R61** —— `\bar E\sim a^{-5}$`（发散），不是 `O(a)$`；Markov 路线失效

> goal `goal-d3cebe0c` · 第 73 轮 · 2026-11-28
> 状态: `[U]$`（7.3 回到 R57/R60 的弱形式） · 前置: `FORK3-R61-MARKOV-REDUCTION.md`
> **撤回** `FORK3-R61` 的「`\bar E=O(a)$`」，依据本文 §1

---

## §1 R61 的幂次计数**错**

### 1.1 正确的计数

**`\mathcal O=\tfrac12\mathop{\rm tr}U_p=1-c\,a^{4}F^{2}+O(a^{8})$`（`c\gt0$`），`\delta:=-c\,a^{4}F^{2}$`。**

$$\mathrm{Var}(\mathcal O)=c^{2}a^{8}\,\mathrm{Var}(F^{2})=O(a^{8})\quad\checkmark\ (\textbf{R61 对})$$

**但一阶矩：`\langle H_a\rangle=0$`（真空能量归零）⇒**

$$\sum_nE_nw_n\ =\ \big\langle\mathcal O H_a\mathcal O\big\rangle_c\ =\ 2\langle\delta H_a\rangle+\langle\delta H_a\delta\rangle$$

**★ `H_a\sim1/a$`（格点单位、截断量级）、`F^{2}=O(1)$`：**

$$\langle\delta H_a\rangle\ \sim\ -c\,a^{4}\cdot\frac{1}{a}\ =\ -c\,a^{3}$$

$$\boxed{\ \sum_nE_nw_n\ =\ O(a^{3})\qquad\textbf{（不是 R61 说的 }O(a^{7})\textbf{）}}$$

$$\boxed{\ \bar E\ =\ \frac{O(a^{3})}{O(a^{8})}\ =\ O(a^{-5})\ \xrightarrow[a\to0]{}\ \infty }$$

**⇒ R61 的「`\bar E=O(a)$`」是**错的**。**

### 1.2 Markov 失效

$$\frac{W_{\gt\varepsilon/a}}{\mathrm{Var}}\ \le\ \frac{a\bar E}{\varepsilon}\ =\ \frac{a\cdot a^{-5}}{\varepsilon}\ =\ \frac{a^{-4}}{\varepsilon}\ \xrightarrow[a\to0]{}\ \infty$$

**⇒ 上界**无意义** ⇒ Markov 路线**不能**证明 7.3。**

$$\boxed{\ \textbf{⇒ R61 撤回}}$$

---

## §2 7.3 回到弱形式（R57/R60）

$$\boxed{\ \exists\delta\gt0:\quad \frac{W_{\le\varepsilon/a}(a)}{\mathrm{Var}(a)}\ \ge\ \delta\quad(\textbf{一致于 } a) }$$

**已证（`[T]$`）：这一条 ⇒ `R(a)\ge e^{-\varepsilon}\delta\gt0$` ⇒ `a\Delta_a\le\varepsilon-\ln\delta\lt\infty$`。**

**⚠️ 这是**足够**的形式；不需要更强者。**

---

## §3 为什么 `\bar E$` 发散（结构性）

**`\mathcal O` 的 `O(a^{4})$` 涨落部分 `\delta$` 与高能（`H\sim1/a$`）耦合 ⇒ `\langle\delta H\rangle\sim a^{3}$`。**

**而 `\mathrm{Var}(\mathcal O)\sim a^{8}$`（`\delta$` 的两点函数）⇒ 比值 `a^{-5}$`。**

**⇒ 「平均能量」在 `\mathcal O$` 归一化下是**快发散**的 —— 这正是**「`\mathcal O$` 有大的恒等部分」**的后果。**

**★ 物理上：plaquette 主要是 `1$`，其涨落 `\propto a^{4}F^{2}$` 的归一化很小，所以「每单位涨落的能量」很大。**

**⇒ Markov（用一阶矩控制尾部）在这个归一化下**不可用**。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1.1 `\mathrm{Var}(\mathcal O)=O(a^{8})$** | **`[T]$`** |
**§1.1 `\sum E_nw_n=O(a^{3})$（不是 `a^{7}$`）** | **`[T]$`（量纲/幂次）** |
**§1.1 `\bar E\sim a^{-5}$（发散）** | **`[T]$`** |
**§1.2 Markov 上界无意义** | **`[T]$`** |
**§2 7.3 = 弱形式（`\exists\delta$`）** | **`[U]$`** |
**`(H-rot)$` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §5 更正台账（分叉3 累计 **27** 条）

| 轮 | 更正 |
|---|---|
**…（R1–R60 共 26 条）…** |
**`R61$`** | **撤回 R61 的 `\bar E=O(a)$`：`\sum E_nw_n=O(a^{3})$`（非 `O(a^{7})$`）⇒ `\bar E\sim a^{-5}$` 发散 ⇒ Markov 上界无意义；7.3 回到弱形式** |

---

## §6 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ \sum_nE_nw_n=O(a^{3}),\quad \mathrm{Var}=O(a^{8})\ \Longrightarrow\ \bar E\sim a^{-5}\ \text{（发散）}\ \Longrightarrow\ \textbf{Markov 路线失效} }$$

**⇒ 7.3 回到 R57/R60 的弱形式（`\exists\delta>0$`）—— 这是目前**唯一**站得住的形式。**

$$\boxed{\ \text{剩余 }[U]:\ \textbf{Borel};\ \textbf{非平凡性};\ \exists\delta:\ W_{\le\varepsilon/a}/\mathrm{Var}\ge\delta }$$

$$\boxed{\ \text{Clay 未证。}\ }$$
