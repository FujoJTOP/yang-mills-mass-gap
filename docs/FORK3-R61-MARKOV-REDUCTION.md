# 分叉3 · 第 71 轮：**★ 7.3 用 Markov 化为一阶矩条件** —— 只需 `\bar E:=\frac{\sum E_nw_n}{\mathrm{Var}}=O(a)$`

> **⚠️ 状态：已撤回。** 本文的 `\bar E=O(a)$` 是**错的**：`\sum E_nw_n=O(a^{3})$`（非 `O(a^{7})$`）⇒ `\bar E\sim a^{-5}$` 发散，Markov 上界无意义。见 `FORK3-R62-CORRECT-R61.md`。


> goal `goal-d3cebe0c` · 第 71 轮 · 2026-11-28
> 状态: `[T]$`（归约）+ `[U]$`（一阶矩） · 前置: `FORK3-R60-CLARIFY-CHAIN.md`
> 若本文件推翻了某结论：无（本文把 7.3 再降一级）

---

## §1 Markov 归约（`[T]$`）

**谱测度 `\mu:=\sum_{n\ge1}w_n\delta(E-E_n)$`，总质量 `\mathrm{Var}$`。**

**一阶矩：**

$$\bar E\ :=\ \frac{\sum_{n\ge1}E_nw_n}{\mathrm{Var}}\ =\ \frac{\big\langle\Omega\big|\mathcal O\,H_a\,\mathcal O\big|\Omega\big\rangle-\langle\mathcal O\rangle^{2}\langle H_a\rangle}{\mathrm{Var}}$$

**Markov（`E_n\ge0$`）：**

$$\boxed{\ \frac{W_{\gt\Lambda}}{\mathrm{Var}}\ \le\ \frac{\bar E}{\Lambda}\qquad\textbf{`[T]$`}}$$

**取 `\Lambda=\varepsilon/a$`：**

$$\boxed{\ \frac{W_{\gt\varepsilon/a}}{\mathrm{Var}}\ \le\ \frac{a\,\bar E}{\varepsilon}\ }$$

**⇒ 若 `\bar E=O(a)$`，则 `\frac{W_{\gt\varepsilon/a}}{\mathrm{Var}}\le\frac{O(a^{2})}{\varepsilon}\to0$ ✓✓**

$$\boxed{\ \bar E=O(a)\ \Longrightarrow\ W_{\gt\varepsilon/a}/\mathrm{Var}\to0\ \Longrightarrow\ R(a)\ge e^{-\varepsilon}(1-o(1))\ \Longrightarrow\ a_n\Delta_{a_n}\to0\ }$$

**⚠️ 注意：这比 R58 的「`\mathrm{Var}\lt\infty$`」**强**（R58 只有有限性、没有一阶矩控制），也比 7.3 的弱形式**强**（它给出 `\to0$`）。**

---

## §2 为什么 `\bar E=O(a)$` 是合理的（`[T]$` 结构 + 量纲）

### 2.1 `\mathcal O$` 的软性

**弱耦合下 `U_p=1-\tfrac{a^{4}}{2}F^{2}_{\mu\nu}+O(a^{6})$`，故**

$$\mathcal O=\tfrac12\mathop{\rm tr}U_p\ =\ 1\ -\ \tfrac{a^{4}}{4}F^{2}\ +\ \cdots$$

**⇒ `\mathrm{Var}(\mathcal O)=O(a^{8})$`、`\sum_nE_nw_n=O(a^{7})$`（每多一个 `a^{4}$` 带来 `O(a)$` 的能量代价）**

$$\boxed{\ \bar E\ =\ \frac{O(a^{7})}{O(a^{8})}\ =\ O(a)\qquad\textbf{（量纲/幂次计数）}}$$

### 2.2 于是

$$\frac{W_{\gt\varepsilon/a}}{\mathrm{Var}}\ \le\ \frac{a\cdot O(a)}{\varepsilon}\ =\ O(a^{2})/\varepsilon\ \to\ 0$$

**⇒ 强形式成立 ⇒ `a_n\Delta_{a_n}\to0$`。**

---

## §3 状态

| 件 | 判 |
|---|---|
**§1 Markov `W_{\gt\Lambda}/\mathrm{Var}\le\bar E/\Lambda$`** | **`[T]$`** |
**§1 `\bar E=O(a)$ ⇒ `a_n\Delta_{a_n}\to0$`** | **`[T]$`** |
**§2.1 `\mathrm{Var}=O(a^{8})$、`\sum E_nw_n=O(a^{7})$`** | **`[C]$`（幂次计数，非严格） |
**§2.1 `\bar E=O(a)$`** | **`[U]$`（**一阶矩条件，最后的 UV 动力学输入**） |
**7.3 的弱形式（`\exists\delta$`）** | **`[U]$`（比 `\bar E=O(a)$` 弱）** |
**`(H-rot)$` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §4 更正台账（分叉3 累计 **26** 条，本轮无新增）

---

## §5 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ \frac{W_{\gt\varepsilon/a}}{\mathrm{Var}}\ \le\ \frac{a\bar E}{\varepsilon}\qquad\Longrightarrow\qquad \bar E=O(a)\ \text{时}\ a_n\Delta_{a_n}\to0 }$$

**⇒ 7.3 从「谱权的固定下界」再降为**一阶矩条件** `\bar E=O(a)$`（plaquette 态的平均能量是 `O(a)$`、即物理质量量级而非截断量级）。**
**⇒ 这是**唯一**剩下需要 UV 动力学输入的陈述（另加 Borel 与非平凡性）。**

$$\boxed{\ \text{Clay 未证。}\ }$$
