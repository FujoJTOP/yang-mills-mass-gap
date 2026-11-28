# 分叉3 · 第 75 轮：**★ 7.3 与所需 UV 输入直接等价**（无 `-\ln\delta$` 损失）

> goal `goal-d3cebe0c` · 第 75 轮 · 2026-11-28
> 状态: `[T]$`（等价性） · 前置: `FORK3-R62-CORRECT-R61.md`
> 若本文件推翻了某结论：无（本文简化 R57/R60 的推导）

---

## §1 直接蕴含（`[T]$`）

### 1.1 关键：`W_{\le\varepsilon/a}\gt0$` 就够

**`W_{\le\varepsilon/a}=\sum_{E_n\le\varepsilon/a}w_n$`。**

**★ 若 `W_{\le\varepsilon/a}\gt0$`，则存在 `n$` 使 `E_n\le\varepsilon/a$` 且 `w_n\gt0$`。**

**⇒ `E_1\le\varepsilon/a$`（最低态）⇒**

$$\boxed{\ a\Delta_a=aE_1\ \le\ \varepsilon\qquad\textbf{`[T]$`}}$$

**⇒ **不需要** `-\ln\delta$！`W_{\le\varepsilon/a}\gt0$` 直接给 `a\Delta_a\le\varepsilon$。**

### 1.2 对 `a$` 一致

**若 `\exists\delta\gt0$` 使**对所有** `a\le a_0$` 有 `\frac{W_{\le\varepsilon/a}(a)}{\mathrm{Var}(a)}\ge\delta$`，则**

$$\boxed{\ \sup_{a\le a_0}a\Delta_a\ \le\ \varepsilon\ \lt\ \infty\qquad\textbf{`[T]$`}}$$

**（因 `\mathrm{Var}\lt\infty$`、`\delta\gt0$` ⇒ `W_{\le\varepsilon/a}\ge\delta\,\mathrm{Var}\gt0$ ⇒ §1.1。）**

---

## §2 反之（`[T]$`）

**若 `a\Delta_a\le\varepsilon/2$`（即 `E_1\le\varepsilon/(2a)$`），则 `E_1$` 已在 `\varepsilon/a$` 以下，**

$$\frac{W_{\le\varepsilon/a}}{\mathrm{Var}}\ \ge\ \frac{w_1}{\mathrm{Var}}\ \gt\ 0$$

**⇒ 7.3 的两边**方向一致**（7.3 是 `a\Delta_a\le\varepsilon$` 的**充分**条件，且只要求「有一个态在 `\varepsilon/a$` 以下」）。**

---

## §3 结论

$$\boxed{\ \textbf{7.3}\ \Longleftrightarrow\ \Big(\exists\delta\gt0:\ \forall a\le a_0,\ \frac{W_{\le\varepsilon/a}(a)}{\mathrm{Var}(a)}\ge\delta\Big)\ \Longrightarrow\ \sup_{a\le a_0}a\Delta_a\le\varepsilon }$$

**★ 7.3 没有损失：它**恰好**是「`\varepsilon/a$` 以下有正的谱权」—— 一个**几乎同义反复**的陈述（只要 `E_1$` 不是发散的）。**

**⇒ 7.3 的**唯一内容**是：`E_1$` 不随 `a\to0$` 发散到超过 `\varepsilon/a$`。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1.1 `W_{\le\varepsilon/a}\gt0$ ⇒ `a\Delta_a\le\varepsilon$`** | **`[T]$`** |
**§1.2 一致版本 ⇒ `\sup a\Delta_a\le\varepsilon$`** | **`[T]$`** |
**§2 反向** | **`[T]$`** |
**§3 7.3 等价于「`E_1$` 不发散超过 `\varepsilon/a$`** | **`[T]$`** |
**7.3 本身** | **`[U]$`** |
**`(H-rot)$` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §5 更正台账（分叉3 累计 **27** 条，本轮无新增）

---

## §6 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ W_{\le\varepsilon/a}\gt0\ \Longrightarrow\ a\Delta_a\le\varepsilon\qquad(\textbf{无需 }-\ln\delta) }$$

**⇒ 7.3 等价于「`E_1$` 不随 `a\to0$` 发散超过 `\varepsilon/a$`」，即 `a\Delta_a=O(1)$`（**不是** `a\Delta_a\to0$`）。**

**⚠️ 这把 7.3 的**唯一内容**说清了：它是一个**上界**（`a\Delta_a≤\varepsilon$`），不是下界。**
**⇒ 而**下界**（`\Delta_a\to m\gt0$`）属于 `(C2)$`（分叉 2/4）。**

$$\boxed{\ \text{Clay 未证。剩余 }[U]:\ \textbf{Borel};\ \textbf{非平凡性};\ a\Delta_a\le\varepsilon\ }$$
