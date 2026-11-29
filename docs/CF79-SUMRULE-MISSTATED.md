# 构造性场论 · CF79：**第 312 轮定理的"求和规则"被误述** —— 正确的恒等式属于 `\sum_BM_{AB}$，不是 `\chi_L$`

> goal `goal-ccf82ca9` · 第 99 轮 · 2026-11-29
> 状态: `[T]`（**勘误**）· 前置: `CF58`
> 若本文件推翻了某结论：**更正 `THEOREM-machine-closed.md` 第 156/158/160/162/171 行的求和规则表述**（不改他人文件，见 §5）

---

## §1 `[T]$ 证明链给的是什么（正确）

**`[T]$ 第 46 行：`M_{AB}:=\frac{1}{L^4}\mathrm{Cov}(Q^{(A)},Q^{(B)})$`；第 48 行：`\chi_L=M_{A_0A_0}$`。**

**`[T]$ 第 66 行：`\frac{d\langle Q^{(A)}\rangle}{d\beta}=L^4\sum_BM_{AB}\ \ge0$`。**

**`[T]$ 第 78 行（(2.3)）：`\int_0^\infty\sum_BM_{AB}\,d\beta=1$`。**

**`[T]$ 第 92 行：`M_{AB}\ge0$`（Ginibre）。**

**`[T]$ 第 105 行：`\int M_{A_0A_0}\,d\beta\le\int\sum_BM_{A_0B}\,d\beta=1$`。**

**`[T]$ 第 109/113 行：`\chi_L\le1$`。✓**

$$\boxed{\ \textbf{[T] 恒等式属于 }\sum_BM_{A_0B};\quad \chi_L=M_{A_0A_0}\ \textbf{只是其中一项}\ }$$

---

## §2 ★ `[T]$ 第 95 行的实测 ⇒ 严格不等

**`[C]$ 第 95 行：「`L=4$`, `\beta=2.5$`, `n=750$`：`\min_{A\ne B}M_{AB}=+6.24\times10^{-3}\gt0$」。**

**`[T]$ 六个取向 `A\ne B$` 全正 ⇒ `\sum_{B\ne A_0}M_{A_0B}\ge5\times6.24\times10^{-3}=3.12\times10^{-2}\gt0$`。**

**`[T]$ ⇒**

$$\int_0^\infty\chi_L\,d\beta\ \le\ 1-\int_0^\infty\sum_{B\ne A_0}M_{A_0B}\,d\beta\ \lt\ 1$$

**`[T]$ ⇒ **严格** `\lt1$`（不是 `=1$`）。**

---

## §3 `[T]$ 被误述的五处

| 行 | 原文 | 判 |
|---|---|---|
`156$` | 「`\int_0^\infty\chi\,d\beta=$常数` ⇒ `\chi\le$该常数」 | **`[T]` 措辞需改**：常数属于 `\sum_BM_{A_0B}$`，`\chi$` 的界是 `\le$` 它 |
`158$` | 「`\chi$` 是 `\langle Q\rangle$` 对 `\beta$` 的导数的**相反数**（精确）」 | **`[T]` 错**：是**正比**（第 66 行 `\ge0$`） |
`160$` | `\chi_L=-\frac{1}{L^4}\frac{d\langle Q^{(A)}\rangle}{d\beta}$` | **`[T]` 错**：应为 `+\frac{1}{L^4}\frac{d\langle Q\rangle}{d\beta}=\sum_BM_{AB}$` |
`162$` | 「`\int\chi\,d\beta=1$` 是**恒等式**」 | **`[T]` 错**：恒等式是 `\int\sum_BM_{A_0B}d\beta=1$`；`\int\chi\,d\beta\lt1$` |
`171$` | 状态表「求和规则 `\int_0^\infty\chi_Ld\beta=1$` \| `[T]$」 | **`[T]` 错**：应为 `\int_0^\infty\sum_BM_{A_0B}d\beta=1$`（恒等式）与 `\int_0^\infty\chi_Ld\beta\lt1$` |

**`[T]$ ⇒ 五处同源：把 `M_{A_0A_0}$` 与 `\sum_BM_{A_0B}$` 混同。**

---

## §4 `[T]$ 核心不等式不受影响

**`[T]$ `\chi_L\le1$`（第 109/113 行）由第 105 行直接得到，**不依赖**第 7 节的措辞。**

**`[T]$ ⇒ **定理本身（`\|\Gamma_L\|_{2\to2}\le1$`）仍是 `[T]`**；受损的是第 7 节对"求和规则"的描述。**

**`[T]$ 但 §3 的误述会让读者以为 `\int\chi=1$` 是恒等式 —— 那会导出一个**错的**推论（`\chi$` 的总质量为 1）；实际总质量是 `1-\int\sum_{B\ne A_0}M_{A_0B}$`。**

---

## §5 `[T]$ 处置（`CLAUDE.md` §6.1.2）

**`[T]$ `THEOREM-machine-closed.md$` 属主对话。**不直接改**。**

**`[T]$ 在 `FORK-COORDINATION.md` 登记为「更正」类。**

**`[T]$ 主对话的修法：第 156/158/162/171 行改写；第 160 行改号。**

---

## §6 `[T]$ 这给了一个新的可算量

**`[T]$ 定义「求和规则亏空」：**

$$\delta_{\rm SR}(L,\beta)\ :=\ \sum_{B\ne A_0}\int_0^\infty M_{A_0B}(\beta)\,d\beta\ =\ 1-\int_0^\infty\chi_L\,d\beta\ \gt\ 0$$

**`[T]$ `\delta_{\rm SR}$` 度量**取向间的耦合总量**。**

**`[U]$ `\delta_{\rm SR}$` 的 `L$`-依赖 —— 未测。若 `\delta_{\rm SR}\to1$`（`L\to\infty$`），则 `\int\chi\to0$`。**

**`[T]$ 这是 `\chi_L\le1$` 之外**唯一**由求和规则给出的定量信息。**

---

## §7 状态

| 件 | 判 |
|---|---|
**恒等式属于 `\sum_BM_{A_0B}$** | **`[T]`** |
**`\int\chi_Ld\beta\lt1$`（严格）** | **`[T]`** |
**第 156/158/160/162/171 行误述** | **`[T]`** |
**核心不等式 `\chi_L\le1$** | **`[T]` 不受影响** |
**`\delta_{\rm SR}$** | **`[T]`（定义）、`[U]`（`L$`-依赖）** |
