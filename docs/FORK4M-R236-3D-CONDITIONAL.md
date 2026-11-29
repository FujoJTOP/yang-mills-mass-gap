# 分叉4-M · 第 39 轮：3D 的排除是 `[C]$` **条件性**的（`m(\infty)\gt0\Rightarrow m/\sqrt\sigma\to\infty$`）

> goal `goal-c6bc4919` · 第 39 轮 · 2026-11-28
> 状态: `[T]`（`\sigma\to0$` 的部分）+ `[C]$`（条件性排除）· 前置: `FORK4M-R235`
> 若推翻某结论：无（**精化** R233 的 3D 行）

---

## §1 `[T]$ `\sigma_{3D}\to0$` 仍成立（与极限次序无关）

**`[T]$ 对偶：`\sigma_{3D}(\beta)=M_{\rm Ising}(\beta^*)$`，`\beta^*=-{\textstyle\frac12}\ln\tanh\beta$`。**

**`[T]$ 高温展开：`M(K)\le3K+O(K^3)$` 当 `K\to0$`。**

**`[T]$ `\beta\to\infty$` ⇒ `\tanh\beta\to1$` ⇒ `\beta^*\to0$` ⇒ `\sigma\le3\beta^*\to0$`。**

$$\boxed{\ \sigma_{3D}(\beta)\to0\quad([T],\ \textbf{不依赖极限次序})\ }$$

**`[T]$ 这与 R232 的更正**不冲突**：R232 说的是「`m\le L\sigma$` 在 `L\to\infty$` 时无用」；本节说的是**另一个量** `\sigma$` 的 `\beta$`-行为。**

---

## §2 `[C]$` 条件性排除

**`[C]$ 若 `m(\infty)\gt0$` 且 `\sigma\to0$` ⇒ `m/\sqrt\sigma\to\infty$` ⇒ 3D `Z₂$` **不在**类里。**

**`[C]$ 但 `m(\infty)\gt0$` 的数值依据只在 `\beta\le0.8$`（R235：比值 `\sim1$`）；`\beta\ge0.9$` 未收敛。**

$$\boxed{\ \textbf{3D 的排除是 }[C]\textbf{ 条件性}:\quad m(\infty)\gt0\ \Longrightarrow\ m/\sqrt\sigma\to\infty\ }$$

**`[T]$ ⇒ 与 2D 的区别：2D 的 `m=L\sigma\to\infty$` 是**精确**的（`[T]$`）；3D 的 `m(\infty)\gt0$` 是**数值推测**。**

---

## §3 `[T]$ 三个维数的最终状态

| 模型 | `m/\sqrt\sigma$` | 依据 |
|---|---|---|
| **2D `Z₂$`** | **`\to\infty$**（`L\to\infty$`、`\beta$` 固定） | **`[T]$` 精确**（`m=L\sigma$`） |
| 3D `Z₂$` | `\to\infty$`（若 `m(\infty)\gt0$`） | **`[C]$` 条件性**（`\sigma\to0$` 是 `[T]$`；`m(\infty)\gt0$` 是数值） |
| 4D `Z₂$` | `\to\infty$`（若 `m(\infty)\gt0$`）或 `0$` | `[C]$` 条件性 |
| **4D SU(2)** | **`3.781(23)$** | `[C]$` 外部 |

**`[T]$ ⇒ **只有 2D 是完全 `[T]$` 的**。**

---

## §4 距离 Clay

**`[T]$`+`[C]$`（本轮净，精化）：**

$$\boxed{\ \sigma_{3D}\to0\ ([T]);\quad m(\infty)\gt0\Rightarrow m/\sqrt\sigma\to\infty\ ([C]);\quad \textbf{只有 2D 完全 }[T] }$$

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$
