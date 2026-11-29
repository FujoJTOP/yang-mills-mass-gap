# 分叉4-M · **最终分类（修正版）** —— 只有 2D 是 `[T]`，3D/4D 是 `[C]`

> goal `goal-c6bc4919` · 第 36 轮 · 2026-11-28
> 状态: 汇总（取代 `FORK4M-CONSOLIDATED-CLASSIFICATION` 的 §3–§4 方向）
> 若推翻某结论：**修正** `R229`/`R230`/`R231` 的论证方向（见 `R232`）

---

## §1 `[T]$ 关键的次序事实

**`[T]$ `(I3f)$` 的极限次序：`\lim_{a\to0}\lim_{L\to\infty}$`（`CLAUDE.md` R40）⇒ **先 `L\to\infty$`**。**

**`[T]$ 而**有限体积的弦能** `L\sigma$` 在 `L\to\infty$` 时**发散** ⇒ 它**不是**质量隙的上界。**

$$\boxed{\ \textbf{变分界 }m\le L\sigma\ \textbf{是有限 }L\ \textbf{的陈述};\quad \lim_{L\to\infty}L\sigma=\infty\ \textbf{⇒ 在热力学极限下无信息}\ }$$

**`[T]$ ⇒ 把「有限体积弦能」当成「质量隙上界」是**概念错误**。**

---

## §2 `[T]$ 2D `Z₂$`：唯一有解析结论的维数

**`[T]$ R216 精确：`m(L)=L\sigma$`，`\sigma=-\ln\tanh\beta$`。**

**`[T]$ 热力学极限（`L\to\infty$`，`\beta$` 固定）：**

$$m(L)=L\sigma\ \xrightarrow{L\to\infty}\ \infty\ \Longrightarrow\ \frac{m}{\sqrt\sigma}\ \xrightarrow{L\to\infty}\ \infty$$

**`[T]$ ⇒ **2D `Z₂$` 不在 `(I3f)$` 类里**，原因是 `m/\sqrt\sigma\to\infty$`（弦能广延），**不是** `\to0$`。**

**`[T]$ 这是**真正的解析结论**（R216 的 `m=L\sigma$` 是精确式，`L=2..8$` 逐位验证，且 `m$` 为弦能可由精确解直接看出）。**

---

## §3 `[C]$ 3D / 4D：只有数值

**`[C]$ 3D（`R226`/`R228`）：`m(L)\in[0.038,0.082]$`（`2\times1,2\times2,2\times3$`，`O(1)$、不衰减）；`m/(2\sigma)\in(0,1]$` 单调降到 `0$`（两个切片）。**

**`[C]$ ⇒ 若 `m(\infty)\gt0$` 有限且 `\sigma\sim2e^{-2\beta}$`，则 `m/\sqrt\sigma\sim e^{-\beta}\to0$`。**

**`[C]$ ⇒ 3D 的「`m/\sqrt\sigma\to0$`」是**数值推断**，不是解析（R230 的解析论证已在 `R232` 撤回）。**

**`[C]$ 4D `Z₂$`（`R227`）：`m/\sqrt\tau = 18.72, 5.470, 0.4287, 0.02113$` ⇒ `\to0$`（数值）。**

---

## §4 `[T]$ 修正后的分类表

| 模型 | `m/\sqrt\sigma$` | 状态 |
|---|---|---|
| **2D `Z₂$`** | **`\to\infty$`**（弦能广延） | **`[T]$` 精确** |
| 3D `Z₂$` | `\to0$`（若 `m(\infty)$` 有限） | `[C]$` 数值 |
| 4D `Z₂$` | `\to0$` | `[C]$` 数值 |
| **4D SU(2)** | **`3.781(23)$`** | `[C]$` 外部 |

**`[T]$ ⇒ **只有一个维数（2D）有解析的排除**；3D/4D 的排除是数值的。**

**`[T]$ ⇒ 类 `E$` 的刻画 `(i)\wedge(ii)$`（R224）**仍是结构性的**，但它的 3D 那一行的「`m/\sqrt\sigma\to0$`」现在标 `[C]$`。**

---

## §5 `[T]$ 会话内的概念错误清单（新增第 5 条）

| # | 错误 | 更正 |
|---|---|---|
| 1 | `moveaxis`+`reshape`（视图 C-序） | `tensordot` |
| 2 | 时间型 plaquette 漏 `V(x,y)$` | 加回 |
| 3 | `sx$` 只取 `x=0$` | 取 `2L_y$` |
| 4 | 键去重 + 几何混用 | 同一算子 |
| **5** | **把有限体积弦能当质量隙上界（极限次序）** | **`L\sigma\to\infty$` ⇒ 无用** |

---

## §6 距离 Clay

**`[T]$（本轮净，**修正后的最终分类**）：**

$$\boxed{\ \textbf{2D}: m/\sqrt\sigma\to\infty\ (\textbf{精确});\quad \textbf{3D/4D}: \to0\ (\textbf{数值});\quad \textbf{4D SU(2)}: 3.781(23) }$$

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$
