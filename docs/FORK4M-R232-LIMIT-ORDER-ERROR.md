# 分叉4-M · 第 35 轮：★★★ **极限次序错** —— R229/R231 的证明用了 `L$` 固定，那不是 `(I3f)$` 的次序

> goal `goal-c6bc4919` · 第 35 轮 · 2026-11-28
> 状态: `[T]`（**一处重大更正**）· 前置: `FORK4M-R231`（§2–§4 需修正）
> 若推翻某结论：**修正** `FORK4M-R229`、`FORK4M-R230`、`FORK4M-R231` 的**论证方向**（结论「不在类里」保留）

---

## §1 `[T]$ 错误

**`[T]$ R229/R230/R231 用了 `m\le L_{\min}\sigma$` 且**固定 `L_{\min}$`**，然后令 `\beta\to\infty$` ⇒ `\sigma\to0$` ⇒ `m/\sqrt\sigma\to0$`。**

**`[T]$ 但 `(I3f)$` 的极限次序是 `\lim_{a\to0}\lim_{L\to\infty}`（`CLAUDE.md` R40）⇒ **先 `L\to\infty$`**。**

**`[T]$ 而在 `L\to\infty$` 时（`\beta$` 固定）：**

$$m(L)\ =\ L\,\sigma\ \xrightarrow{L\to\infty}\ \infty\qquad(\text{2D }Z_2,\ \textbf{R216 精确})$$

$$\boxed{\ \frac{m}{\sqrt\sigma}\ \xrightarrow{L\to\infty}\ \infty\ \ne\ 0\ }$$

**`[T]$ ⇒ **在正确的次序下，2D `Z₂$` 的比值是 `\infty$`，不是 `0$**。**

---

## §2 `[T]$ 结论**仍成立**，但理由反了

**`[T]$ R229/R231 的结论「2D `Z₂$` 不在 `(I3f)$` 类里」**仍然正确** —— 但原因是 `m/\sqrt\sigma\to\infty$`（弦能广延），**不是** `\to0$`。**

**`[T]$ 同样，3D 的 `m\le\min(L_x,L_y)\sigma$` 在 `L\to\infty$` 时 `\min\to\infty$` ⇒ `m$` 无上界 ⇒ 该不等式**在该次序下是空的**。**

**`[T]$ ⇒ R230 的 3D「解析证明」**失效**（不等号方向无用）。**

**`[T]$ ⇒ 3D 的 `m/\sqrt\sigma$` 行为**回到 `[C]$`（R226/R228 的数值：`m/(2\sigma)\in(0,1]$` 单调降 ⇒ `m/\sqrt\sigma\sim e^{-3\beta}\to0$`）。**

---

## §3 `[T]$ 正确的表述（保留的部分）

**`[T]$ **有限体积**的陈述成立：固定 `L$`、`\beta\to\infty$` 时 `m(L)=L\sigma\to0$`（2D 精确）。**

**`[T]$ **热力学极限**的陈述：固定 `\beta$`、`L\to\infty$` 时 `m(L)=L\sigma\to\infty$`（2D 精确）。**

**`[T]$ `(I3f)$` 要的是「先 `L\to\infty$` 再 `\beta$`（`a\to0$`）」，而 2D 在那个次序下给 `\infty$`。**

**`[T]$ ⇒ 2D 的排除是 `\infty$` 侧的，不是 `0$` 侧的。**

---

## §4 `[T]$ 3D/4D 怎么办（没有正确次序下的解析结论）

**`[T]$ 3D：`m(L)$` 的上界 `\le\min(L_x,L_y)\sigma$` 在 `L\to\infty$` 时无用；`m(L)$` 的行为只有数值（`2\times1,2\times2,2\times3$`：`0.038, 0.082, 0.050$`，`O(1)$`）。**

**`[T]$ ⇒ 3D 的 `m(\infty)$` 有限还是 0，**未定**。**

**`[T]$ 4D `Z₂$`：连续极限在 `\beta_c$`，那里 `\sigma\to0$`；若 `m(\infty)$` 有限且 `\sigma\to0$`，则 `m/\sqrt\sigma\to\infty$`。**

**`[T]$ ⇒ 4D `Z₂$` 的排除也是 `\infty$` 侧的（若 `m(\infty)\gt0$`）。**

---

## §5 `[T]$ 教训

**`[T]$ 变分上界 `m\le L\sigma$` 是**有限 `L$**的陈述。在热力学极限下 `L\sigma\to\infty$` ⇒ **上界无信息**。**

**`[T]$ 要得到 `m(\infty)$` 的**上界**，需要一个**广延**的试探态（能量 `\propto L^d$`）与 `m$` 比较 —— 那是**面积律**方向，不是质量隙。**

**`[T]$ ⇒ 本会话之前把「有限体积弦能」当成「质量隙上界」是**概念错误**（`L$` 与 `\beta$` 的次序）。**

---

## §6 距离 Clay

**`[T]$（本轮净，**重大更正**）：**

$$\boxed{\ \text{极限次序错};\quad 2D\ Z_2\ \notin\ \textbf{类因 }m/\sqrt\sigma\to\infty\ \textbf{（非 }0\textbf{）};\quad 3D\ \textbf{的解析证明失效}}$$

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$
