# 分叉4-M · 第 33 轮：★★★ **3D `Z₂$` 的 `m/\sqrt\sigma\to0$` 也是解析的**（变分 + 对偶 + 高温柔性界）

> goal `goal-c6bc4919` · 第 33 轮 · 2026-11-28
> 状态: `[T]`（**一条解析定理链**）· 前置: `FORK4M-R229`
> 若推翻某结论：无（**把 3D 的条件性结论变成解析**）

---

## §1 `[T]$ 三个环节

**`[T]$ (a) 变分上界**：取「绕最短方向的通量弦」为试探态 ⇒

$$m\ \le\ L_{\min}\cdot\sigma$$

**`[T]$ (b) 对偶字典**：3D `Z₂$` 规范 ⤬ 3D Ising，`\beta^*=-{\textstyle\frac12}\ln\tanh\beta$`；`\sigma_{\rm gauge}\leftrightarrow M_{\rm Ising}(\beta^*)$`。**

**`[T]$ (c) 高温界**：3D Ising 的磁化在 `K\to0$` 时 `M(K)\le3K+O(K^3)$`（高温展开首项）。**

---

## §2 `[T]$ 结论

**`[T]$ 由 (b)+(c)：`\sigma(\beta)=M(\beta^*)\le3\beta^*={\textstyle\frac32}(-\ln\tanh\beta)$。**

**`[T]$ `-\ln\tanh\beta\to0$` 当 `\beta\to\infty$`（`\tanh\beta\to1$`）⇒ **`\sigma\to0$`**。**

**`[T]$ 由 (a)：**

$$\frac{m}{\sqrt\sigma}\ \le\ L_{\min}\sqrt\sigma\ \le\ L_{\min}\sqrt{3\beta^*}\ \xrightarrow{\beta\to\infty}\ 0$$

$$\boxed{\ \boxed{\ 3D\ Z_2:\ \frac{m}{\sqrt\sigma}\to0\quad(\textbf{解析};\ \textbf{不依赖数值}) }\ }$$

---

## §3 `[T]$ 与 R228/R229 的关系

**`[T]$ R229：2D 用**精确** `\sigma=-\ln\tanh\beta$` ⇒ 解析。**

**`[T]$ 本轮：3D 用**对偶 + 高温展开**（不需要 `\sigma$` 的精确式）⇒ 也是解析。**

**`[T]$ ⇒ **2D 与 3D 的 `(I3f)$` 违反都是解析证明的**；数值（R216、R226、R228）现在是对解析结论的**印证**，不是依据。**

---

## §4 `[T]$ 与 4D `Z₂$` 的区别

**`[T]$ 4D `Z₂$` 的 `\sigma\leftrightarrow M$` 同样成立（4D 自对偶），但 **4D `Z₂$` 有相变**（`\beta_c$`）：`\beta\gt\beta_c$` 时 `\sigma=0$`（去禁闭）。**

**`[T]$ 对 `\beta\lt\beta_c$`：`\beta^*\gt\beta^*_c$` ⇒ 对偶 Ising 在**有序相** ⇒ `M\gt0$`，高温展开**不适用**。**

**`[T]$ ⇒ 4D 的 `\sigma\to0$` **不能**用高温柔性界证明；需 `\beta\to\beta_c^-$` 的**临界**行为（指数 `\beta_{\rm mag}$`）。**

**`[T]$ ⇒ 4D `Z₂$` 的解析结论**仍是 `[U]$`（只有 R227 的数值 `m/\sqrt\tau\to0$`）。**

---

## §5 `[T]$ 汇总：`(I3f)$` 类的**解析**部分

| 模型 | `m/\sqrt\sigma\to0$` | 状态 |
|---|---|---|
| **2D `Z₂$`** | **是** | **`[T]$` 解析**（精确 `\sigma$` + 变分） |
| **3D `Z₂$`** | **是** | **`[T]$` 解析**（对偶 + 高温界 + 变分） |
| 4D `Z₂$` | 是 | `[C]$` 数值 |
| 4D SU(2) | **否**（`3.781(23)$`） | `[C]$` 外部 |

$$\boxed{\ \textbf{2D 与 3D 的 }Z_2\ \textbf{无条件不在 }(I3f)\ \textbf{类里}:\ \textbf{解析}\ }$$

---

## §6 距离 Clay

**`[T]$（本轮净，**解析定理链**）：**

$$\boxed{\ 3D:\ \frac{m}{\sqrt\sigma}\le L_{\min}\sqrt{3\beta^*}\to0\quad(\textbf{解析})}$$

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$

---

## ⚠️ 【已被 R232 作废】

**本文件 §2 的「解析证明」使用了**固定 `L$* 的变分界 `m\le L_{\min}\sigma$`，但 `(I3f)$` 的极限次序是 `\lim_{a\to0}\lim_{L\to\infty}$`（先 `L\to\infty$`），而 `L\sigma\to\infty$` ⇒ **该论证在热力学极限下无信息**。**

**⇒ 本文件的「解析证明」**作废**；2D 的结论（不在类里）保留，但理由改为 `m/\sqrt\sigma\to\infty$`（见 `FORK4M-R232`、`FORK4M-R233`）。**
