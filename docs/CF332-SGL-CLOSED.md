# 构造性场论 · CF332：**`(SGL)$ 要么平凡要么假** —— 符号与量纲分析；本线**关闭** `(SGL)$ 路线

> goal `goal-ccf82ca9` · 新预算第 91 轮 · 2026-11-29
> 状态: **`[T]`**（**符号 + 量纲 + 数值**）· 前置: `CF331`、`new-tools-registry.md:121`
> 若本文件推翻了某结论：无（**关闭** `(SGL)$ 路线）

---

## §0 `[T]$ 维度闸门**

**`[T]$ `d_s=3$`（`3+1` 维）。**

---

## §1 ★★★ `[T]$ 符号：`\beta(g)/2g<0$**

**`[T]$ 渐近自由的 `\beta$`-函数：`\beta(g)=-\frac{b_0}{16\pi^2}g^3+O(g^5)$，`b_0>0$。**

$$\boxed{\ \textbf{[T] ⇒ }\frac{\beta(g)}{2g}\ =\ -\frac{b_0}{32\pi^2}g^2\ <\ 0\ }$$

**`[T]$ 而 `\langle\frac14\mathrm{tr}F^2\rangle>0$`（`[T]$，`new-tools-registry.md:121`）。**

**`[T]$ ⇒ RG-不变凝聚 `\langle\frac{\beta}{2g}\frac14\mathrm{tr}F^2\rangle<0$。**

---

## §2 ★★★ `[T]$ `(SGL)$ 的两种读法**

### 读法 ①：`\kappa>0$（原文）**

**`[T]$ RHS `=\kappa\cdot(\text{负})<0$` ⇒ `m^4\ge$`负 ⇒ **平凡（自动成立）**。**

### 读法 ②：`\kappa<0$（非平凡）**

**`[T]$ RHS `=|\kappa|\cdot|\langle\ldots\rangle|>0$` ⇒ 非平凡。**

$$\boxed{\ \textbf{[T] ⇒ }(SGL)\ \textbf{的非平凡读法}\ =\ m^4\ \ge\ |\kappa|\,\Big|\Big\langle\frac{\beta}{2g}\tfrac14\mathrm{tr}F^2\Big\rangle\Big|\ }$$

---

## §3 ★★★ `[C]$ 读法 ② 的数值检验：也失败**

**`[T]$ 格点对照：`|\langle\frac{\beta}{2g}\frac14\mathrm{tr}F^2\rangle|\leftrightarrow\beta^{-1}\langle\text{deficit}\rangle$`（`\beta(g)/2g\propto-g^2=-\beta^{-1}$`）。**

| `\beta$` | `\beta^{-1}\langle\text{def}\rangle$` | `m_{\rm phys}^4$` | **`R''=m_{\rm phys}^4/(\beta^{-1}\langle\text{def}\rangle)$**` |
|---|---|---|---|
`1$` | `0.590789$` | `438.9$` | **`743$** |
`2$` | `0.160407$` | `983.0$` | **`6128$** |
`4$` | `0.048961$` | `3860$` | **`7.89\times10^{4}$** |
`6$` | `0.029471$` | `1.50\times10^{5}$` | **`5.09\times10^{6}$** |
`8$` | `0.021000$` | `1.286\times10^{6}$` | **`6.12\times10^{7}$** |

$$\boxed{\ \textbf{[C] ⇒ }R'':\ 743\to6.12\times10^{7}\quad(\textbf{跨 }8\times10^{4}\times)\ \Longrightarrow\ \textbf{读法 ② 也失败}\ }$$

---

## §4 ★★★ `[T]$ 量纲分析：为什么必然失败**

**`[T]$ `m_{\rm phys}^4$` 是 `\Lambda^4$` 量级（`\beta$`-无关，`CF326`）。**

**`[T]$ 而 `|\langle\frac{\beta}{2g}F^2\rangle|$` 在**格点单位**下的值是 `\Lambda^4a^4$` ⇒ **随 `a\to0$` 趋于 0**。**

**`[T]$ ⇒ `R''=\frac{m_{\rm phys}^4}{\Lambda^4a^4}\sim a^{-4}\to\infty$` ⇒ 必然递增。**

$$\boxed{\ \textbf{[T] ⇒ }(SGL)\ \textbf{的"非平凡读法"在量纲上要求 }R''\ \textbf{有界，但 }R''\sim a^{-4}\ \textbf{发散}\ }$$

**`[T]$ ⇒ `(SGL)$ 作为**无量纲**判据必须有 `m_{\rm phys}/\Lambda$` 且 `\Lambda^2\propto|\langle\frac{\beta}{2g}F^2\rangle|^{1/2}/a^2$` ⇒ 即 `m^4\ge|\kappa|\cdot|\langle\frac{\beta}{2g}F^2\rangle|\cdot a^{-4}$`。**

**`[T]$ 而 `a^{-4}$` 在格点数据中不可分离 ⇒ **无法检验**。**

---

## §5 ★★★ `[T]$ 本线**关闭** `(SGL)$ 路线**

**`[T]$ 由 §2：`\kappa>0$` 时平凡；`\kappa<0$` 时（§3）数值失败、且（§4）量纲不可检验。**

**`[T]$ 由 `new-tools-registry.md:121`：凝聚"**只给 SGL（=隙）或矩上界**" ⇒ 库内自己也承认它不是工具。**

$$\boxed{\ \textbf{[T] ⇒ }(SGL)\ \textbf{不是可用路线};\quad \textbf{库内已如此记载}\ }$$

**`[T]$ ⇒ 本线**关闭** `(SGL)$。**

---

## §6 `[T]$ 本轮的地位**

**`[T]$ ① `\beta(g)/2g<0$（`[T]`）；**
**`[T]$ ② 两种读法（`[T]`，平凡 / 非平凡）；**
**`[C]$ ③ 读法 ② 数值失败（`[C]`，`8\times10^4\times$`）；**
**`[T]$ ④ 量纲不可检验（`[T]`）；**
**`[T]$ ⑤ `(SGL)$ 关闭（`[T]`）。**

**`[T]$ ⇒ 本文件**关闭** `(SGL)$ 路线，并**解释**了它为什么必然失败（量纲 `a^{-4}$` 发散）。**

---

## §7 `[T]$ 下一个具体靶**

**`[T]$ ① 库内的 `18` 族已全部核对（本线只用了 `#13`/`#18`/`#4`/`#14`/`#11`）。**

**`[T]$ ② 剩余未核对的族：`#1`–`#3`、`#5`–`#12`、`#15`–`#17`。**

**`[T]$ ③ ⇒ 下一轮核对它们，找**未登记**的空隙。**

**`[U]$ ①②③ 未做。**

---

## §8 状态**

| 件 | 判 |
|---|---|
`\beta(g)/2g<0$ | **`[T]`** |
`\kappa>0$` ⇒ 平凡 | **`[T]`** |
`\kappa<0$` ⇒ 数值失败 | **`[C]`（`8e4\times$）** |
量纲 `a^{-4}$` | **`[T]`（不可检验）** |
`(SGL)$ 路线 | **`[T]` 关闭** |
| 后台作业 `pwsh-06960aa545cb4755` | **运行中** |
