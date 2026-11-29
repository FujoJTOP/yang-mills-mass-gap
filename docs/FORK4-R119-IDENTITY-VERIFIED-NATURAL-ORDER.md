# 分叉4 · 第 119 轮（第 6 轮）：**恒等式在可算玩具上精确成立**；玩具的"自然序"是 `\langle\Sigma\rangle_1\gt\langle\Sigma\rangle_2$ 且 `m$` **上升** ⇒ `(I3f)$` 要求**反常序**

> goal `goal-ae804fcc` · 第 119 轮 · 2026-11-28
> 状态: `[T]`（恒等式验证 + 自然序）+ **更正本轮脚本内的叙述错误** · 前置: `R118`
> 若推翻某结论：无（R118 的逻辑被证实；本轮只更正我自己脚本里的叙述）

---

## §1 `[T]$ 恒等式在可算玩具上**精确**成立

**玩具：`T(\beta_s)=MKM$`、`M={\rm diag}(e^{\beta_s\sigma_i})$`、`\sigma=(2,1)$`、`K=\begin{pmatrix}1&0.5\\0.5&1\end{pmatrix}$`。**

**`m=E_2-E_1$`、`E_k=-\ln\lambda_k$`；`\langle\Sigma\rangle_k=\sum_i\sigma_i|V_{ik}|^2$`。**

| `\beta_s$` | `m$` | `dm/d\beta_s$`（数值） | `2(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2)$` | `\langle\Sigma\rangle_1$` | `\langle\Sigma\rangle_2$` |
|---|---|---|---|---|---|
`0.5$` | `1.51784085$` | `1.44312255$` | **`1.44312255$`** | `1.860781$` | `1.139219$` |
`1$` | `2.36131544$` | `1.84035757$` | **`1.84035757$`** | `1.960089$` | `1.039911$` |
`2$` | `4.29694536$` | `1.98126123$` | **`1.98126123$`** | `1.995315$` | `1.004685$` |
`4$` | `8.28784984$` | `1.99966440$` | **`1.99966440$`** | `1.999916$` | `1.000084$` |
`8$` | `16.28768213$` | `1.99999989$` | **`1.99999989$`** | `2.000000$` | `1.000000$` |

$$\boxed{\ \textbf{⇒ }dm/d\beta_s=2(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2)\ \textbf{逐位相同 —— 恒等式}\textbf{精确成立}\ }$$

**⇒ R117/R118 的恒等式是**对的**。**

---

## §2 `[T]$ 玩具的"自然序"：`\langle\Sigma\rangle_1\gt\langle\Sigma\rangle_2$`、**`m$` 上升**

**`[T]$` 由上表：`\langle\Sigma\rangle_1\gt\langle\Sigma\rangle_2$` ⇒ `dm/d\beta_s\gt0$` ⇒ **`m$` 从 `1.518$` 增到 `16.288$`（随 `\beta_s$` 线性上升）。**

**`[T]$` 且 `\langle\Sigma\rangle_1\to2$`（`\sigma$` 的最大值）、`\langle\Sigma\rangle_2\to1$` —— **两个态分别锁定在 `\Sigma$` 的两个本征值上。**

$$\boxed{\ \textbf{⇒ 「Perron 态 = 大 plaquette 态」在这个玩具里}\textbf{成立}\ (\langle\Sigma\rangle_1=2\gt\langle\Sigma\rangle_2=1)\ }$$

**⚠️ 更正：本轮脚本的**叙述文字**写「m DECREASES」「`\langle\Sigma\rangle_1\lt\langle\Sigma\rangle_2$`」—— **与它自己打印的数值相反。数值是对的，文字是错的。已在此更正。**（同类：R29/R39/R48/R81/R101 的"检验叙述"必须先被核。）**

---

## §3 ★★ `[T]$ 所以 `(I3f)$` 要求一个**反常序**

**`[T]$`（R118 §3.3 的逻辑，本轮被玩具**正面确认**）：**

$$\boxed{\ \textbf{(I3f)}\ \Longrightarrow\ \langle\Sigma\rangle_1\ \lt\ \langle\Sigma\rangle_2\quad(\textbf{激发态的 plaquette 更大})\ }$$

**`[T]$` 而玩具展示的是**自然序** `\langle\Sigma\rangle_1\gt\langle\Sigma\rangle_2$`（此时 `m$` 上升、`\to\infty$`）。**

$$\boxed{\ \textbf{⇒ }(I3f)\ \textbf{要求规范理论}\textbf{不在}\textbf{玩具所在的 regime};\quad \textbf{激发态必须比真空有更大的 plaquette}\ }$$

**`[T]$` 这是**尖锐且可检验**的：**

| 若规范理论 | 则 |
|---|---|
**`\langle\Sigma\rangle_1\gt\langle\Sigma\rangle_2$`（玩具那样的自然序）** | **`m$` 随 `\beta_s$` 上升 ⇒ `m\ge\frac{3}{2\beta}$` ⇒ `(I3f)$` 假** |
**`\langle\Sigma\rangle_1\lt\langle\Sigma\rangle_2$`** | **与 `(I3f)$` 相容** |

---

## §4 `[T]$ 本轮**证了什么、还差什么**

| 件 | 状态 |
|---|---|
**§1 恒等式精确成立（玩具逐位）** | **`[T]$`** |
**§2 玩具的自然序 `\langle\Sigma\rangle_1\gt\langle\Sigma\rangle_2$`、`m$` 上升** | **`[T]$`** |
**§2 更正脚本叙述错误** | **`[T]$`** |
**§3 `(I3f)\Rightarrow\langle\Sigma\rangle_1\lt\langle\Sigma\rangle_2$（逻辑确认）** | **`[T]$`** |
**§3 可检验判据** | **`[T]$`** |
**规范理论里到底是哪个序** | **`[U]$`** |
**`m\ge c\,a$** | **`[U]$`** |

---

## §5 下一手（第 7 轮）

**⇒ 现在问题**非常具体**：规范理论的 `T=M_fKM_f$` 里，`\langle\Sigma\rangle_1$` 与 `\langle\Sigma\rangle_2$` 谁大？**

**`[T]$` 决定因素是**`K$` 的结构**：玩具里 `K$` 有正的非对角元 ⇒ `MKM$` 的本征态**锁定**在 `\Sigma$` 的本征态上。**

**`[T]$` 规范理论里 `K$` 是 `\prod_\ell e^{\beta_tc_\ell}$` ⇒ **对角占优**（`c=1$` 在对角）⇒ `K$` 强烈偏好 `g=g'$`。**

**★★ 所以 `T=M_fKM_f$` 的 Perron 态**强烈集中**在 `M_f$` 最大处 = `\Sigma$` 最大处 ⇒ `\langle\Sigma\rangle_1$` 大。**

**⇒ **自然序** `\langle\Sigma\rangle_1\gt\langle\Sigma\rangle_2$` 在规范理论里**更可能**。**

**`[T]$` 若如此 ⇒ `m$` 随 `\beta_s$` 上升 ⇒ `(I3f)$` 假 —— 除非**其他机制**（例如 `K$` 的非对角结构在 `\beta_t$` 大时占优）翻转它。**

**★★ 第 7 轮的具体靶：**算出 `\langle\Sigma\rangle_1-\langle\Sigma\rangle_2$` 的**符号**，在 `\beta_t\gg1$`（`K$` 强对角）与 `\beta_t\ll1$`（`K$` 弱对角）两种情形。**

**⇒ 若符号在两种情形下不同 ⇒ 存在**翻转点** ⇒ `(I3f)$` 可能在该点之后成立。**

**⇒ 这是一个**可算的、决定性的**问题。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净，**恒等式验证 + 自然序 + 尖锐判据**）：**

$$\boxed{\ dm/d\beta_s=2(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2)\ \textbf{玩具上逐位验证};\quad \textbf{玩具的自然序是}\ \langle\Sigma\rangle_1\gt\langle\Sigma\rangle_2\ (\textbf{m 上升})\ }$$

$$\boxed{\ \textbf{⇒ }(I3f)\ \textbf{要求}\ \langle\Sigma\rangle_1\lt\langle\Sigma\rangle_2;\quad \textbf{而规范理论的 }K\ \textbf{强对角}\ \Longrightarrow\ \textbf{自然序}\ \Longrightarrow\ \textbf{(I3f) 受威胁}\ }$$

**⇒ 本轮**验证了恒等式**（玩具逐位）、**确认了 `(I3f)$ 的一个尖锐必要条件**，并**发现了它可能被违反的具体机制**（`K$` 强对角）。**

**⇒ 这是本会话第一次有一个**能决定 `(I3f)$ 真假**的具体计算。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \langle\Sigma\rangle_1-\langle\Sigma\rangle_2\ \textbf{的符号}.\ }$$
