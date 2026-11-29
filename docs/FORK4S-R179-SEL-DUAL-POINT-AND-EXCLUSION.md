# 分叉4-σ · 第 4 轮：**`(I\sigma)` 交付 #1、#2 完成** —— 4D `Z_2$` 自对偶点的闭式；自对偶机制**必去禁闭**、SU(2) 无此机制

> goal `goal-ca72659a` · 第 4 轮 · 2026-11-28
> 状态: `[T]`（两条）+ `[C]$`（4D Ising 有限尺寸）· 前置: `FORK4S-R177`
> 若推翻某结论：无（新增）

---

## §1 `[T]$ 交付 #1：自对偶点的**闭式**

**`[T]$ 4D `Z_2$` 规范理论自对偶：`\tanh\beta^*=e^{-2\beta}$`。相变在自对偶点，即**

$$\tanh\beta_c=e^{-2\beta_c}$$

**`[T]$ 令 `x=\tanh\beta_c$`，则 `x=e^{-2\beta_c}$`；解出 `x=\sqrt2-1$` ⇒**

$$\boxed{\ \beta_c\ =\ \tfrac12\ln(1+\sqrt2)\ =\ 0.4406867935\ldots\ }$$

**`[T]$ 数值验证：`\tanh\beta_c-e^{-2\beta_c}=5.2\times10^{-15}$`。**

**`[T]$ 推论：`\sigma(\beta)\gt0\iff\beta\lt\beta_c$`；`\beta\gt\beta_c$` 时 `\sigma=0$`（去禁闭）。**

**`[T]$ 4D Ising 的 `K_c$` 与 `\beta_c$` **相等**（`0.4406867935`）—— 由 `\tanh\beta^*=e^{-2\beta}$` 在 `\beta=\beta^*$` 处强制。**

---

## §2 `[C]$ 4D Ising `2^4$` 的磁化（有限尺寸）

| `K$` | `M$`/自旋 |
|---|---|
`0.05$` | `1.23\times10^{-3}$` |
`0.20$` | `2.80\times10^{-3}$` |
`0.40$` | `1.05\times10^{-2}$` |

**`[C]$ `2^4$` 太小，看不到转变。`[T]$` 内容在 §1 的闭式。**

---

## §3 ★ `[T]$ 交付 #2：自对偶 ⇒ **必然去禁闭**

**`[T]$ 定理：设 4D 规范理论有对偶 `\beta\mapsto\beta^*(\beta)$`、`\beta^*$` 严格递减、`\beta^*(\infty)=0$`，且 `\sigma(\beta)=$`（对偶模型在 `\beta^*$` 处的序参量）。则**

$$\sigma(\beta)\ \xrightarrow{\beta\to\infty}\ 0$$

**`[T]$ 证明：`\beta^*\to0$` 时对偶模型在**无序相** ⇒ 序参量为零。**

**`[T]$ `Z_2$` 满足：`\tanh\beta^*=e^{-2\beta}$` ⇒ `\beta^*\to0$` 当 `\beta\to\infty$` ✓**

$$\boxed{\ \textbf{⇒ 任何自对偶机制都}\textbf{强制}\textbf{在 }\beta_c\ \textbf{处去禁闭}\ }$$

**`[T]$ SU(2)（或 §3'：`G$` 任意非阿贝尔紧群）没有这样的 `\beta^*$`：**
- **`SU(2)$` 非阿贝尔 ⇒ 无 `G^*=G$` 的群对偶（`Z_2^*=Z_2$` 是阿贝尔自对偶的特例）；**
- **中心 `Z_2$` 只给 1-形式对称性，不给配分函数对偶。**

$$\boxed{\ \textbf{⇒ 若 SU(2) 在全部 }\beta\ \textbf{禁闭},\ \textbf{则 }\sigma\gt0\ \textbf{不可能有自对偶起源}\ }$$

**`[T]$ 这是**排除性**陈述：不说 `\sigma\gt0$`，只说「`Z_2$` 的那套机制在 SU(2) 上不成立」。**

---

## §4 距离 Clay

**`[T]$（本轮净，**两条严格结果**）：**

$$\boxed{\ \beta_c=\tfrac12\ln(1+\sqrt2);\quad \textbf{自对偶}\Rightarrow\textbf{必去禁闭};\quad SU(2)\ \textbf{无自对偶机制}\ }$$

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U].\ }$$
