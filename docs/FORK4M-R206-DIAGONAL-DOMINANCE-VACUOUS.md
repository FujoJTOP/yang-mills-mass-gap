# 分叉4-M · 第 8 轮：**对角占优界恒为负** —— 且它的比 `\beta_s$`-盲

> goal `goal-c6bc4919` · 第 8 轮 · 2026-11-28
> 状态: `[T]`（四条）· 前置: `FORK4M-R205`
> 若推翻某结论：无

---

## §1 `[T]$ 结构事实（精确）

**`[T]$ `T=M_fKM_f$` 与 `M_f^2K$` **相似**（经 `M_f$`）⇒ 谱相同。**

**`[T]$ `K$` 的行和与 `l$` 无关：**

$$\sum_m e^{\beta_t C(l,m)}\ =\ \prod_\ell\big(e^{\beta_t}+e^{-\beta_t}\big)\ =\ (2\cosh\beta_t)^{N}$$

**`[T]$ 拆 `M_f^2K=D+R$`（`D$` 对角、`R$` 非对角）：**

$$D_{\max}=e^{2\beta_sN_p+\beta_tN},\qquad \|R\|_\infty=e^{2\beta_sN_p}\big((2\cosh\beta_t)^N-e^{\beta_tN}\big)$$

$$\boxed{\ \frac{\|R\|_\infty}{D_{\max}}\ =\ \big(1+e^{-2\beta_t}\big)^{N}-1\quad\textbf{——与 }\beta_s\ \textbf{无关}\ }$$

**`[T]$ ⇒ **`M_f$` 在这个比里精确约掉** ⇒ 一切「对角占优」型界都是 `\beta_s$`-盲。**

（同 `FORK4-R157$` 的 Hilbert 射影：`M_f$` 在交叉比里约掉。）

---

## §2 `[T]$ 对角占优界**恒为负** ⇒ 永不成立

**`[T]$ 由 `\lambda_2\le D_{\max}+\|R\|$`、`\lambda_1\ge D_{\max}-\|R\|$`：**

$$m\ \ge\ -\ln\frac{1+x}{1-x},\qquad x:=\frac{\|R\|_\infty}{D_{\max}}\gt0$$

$$\boxed{\ x\gt0\ \Longrightarrow\ \frac{1+x}{1-x}\gt1\ \Longrightarrow\ \textbf{界恒为负}\ }$$

**`[T]$ 数值（`(2,2)$`、`N=8$`、`\beta_s=\beta_t=\beta$`）：**

| `\beta$` | `x=(1+e^{-2\beta})^8-1$` | 粗界 | 精确 `m$` |
|---|---|---|---|
| 0.5 | `11.257$` | `-\infty$` | `4.044\times10^{-1}$` |
| 1.0 | `1.761$` | `-\infty$` | `1.002\times10^{-2}$` |
| 1.5 | `0.475$` | `-1.033$` | `1.947\times10^{-4}$` |
| 2.0 | `0.156$` | `-0.315$` | `3.596\times10^{-6}$` |

$$\boxed{\ \textbf{⇒ 对角占优界在每一处都是负的，永不能认证 }m\gt0\ }$$

---

## §3 `[T]$ 与 R167「紧则空」的关系

**`[T]$ 这是「紧则空」的一个具体实例：`\lambda_2\le D_{\max}+\|R\|$` 恒成立但**永远** ≥ `\lambda_1$`，故无信息。**

**`[T]$ 本轮的**新内容**是 §1 的比 `\beta_s$`-盲 —— 它说明失败**不只是**「界太松」，而是**结构上看不见 `\beta_s$**。**

**`[T]$ ⇒ 任何只用 `K$` 行和（`(2\cosh\beta_t)^N$`）+ `D$` 对角 的论证，都不可能给出 `\beta_s$`-依赖的 `m$` 下界。**

---

## §4 距离 Clay

**`[T]$（本轮净，四条）：**

$$\boxed{\ T\sim M_f^2K;\quad \Sigma_mK_{lm}=(2\cosh\beta_t)^N;\quad \|R\|/D_{\max}\ \text{与}\ \beta_s\ \text{无关};\quad \text{对角占优界恒负}\ }$$

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$
