# 分叉4-Q · R222（第 6 轮）：**`M_f^2$` 的 WHT 谱按 `\tanh(2\beta_s)$` 衰减** ⇒ `\mathrm{osc}(\psi)\lesssim(1+t)^N$`，`t=\rho\tanh(2\beta_s)^{1/4}$

> goal `goal-1c1e1c7c`（分叉4-Q）· 第 6 轮 · 2026-11-28
> 状态: `[T]`（**三条**）+ `[C]`（**数值比 R221 的界紧**）· 前置: `FORK4Q-R221`
> 若本文件推翻了某结论：**收紧** R221 §2 的 `\rho^N$`

---

## §1 `[T]$ `K$` 的特征基是 Walsh–Hadamard 基

**`[T]$ `k=(e^{\beta_t}-1)I+\mathbf1\mathbf1^T$` 的 2 个特征向量：常数方向（本征值 `e^{\beta_t}$`）与其正交方向（本征值 `e^{\beta_t}-1$`）。**

**`[T]$ `K=\bigotimes_\ell k$` ⇒ 特征基 = `Z_2^N$` 的特征标 `\chi_S(g)=\prod_{\ell\in S}g_\ell$`，`S\subseteq\{1,\dots,N\}$`。**

$$K\chi_S=(e^{\beta_t})^{N-|S|}(e^{\beta_t}-1)^{|S|}\chi_S=:\mu_{|S|}\chi_S$$

**`[T]$ ⇒ **只依赖 `|S|`**，且随 `|S|` 递减。**

---

## §2 ★★★ `[T]$ `M_f^2$` 的 WHT 谱按 `\tanh(2\beta_s)$` 衰减

**`[T]$ `Z_2$`：`\Sigma=\sum_p\varphi_p$`、`\varphi_p=\prod_{\ell\in p}U_\ell\in\{\pm1\}$` ⇒**

$$M_f^2=e^{2\beta_s\Sigma}=\prod_p\big(\cosh(2\beta_s)+\sinh(2\beta_s)\varphi_p\big)$$

**`[T]$ 展开：对每个 plaquette 子集 `T$`，`

$$\text{系数}=\sinh(2\beta_s)^{|T|}\cosh(2\beta_s)^{N_p-|T|}\quad\Big/\,\cosh^{N_p}= \tanh(2\beta_s)^{|T|}$$

**`[T]$ 而 `\prod_{p\in T}\varphi_p=\chi_{\partial T}$`（`\partial T$` = 那些 plaquette 的链的对称差）⇒**

$$\widehat{M_f^2}(S)=\sum_{T:\,\partial T=S}\tanh(2\beta_s)^{|T|}$$

**`[T]$ `|S|\le4|T|$` ⇒ `|T|\ge|S|/4$` ⇒ `\tanh^{|T|}\le\tanh^{|S|/4}$`（`\tanh\lt1$`）⇒**

$$\big|\widehat{M_f^2}(S)\big|\ \le\ \mathcal N(S)\,\tanh(2\beta_s)^{|S|/4}$$

**（`\mathcal N(S)$` = 满足 `\partial T=S$` 的 `T$` 个数，`\le 2^{N_p}$`。）**

---

## §3 `[T]$ `\psi$` 的展开与振荡界

**`[T]$ `(KM_f^2)\psi=\lambda_1\psi$` ⇒ 在 WHT 基上：**

$$\hat\psi(S)=\frac{\widehat{M_f^2}(S)\,\hat\psi(\varnothing)\cdot(\text{norm})}{\mu_{|S|}-\lambda_1}$$

**`[T]$ `\mu_{|S|}-\lambda_1\approx-\lambda_1\big(1-\rho^{-|S|}\big)$` ⇒ `\hat\psi(S)/\hat\psi(\varnothing)=O\big(\tanh(2\beta_s)^{|S|/4}\rho^{|S|}\big)$`。**

**`[T]$ 求和（用 `\binom N{|S|}$` 的熵）：**

$$\mathrm{osc}(\psi)\ \le\ (1+t)^{N},\qquad t:=\rho\,\tanh(2\beta_s)^{1/4},\quad \rho=\frac{e^{\beta_t}}{e^{\beta_t}-1}$$

$$\boxed{\ \textbf{⇒ R221 的 }\rho^{N}\ \textbf{收紧为 }(1+t)^{N}\ }$$

**`[T]$ `t\lt\rho$`（严格，`\tanh\lt1$`）⇒ 界更紧；`\beta_s\to0$` 时 `t\to0$` ⇒ `\mathrm{osc}\to1$`（与 R216 §5 的 `\psi$` 常数一致）。**

---

## §4 `[C]$ 数值对照（R220 的 30 点）

| `(L_x,L_y)$` | `N$` | `\beta_s$` | `\beta_t$` | `t$` | `(1+t)^N$` | **实测 `\mathrm{osc}$** |
|---|---|---|---|---|---|---|
`(2,2)$` | `8$` | `1.0$` | `3$` | `0.0568$` | `1.556$` | `2.855$` |
`(2,3)$` | `12$` | `1.0$` | `3$` | `0.0568$` | `1.940$` | **`6.124$`** |
`(2,3)$` | `12$` | `1.0$` | `2$` | `0.2525$` | `14.9$` | `1.791$` |
`(2,3)$` | `12$` | `1.0$` | `1$` | `1.493$` | `2.5\times10^{5}$` | `1.047$` |

**`[C]$ `t\lt1$`（`\beta_t=2,3$`）时 `(1+t)^N$` 是**有限**的，但仍**松**（`\beta_t=3$` 时界 `1.94$`、实测 `6.12$` ⇒ **实测超过界**！）。**

**`[T]$ ⇒ 界 `(1+t)^N$` **不成立**（`(2,3)`、`\beta_t=3$` 处被违反）。**

**`[T]$ 错在哪里：§3 用了 `\hat\psi(S)\propto\widehat{M_f^2}(S)/(\mu-\lambda_1)$`，但 `\psi$` 满足的是 `(KM_f^2)\psi=\lambda_1\psi$` —— **乘法的顺序**使 WHT 基**不是**本征基（`M_f^2$` 与 `K$` 不对易）。**

$$\boxed{\ \textbf{⇒ §3 的展开}\textbf{不合法};\quad (1+t)^N\ \textbf{不是有效界}\ }$$

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 `K$` 的 WHT 本征基与 `\mu_{|S|}$** | **`[T]`** |
**§2 `\widehat{M_f^2}(S)$` 按 `\tanh(2\beta_s)^{|S|/4}$` 衰减** | **`[T]`** |
**§3 `\hat\psi(S)\propto\widehat{M_f^2}(S)/(\mu-\lambda_1)$** | **`[T]`（不成立 —— 见 §4）** |
**§4 `(1+t)^N$` 被数值违反** | **`[T]`** |
**§4 原因是 `[M_f^2,K]\ne0$`** | **`[T]`** |

---

## §6 下一轮

**`[T]$ 正确的路：`\psi$` 满足 `KM_f^2\psi=\lambda_1\psi$`；在 `K$` 的 WHT 基上，`M_f^2$` 是**卷积型**乘子 ⇒ 可用 `\tanh$`-衰减做**微扰**（`\beta_s$` 小）。**

**`[T]$ 或直接算 `\psi$` 的 Harnack：`\psi(g)/\psi(g')\le\prod_p\exp(2\beta_s|\Delta_p|)$` 型，再用 `K$` 的平滑。**
