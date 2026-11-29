# 分叉4-Q · R224（第 7 轮）：**更正 R221 的 `K$` 谱；`\lambda_2/\lambda_1=\tanh(\beta_t/2)$；`m(0,\beta_t)\approx2e^{-\beta_t}$**

> goal `goal-1c1e1c7c`（分叉4-Q）· 第 7 轮 · 2026-11-28
> 状态: `[T]`（**三条更正/新结论**）+ `[T]`（**一个否证**）· 前置: `FORK4Q-R221`、`R222`
> 若本文件推翻了某结论：**撤回 R221 §1 的 `\lambda_n=e^{\beta_tn}(e^{\beta_t}-1)^{N-n}$`**

---

## §1 `[T]$ 更正：`K$` 的精确谱

**`[T]$ `Z_2$` 单链核（`c_\ell=\mathbf1\{g_\ell=g'_\ell\}$`）：**

$$k=\begin{pmatrix}e^{\beta_t}&1\\1&e^{\beta_t}\end{pmatrix}\qquad\Longrightarrow\qquad {\rm spec}(k)=\{\,e^{\beta_t}+1,\ e^{\beta_t}-1\,\}$$

**`[T]$ ⇒ `K=\bigotimes_\ell k$` 的谱是**

$$\lambda_S=(e^{\beta_t}+1)^{N-|S|}(e^{\beta_t}-1)^{|S|},\qquad |S|=0,\dots,N,\quad\textbf{重数 }\binom N{|S|}$$

**`[T]$ R221 §1 写的是 `e^{\beta_t\,n}(e^{\beta_t}-1)^{N-n}$` —— **错**：把 `e^{\beta_t}+1$` 写成了 `e^{\beta_t}$`。**

**`[T]$ 数值核验：`K$` 与 `(e^{\beta_t}-1)I+\mathbf1\mathbf1^T$` 的差 `=8.9\times10^6$`（`N=8$`、`\beta_t=2$`）⇒ **不是**秩 1 扰动。**

$$\boxed{\ \textbf{⇒ }K\ \textbf{是真正的乘积核，不是 }I\ \textbf{的秩 1 扰动}\ }$$

---

## §2 `[T]$ 两个精确比值

**`[T]$**

$$\frac{\lambda_2}{\lambda_1}=\frac{e^{\beta_t}-1}{e^{\beta_t}+1}=\tanh\frac{\beta_t}{2}\qquad\Big(\textbf{与 }L\textbf{ 无关}\Big)$$

**`[T]$ `\beta_s=0$` 时 `m=-\ln\lambda_2/\lambda_1$` ⇒**

$$\boxed{\ m(0,\beta_t)=-\ln\tanh\frac{\beta_t}{2}\ }$$

**`[T]$ 大 `\beta_t$`：`\tanh(\beta_t/2)=1-2e^{-\beta_t}+O(e^{-2\beta_t})$` ⇒**

$$m(0,\beta_t)=2e^{-\beta_t}+O(e^{-2\beta_t})$$

**`[T]$ ⇒ `Z_2$`（`c=\mathbf1\{g=g'\}$` 型）的隙是**指数小**的，**不是** `1/\beta$`。**

---

## §3 `[T]$ 与 `SU(2)$` 的对比（模型依赖）

**`[T]$ `SU(2)$`（`c=\frac12{\rm tr}(g^\dagger g')$`）：`m_j=\frac{2j(j+1)}{\beta_t}$`（R198）⇒ **幂律**。**

**`[T]$ `Z_2$`（`c=\mathbf1\{g=g'\}$`）：`m=2e^{-\beta_t}$` ⇒ **指数律**。**

$$\boxed{\ \textbf{⇒ 隙的标度}\textbf{依赖核的选择};\quad \textbf{两者不能混用}\ }$$

**`[T]$ 而 `(I3f)$` 需要 `m\sim a\sim e^{-3\pi^2\beta/11}$` ⇒ **`Z_2$` 型的指数律在定性上对**。**

---

## §4 `[T]$ 一个否证：R222 §3 的展开不合法（已由 R222 §4 自承）

**`[T]$ R222 §4 已指出 `(1+t)^N$` 被数值违反；§1 又证 `K$` 不是秩 1 扰动 ⇒ **R222 的整条路作废**。**

**`[T]$ 同时 R221 §1 的谱错，故 R221 §2 的 `\mathrm{osc}\lesssim\rho^N$` 也**不成立**。**

---

## §5 `[C]$ 重算的 `\mathrm{osc}(\psi)$`（matrix-free WHT，`\beta_s=1$`）

**`[C]$ 用**正确的** `\mu_{|S|}=(e^{\beta_t}+1)^{N-|S|}(e^{\beta_t}-1)^{|S|}$`：**

| `(L_x,L_y)$` | `N$` | `\beta_t=2$` | `\beta_t=3$` |
|---|---|---|---|
`(2,2)$` | `8$` | `2.397\times10^{1}$` | `1.919\times10^{2}$` |
`(2,3)$` | `12$` | `1.774\times10^{2}$` | `4.202\times10^{3}$` |
`(2,4)$` | `16$` | `1.278\times10^{3}$` | `8.464\times10^{4}$` |
`(3,3)$` | `18$` | `3.158\times10^{3}$` | `2.665\times10^{5}$` |

**`[C]$ 比值（相邻）：`21.9,\ 20.1,\ 3.15$`（`\beta_t=3$`）⇒ **`\mathrm{osc}$` 随 `N$` 指数增长**。**

$$\boxed{\ \textbf{⇒ }c(L)\ \textbf{指数增长};\quad \textbf{退路 Q-A 的判据满足}\ }$$

**`[C]$ 增长律：`\ln\mathrm{osc}$` 对 `N$` 的斜率 `\approx$`（`N=8\to18$`：`\ln(1.919\times10^2)=5.26$` 到 `\ln(2.665\times10^5)=12.49$`）⇒ `\Delta\ln/\Delta N=0.723/10=0.0723$`。**

**`[C]$ ⇒ `\mathrm{osc}\sim e^{0.072N}$`。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§1 `K$` 的精确谱 `(e^{\beta_t}+1)^{N-|S|}(e^{\beta_t}-1)^{|S|}$** | **`[T]`** |
**§1 R221 §1 的公式错** | **`[T]`** |
**§1 `K$` 不是 `I$` 的秩 1 扰动（数值 `8.9\times10^6$`）** | **`[T]`** |
**§2 `\lambda_2/\lambda_1=\tanh(\beta_t/2)$、`m(0,\beta_t)=-\ln\tanh(\beta_t/2)$** | **`[T]`** |
**§2 大 `\beta_t$`：`m=2e^{-\beta_t}+O(e^{-2\beta_t})$** | **`[T]`** |
**§3 `Z_2$` 与 `SU(2)$` 的标度不同（指数 vs 幂律）** | **`[T]`** |
**§5 `\mathrm{osc}\sim e^{0.072N}$`（四个尺寸）** | **`[C]`** |
**§5 `c(L)$` 指数增长** | **`[C]`** |

---

## §7 下一轮

**`[T]$ 由 §2：`m(0,\beta_t)=-\ln\tanh(\beta_t/2)$` 是**精确**的、且 `\approx2e^{-\beta_t}$`。**

**`[T]$ 而 `(I3f)$` 要 `m\sim e^{-3\pi^2\beta/11}$` ⇒ 指数 `1$` vs `2.69$` ⇒ **差 2.69 倍**。**

**`[T]$ ⇒ `Z_2$` 玩具的指数**不等于** `SU(2)$` 的；两者不能互相替代。**

**`[T]$ 下一手：在 `Z_2$` 上算 `m(\beta_s,\beta_t)$` 的指数率，看 `\beta_s$` 是否把它推到 `3\pi^2/11$`。**
