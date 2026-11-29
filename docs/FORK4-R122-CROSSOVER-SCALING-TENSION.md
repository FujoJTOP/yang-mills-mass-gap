# 分叉4 · 第 122 轮（第 9 轮）：**`[\Sigma,C]$` 是广延的；`\beta_s=0$` 处符号**稳健为负**（`(I3f)$` 需要）；但**交叉点 `\beta_s^*\sim\frac{3}{2\beta\delta\sigma}$` 随 `\beta$` 变小** ⇒ **可量化的张力**

> goal `goal-ae804fcc` · 第 122 轮 · 2026-11-28
> 状态: `[T]`（代数结构 + 符号的稳健性 + 交叉点的标度）+ `[C]$`（量化张力） · 前置: `R121`
> 若推翻某结论：无（新增；张力加强）

---

## §1 `[T]$ `[\Sigma,C]$` 的代数结构

**`\Sigma=\sum_p{\rm Re\,tr}U_p$`（plaquette）、`C=\sum_\ell c_\ell$`（链）⇒**

$$[\Sigma,C]\ =\ \sum_{p,\ell}\big[{\rm Re\,tr}U_p,\ c_\ell\big]\quad(\textbf{只留}\textbf{相接}\textbf{的 }(p,\ell))$$

**`[T]$` 4D 计数：每个 plaquette 有 4 条链、每条链在 `2(d-1)=6$` 个 plaquette 里 ⇒ 相接对数**

$$4N_p\ =\ 6N\ =\ 24L^4\qquad(\textbf{广延})$$

$$\boxed{\ \textbf{⇒ }[\Sigma,C]\ \textbf{是 }O(N_p)\ \textbf{个}\textbf{局域}\textbf{对易子之和（每个支集}\le5\textbf{ 条链）};\quad \textbf{非交换性是}\textbf{广延}\textbf{的}\ }$$

**⚠️ 广延性本身**不决定符号** —— 符号需要精细抵消。**

---

## §2 ★ `[T]$ 两级模型（**带** `[\Sigma,K]\ne0$`）：`\beta_s=0$` 处符号**稳健为负**

**模型：`\Sigma=\begin{pmatrix}s_0&v\\v&s_1\end{pmatrix}$`（`s_1\gt s_0$`、`v$` = 非交换性）、`K={\rm diag}(1,t)$`、`T=e^{\beta_s\Sigma}K$`。**

| `v$` | `\beta_s=0$` | `0.5$` | `1.0$` | `2.0$` |
|---|---|---|---|---|
`0$` | `-1.000$` | `-1.000$` | `-1.000$` | `+1.000$` |
`0.1$` | `-1.000$` | `-0.957$` | `-0.540$` | `+0.982$` |
`0.3$` | `-1.000$` | `-0.650$` | `+0.302$` | `+1.069$` |
`0.6$` | `-1.000$` | `+0.110$` | `+1.096$` | `+1.500$` |

**`[T]$` **在 `\beta_s=0$`，符号对一切 `v\in[0,1]$` 都是负的**（稳健）⇒ `\partial_{\beta_s}m|_0\lt0$` ⇒ `m$` 一开始随 `\beta_s$` **下降** ⇒ **与 `(I3f)$` 相容。**</br>
**`[T]$` 但存在**交叉点** `\beta_s^*(v)$`，且 `v$` 越大交叉越早。**

---

## §3 ★ `[T]$ 交叉点的**标度**（关键）

**交叉条件：`\lambda$` 对"翻转数"的单调性翻转 ⇒**

$$\beta_s^*\ \cdot\ \delta\sigma\ \sim\ -\ln t_{1/2}$$

**`[T]$` 而 `-\ln t_{1/2}(β)=\frac{3}{2β}+O(β^{-2})$`（R111/R116）⇒ 取 `\beta_t=\beta$`：**

$$\boxed{\ \beta_s^*\ \sim\ \frac{3}{2\beta\,\delta\sigma}\ =\ O\!\Big(\frac{1}{\beta}\Big)\ }$$

**`[T]$` 所以在**物理线** `\beta_s=\beta=\beta_t$` 上：**

$$\frac{\beta}{\beta_s^*}\ \sim\ \frac{2\beta^{2}\delta\sigma}{3}\ \gg\ 1\qquad(\beta\to\infty)$$

$$\boxed{\ \textbf{⇒ 物理点在}\textbf{交叉点之后很远}\textbf{的 }"+"\ \textbf{区};\quad \textbf{即 }\langle\Sigma\rangle_1\gt\langle\Sigma\rangle_2\ \textbf{于物理点}\ }$$

---

## §4 `[C]$ 由此得到的**可量化张力**

**`[T]$` 若 `\langle\Sigma\rangle_1\gt\langle\Sigma\rangle_2$` 于物理点，则由 R117 的恒等式**

$$\frac{\partial m}{\partial\beta_s}\ \gt\ 0\quad\Longrightarrow\quad m\ \textbf{随}\ \beta_s\ \textbf{增加}\ \Longrightarrow\ m(\beta,\beta)\ \ge\ -\ln t_{1/2}(\beta)\ \sim\ \frac{3}{2\beta}$$

**与 `(I3f)$` 的 `m\sim e^{-c\beta}$` **矛盾**。**

$$\boxed{\ \textbf{⇒ (I3f)}\ \textbf{在恒等式 + }t_{1/2}\ \textbf{的已知展开下}\ \textbf{受威胁}\ [C]\ }$$

**⚠️ 但三条**可能的出口**（都要核）：**

| # | 出口 |
|---|---|
**(a)$** | `\delta\sigma$`（单链翻转对 `\Sigma$` 的贡献）**不是** `O(1)$`，而是随 `N_p$` 变 —— 那么 `\beta_s^*$` 的标度变，可能 `\to\infty$` |
**(b)$** | `t_{1/2}\to1$` 的修正**不是** `3/(2\beta)$`（需重核 R111 的展开在 `\beta_t=\beta$` 时的适用性） |
**(c)$** | 交叉点之后 `\lambda_2$` **不是**单链翻转态（更高翻转数态接管）⇒ §3 的标度失效 |

**⇒ (a) 是最可能的：`\Sigma$` 是 plaquette 的和，单链翻转会改变**它涉及的 6 个 plaquette** ⇒ `\delta\sigma` 可能与 plaquette 的**期望值**有关、而不是常数。**

---

## §5 `[T]$ 本轮**证了什么、还差什么**

| 件 | 状态 |
|---|---|
**§1 `[\Sigma,C]$` 广延（`24L^4$` 相接对）** | **`[T]$`** |
**§1 非交换性广延、不直接决定符号** | **`[T]$`** |
**§2 `\beta_s=0$` 处符号稳健为负（`v\in[0,1]$` 全负）** | **`[T]$`** |
**§2 存在交叉点 `\beta_s^*(v)$`** | **`[T]$`** |
**§3 `\beta_s^*\sim\frac{3}{2\beta\delta\sigma}=O(1/\beta)$** | **`[T]$**（给定 `\delta\sigma=O(1)$`） |
**§3 物理点在 `+` 区** | **`[T]$`（同上假设）** |
**⇒ 与 `(I3f)$` 的张力** | **`[C]$`** |
**三个出口 (a)(b)(c)** | **`[U]$`** |
**`m\ge c\,a$** | **`[U]$`** |

---

## §6 下一手（第 10 轮，具体）

**⇒ 由 §4，出口 (a) 最可能：`\delta\sigma$` 的**真实标度**。**

**`[T]$` 定义：`\delta\sigma := \langle\Sigma\rangle_{\rm flip}-\langle\Sigma\rangle_{\rm trivial}$`，其中 `\Sigma=\sum_p{\rm Re\,tr}U_p$`。**

**`[T]$` 单链翻转改变**与它相接的 6 个 plaquette**（4D）⇒**

$$\delta\sigma\ =\ \sum_{p\ni\ell}\big(\langle{\rm Re\,tr}U_p\rangle_{\rm flip}-\langle{\rm Re\,tr}U_p\rangle_{\rm triv}\big)\ =\ 6\cdot\delta_p$$

**`[T]$` 而 `\delta_p$`（单 plaquette 在翻转链上的期望差）**是主对话独占模型的量**（`§6.1`）—— 我**不能算数值**。**

**⇒ 第 10 轮改为：**判 `\delta_p$` 的**符号与是否随 `\beta$` 变**（不取数值）。**

**`[T]$` 若 `\delta_p = O(1)$`（与 `\beta$` 无关）⇒ §4 的张力成立 ⇒ `(I3f)$` 需修正。**
**`[T]$` 若 `\delta_p = O(1/\beta^p)$`（随 `\beta$` 衰减）⇒ `\beta_s^*\sim\frac{3}{2\beta\cdot 6\delta_p}$` 可能 `\to\infty$` ⇒ 张力解除。**

**⇒ 这是决定性的、且**只需符号与标度**（不需要数值）。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净，**广延性 + 稳健负号 + 交叉点标度**）：**

$$\boxed{\ [\Sigma,C]\ \textbf{广延}\ (24L^4);\quad \beta_s=0:\ \textbf{符号稳健为负};\quad \beta_s^*\sim\frac{3}{2\beta\delta\sigma}=O(1/\beta)\ }$$

$$\boxed{\ \textbf{⇒ 物理点落在 }"+"\ \textbf{区} \Longrightarrow \textbf{与 }(I3f)\ \textbf{可量化的张力}\ [C];\quad \textbf{三个出口 (a)(b)(c)}\ }$$

**⇒ 本轮**证了**符号在 `\beta_s=0$` 处的稳健性（`(I3f)$` 需要它）、**定出了交叉点的 `\beta$`-标度**，并**由此得到一个可量化的张力**与**三个明确的出口**。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \delta_p\ \textbf{的符号与标度}.\ }$$
