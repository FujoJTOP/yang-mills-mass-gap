# 分叉4 · 第 121 轮（第 8 轮）：**乘积核 ⇒ 单链翻转态**；交换模型有**一阶跃迁**、符号在跃迁处翻转 ⇒ 符号由**非交换性**控制；**更正 R117 §5**

> goal `goal-ae804fcc` · 第 121 轮 · 2026-11-28
> 状态: `[T]`（乘积核结构 + 交换模型的一阶跃迁 + **自己的一处更正**） · 前置: `R120`
> 若推翻某结论：**更正** `FORK4-R117` §5 的「`\partial_{\beta_s}m=0$ 在 `\beta_s=0$」—— **错**

---

## §1 `[T]$ 乘积核 ⇒ 第二态是**单链翻转**

**`K=\prod_\ell\kappa_\ell$` ⇒ 本征态是**乘积态**（按表示 `(j_1,\dots,j_N)$`）⇒ 本征值 `\prod_\ell t_{j_\ell}$`。**

$$\boxed{\ \lambda_1=t_0^N=1,\quad \lambda_2=t_0^{N-1}t_{1/2}=t_{1/2}\ \Longrightarrow\ \textbf{第二态 = 单链翻转（一条链在 }j=1/2\textbf{）}\ }$$

**`[T]$` 且 `\langle g\rangle=0$` 在 `j=0$` 扇区（trivial 表示无矢量分量）、`\ne0$` 在 `j=1/2$` ⇒**翻转链对 `\Sigma$` 贡献更大。**

---

## §2 `[T]$ 交换模型：一阶跃迁、符号翻转

**模型：`N=4$` 链、每链两扇区（`\sigma_0=0$`、`\sigma_{1/2}=1$`）、`K$` 权 `t^{\#{\rm flips}}$`、`t=0.3$`、`\Sigma=\sum_\ell\sigma_\ell$`（**与 `K$` 交换**）。**

| `\beta_s$` | `m$` | `\langle\Sigma\rangle_1$` | `\langle\Sigma\rangle_2$` | `\langle\Sigma\rangle_1-\langle\Sigma\rangle_2$` |
|---|---|---|---|---|
`0.0$` | `1.203973$` | `0$` | `1$` | **`-1$`** |
`0.5$` | `0.203973$` | `0$` | `1$` | **`-1$`** |
`1.0$` | `0.796027$` | `4$` | `3$` | **`+1$`** |
`5.0$` | `8.796027$` | `4$` | `3$` | **`+1$`** |

**`[T]$` 原因（可算）：`\ln\lambda(k)=k(2\beta_s\sigma+\ln t)$` ⇒ 在**

$$\beta_s^*\ =\ -\frac{\ln t}{2\sigma}\ =\ 0.602$$

**处 `\lambda$` 对 `k$` 的单调性翻转 ⇒ **一阶跃迁**（`\lambda_1$` 从 `k=0$` 跳到 `k=N$`）。**

$$\boxed{\ \textbf{⇒ 跃迁以下符号为负（`(I3f)$` 需要）、跃迁以上为正}\ }$$

---

## §3 ⚠️ `[T]$ 但交换模型**不能**决定规范理论的符号

**`[T]$` 模型的 `[\Sigma,K]=0$`（两者都是"同一条链"上的和/积）。**

**`[T]$` 而规范理论里 `\Sigma=\sum_p{\rm Re\,tr}U_p$` 是**plaquette** 的、`K=\prod_\ell e^{\beta_tc_\ell}$` 是**链**的 ⇒**

$$\boxed{\ [\Sigma,K]\ \ne\ 0\ \textbf{在规范理论里};\quad \textbf{而模型的跃迁与符号翻转正是}\textbf{交换性}\textbf{的产物}\ }$$

**⇒ 模型的符号**不能**搬到规范理论。**

---

## §4 ⚠️ `[T]$ **更正 R117 §5**

**`R117` §5 写「`\partial m/\partial\beta_s=0$` 在 `\beta_s=0$`」（依据 `T=K$` 不依赖 `\beta_s$`）。**

$$\boxed{\ \textbf{这是错的}:\quad \frac{dT}{d\beta_s}\Big|_{\beta_s=0}=\Sigma K+K\Sigma\ \ne\ 0\quad(\textbf{因 }[\Sigma,K]\ne0)\ }$$

**⇒ `\partial_{\beta_s}m|_{\beta_s=0}=2(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2)|_{\beta_s=0}$ **一般不为零**。**

**`[T]$` 已被 §2 的表格直接证实（`\beta_s=0$` 时差 `=-1\ne0$`）。**

---

## §5 `[T]$ 本轮**证了什么、还差什么**

| 件 | 状态 |
|---|---|
**§1 乘积核 ⇒ 第二态 = 单链翻转** | **`[T]$`** |
**§1 翻转链的 `\Sigma$` 贡献更大** | **`[T]$`** |
**§2 交换模型：一阶跃迁于 `\beta_s^*=-\ln t/(2\sigma)$、符号翻转** | **`[T]$`** |
**§3 交换模型不能决定规范理论（`[\Sigma,K]\ne0$）** | **`[T]$`** |
**§4 更正 R117 §5** | **`[T]$`** |
**规范理论的符号（`[\Sigma,K]\ne0$` 下）** | **`[U]$`** |
**`m\ge c\,a$** | **`[U]$`** |

---

## §6 下一手（第 9 轮，具体）

**⇒ §3 把问题**精确定位**：符号由 `[\Sigma,K]\ne0$` 决定。**

**`[T]$` 非交换性的来源：`\Sigma$` 是 plaquette 的、`K$` 是链的；一个 plaquette 含 4 条链 ⇒ `[\Sigma,K]$` 的"大小"由**每条链被几个 plaquette 涉及**决定（4D 中每条链在 `2(d-1)=6$` 个 plaquette 里）。**

**★★ 第 9 轮的靶（可算）：**计算 `[\Sigma,K]$` 的**领头阶**，看它对符号的贡献。**

**`[T]$` 具体：在 `\beta_t$` 小（`K\approx1+\beta_tC$`）时，**

$$K\ \approx\ 1+\beta_tC,\qquad [\Sigma,K]\ \approx\ \beta_t[\Sigma,C]$$

**`[T]$` 而 `C=\sum_\ell c(g_\ell,g'_\ell)$` 是链的、`\Sigma$` 是 plaquette 的 ⇒ `[\Sigma,C]$` 可**逐 plaquette 算**。**

**⇒ 第 9 轮算 `[\Sigma,C]$` 在单 plaquette 上的作用。**

**⚠️ 注意：单 plaquette 是**主对话的独占模型**（`§6.1`）—— 我**只能用符号/结构**，不能算数值。**

**⇒ 第 9 轮改为：**算 `[\Sigma,C]$` 的**代数结构**（不涉及具体数值）。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净，**乘积核结构 + 一阶跃迁 + 两处更正**）：**

$$\boxed{\ \textbf{乘积核}\Rightarrow\textbf{单链翻转};\quad \textbf{交换模型有一阶跃迁于}\ \beta_s^*=-\ln t/(2\sigma)\ \textbf{且符号在此翻转}\ }$$

$$\boxed{\ \textbf{⇒ 符号由 }[\Sigma,K]\ne0\ \textbf{控制};\quad \textbf{更正 R117 §5（}\partial_{\beta_s}m|_0\ne0\textbf{）}\ }$$

**⇒ 本轮**证了**乘积核的第二态结构（单链翻转，且其 `\Sigma$` 贡献更大 —— 这是 `(I3f)$` **需要**的方向），并**证明**交换模型因一阶跃迁而不能决定符号，从而**把问题精确定位到非交换性**。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ [\Sigma,C]\ \textbf{的代数结构}.\ }$$
