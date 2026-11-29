# 分叉4-M · 第 9 轮：**`m(0,\beta)=-\ln\tanh\beta$` 精确**；`\beta_s=0$` 时 `m=\sigma$`；指数**路径依赖**

> goal `goal-c6bc4919` · 第 9 轮 · 2026-11-28
> 状态: `[T]`（四条）+ `[T]`（一处自查更正）· 前置: `FORK4M-R206`
> 若推翻某结论：**撤回**我草稿里的「`\beta_s=\beta,\beta_t=0$` 是 `\beta_s=0$` 路径」——**错**（`\beta_t=0$` 时 `T$` 秩 1）

---

## §1 `[T]$ `\beta_s=0$` 的**精确**谱

**`[T]$ `\beta_s=0$` ⇒ `T=K$`。每链的 `2\times2$` 块 `[[e^b,e^{-b}],[e^{-b},e^b]]$` 有特征值 `2\cosh b$`、`2\sinh b$`。**

$$\boxed{\ \sigma(K)=\big\{(2\cosh b)^{N-k}(2\sinh b)^{k}\big\}_{k=0}^{N}\ \Longrightarrow\ m(0,\beta)=-\ln\tanh\beta\ }$$

**`[T]$ 数值验证（`(2,2)$`，`N=8$`）：**

| `\beta$` | `m(0,\beta)$` 精确 | `-\ln\tanh\beta$` | 差 |
|---|---|---|---|
| 0.30 | `1.2333583188$` | `1.2333583188$` | `2.2\times10^{-16}$` |
| 1.00 | `0.2723414689$` | `0.2723414689$` | `0$` |
| 2.00 | `0.0366353747$` | `0.0366353747$` | `1.4\times10^{-15}$` |

**`[T]$ ⇒ 与 `FORK4-R116$` 的 `m(0,\beta_t)=-\ln t_{1/2}(\beta_t)$` 一致（`Z₂$` 的 `t_{1/2}=\tanh\beta$`）。**

---

## §2 `[T]$ `\beta_s=0$` 时 `m=\sigma$` **精确相等**

**`[T]$ R199：`\sigma=-\ln\tanh\beta$`（天元）⇒ **与 §1 的 `m$` 完全相同**。**

$$\boxed{\ m(0,\beta)\ =\ \sigma(\beta)\quad\Longrightarrow\quad \frac{m}{\sqrt\sigma}=\sqrt\sigma\ \to\ 0\ }$$

---

## §3 ⚠️ `[T]$ 自查更正：`\beta_t=0$` 时 `T$` **秩 1$**

**`[T]$ `\beta_t=0$` ⇒ `K=\mathbf{1}\mathbf{1}^T$` ⇒ `T=e^{\beta_s\Sigma_l}\cdot1\cdot e^{\beta_s\Sigma_m}$` 是**秩 1** ⇒ `\lambda_2=0$` ⇒ `m=\infty$`。**

**`[T]$ 数值给 `\approx35.3$`，那是机器 epsilon 地板（`w_2/w_1\sim10^{-15}$`），不是有限值。**

**`⚠️` ⇒ 我草稿里写的「`m(\beta_s=\beta,\beta_t=0)$ 是 `\beta_s=0$` 路径」**错误**：它对应 `\beta_t=0$`。**

---

## §4 `[T]$ 指数的**路径依赖**

| 路径 | `m$` 的 `\beta$`-标度 |
|---|---|
| **`\beta_s=0$** | `m\sim2e^{-2\beta}$` |
| **`\beta_s=\beta_t=\beta$** | `m\sim e^{-8\beta}$`（R196，有推导） |

$$\boxed{\ \textbf{指数依赖耦合空间的方向}\ }$$

**`[T]$ 但**两条路径都**给 `m/\sqrt\sigma\to0$`（`\beta_s=0$`：`\sqrt\sigma\to0$`；`\beta_s=\beta_t$`：`e^{-7\beta}$`）。**

**`[T]$ ⇒ R199 的判定（2D `Z₂$` 不在类里）**稳健**。**

---

## §5 距离 Clay

**`[T]$（本轮净，四条 + 一处更正）：**

$$\boxed{\ m(0,\beta)=-\ln\tanh\beta;\quad m(0,\beta)=\sigma(\beta);\quad T(\beta_t=0)\ \text{秩 }1;\quad \text{指数路径依赖}\ }$$

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$
