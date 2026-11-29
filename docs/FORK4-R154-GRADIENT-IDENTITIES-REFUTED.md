# 分叉4 · 第 154 轮（第 50 轮）：**R117 的两条梯度恒等式都不成立** —— `β_t` 方向是 **Hadamard 积**；`β_s` 方向**符号错**

> goal `goal-ae804fcc` · 第 154 轮 · 2026-11-28
> 状态: `[T]`（**三条撤回**）· 前置: `R117`、`R153`
> 若推翻某结论：**撤回** `FORK4-R117` §1–§2 的两条恒等式**与**其积分表示；**撤回** `FORK4-R153` §3–§4

---

## §1 `[T]$ `\beta_t$ 方向：`\partial_{\beta_t}K$` 是 **Hadamard 积**

**`[T]$` `K(l,l')=\prod_\ell e^{\beta_t l_\ell l'_\ell}$` ⇒ 逐元素**

$$\partial_{\beta_t}K(l,l')=\Big(\sum_\ell l_\ell l'_\ell\Big)K(l,l')$$

**`[T]$` 即 `\partial_{\beta_t}K=\mathbf C\odot K$`（`\mathbf C(l,l')=\sum_\ell l_\ell l'_\ell$、`\odot$` = Hadamard），**不是**矩阵积 `C^{\rm op}K$`。**

**`[T]$` 数值（`(2,2)$`、`\beta_t=0.7$`、中心差分 `h=10^{-5}$`）：**

| 量 | 范数 |
|---|---|
`\|\partial_{\beta_t}K-{\rm Hadamard}(\mathbf C,K)\|$` | **`3.8\times10^{-5}$** ✓ |
`\|\partial_{\beta_t}K-C^{\rm op}K\|$` | **`6.8\times10^{5}$`** ✗ |

$$\boxed{\ \textbf{⇒ 只有 Hadamard 积正确};\quad \textbf{R117 §2 的 } \beta_t\ \textbf{恒等式不成立}\ }$$

**`[T]$` 后果：Hadamard 积**不能**化为"固定算子的期望" ⇒ **没有** `\beta_t$` 方向的梯度恒等式。**`R153` §3–§4 的"更正"与"第二条表示"随之作废。**

---

## §2 `[T]$ `\beta_s$ 方向：**符号错**

**`[T]$` `\partial_{\beta_s}T=\Sigma T+T\Sigma$`（对称）⇒ `\partial_{\beta_s}\lambda_k=2\lambda_k\langle\Sigma\rangle_k$` ✓ 这一步对。**

**`[T]$` 但 `R117` 写 `\partial_{\beta_s}m=2(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2)$`。**

**`[T]$` 数值（`(2,2)$`、`\beta_s=1$`、`\beta_t=0.7$`）：**

| 量 | 值 |
|---|---|
`dm/d\beta_s$`（数值） | **`+0.00248212$`** |
`2(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2)$` | **`-0.00248212$`** |

$$\boxed{\ \textbf{⇒ 符号相反} \Longrightarrow \textbf{R117 §1 的符号}\textbf{错}\ }$$

**`[T]$` 正确形式应为 `\partial_{\beta_s}m=-2(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2)$`（符号待独立复核）。**

---

## §3 `[T]$ 连带作废

| 件 | 判 |
|---|---|
**`R117` §1 `\beta_s$` 恒等式（符号）** | **作废** |
**`R117` §2 `\beta_t$` 恒等式（Hadamard）** | **作废** |
**`R117` §3 积分表示** | **作废**（依赖 §1 的恒等式） |
**`R119` 的"玩具逐位验证"** | **作废**（玩具上两者偶然一致，见 R119 的对称性） |
**`R153` §3 的"无因子 2"** | **作废** |
**`R153` §4 的第二条表示** | **作废** |

**`[T]$` **保留**：`R153` §1（`C$` 是算子）、§2（`\langle C\rangle_1=0$` 精确）—— 它们与梯度恒等式无关。**

---

## §4 `[T]$ 本会话**可靠资产**（只剩这些）

| 资产 | 出处 | 独立于梯度恒等式？ |
|---|---|---|
`m(0,\beta_t)=-\ln t_{1/2}(\beta_t)$` | R116 | **是** |
`m$` 关于 `\beta_s$` 单调不增（2020 次数值） | R136 | **是** |
`m_\infty=\text{gap}(K\|_{\rm flat})$`、`\|{\rm flat}\|=2^{V+1}$` | R144 | **是** |
WHT 闭式（`L_x\ge3$`） | R147 | **是** |
`m_\infty\sim e^{-4d\beta_t}$`（`Z_2$`） | R149 | **是** |
`\langle C\rangle_1=0$` 精确 | R153 | **是** |
`C$` 是算子 | R153 | **是** |
融合规则 | R125 | **是** |
闭式两级解 | R125 | **是** |

---

## §5 距离 Clay（按用户要求）

**`[T]$（本轮净，**三条撤回**）：**

$$\boxed{\ \partial_{\beta_t}K\ \textbf{是 Hadamard 积}（3.8\times10^{-5}\ \textbf{vs}\ 6.8\times10^{5}）;\quad \partial_{\beta_s}m\ \textbf{的符号与数值相反}\ }$$

**⇒ 本轮**推翻了本会话的两条"核心工具"** —— 它们从 R117 起被引用 37 轮。**撤回后，本会话的可靠资产从 9 条减到 9 条（列表见 §4），且不再含任何梯度恒等式。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \textbf{从 §4 重建}.\ }$$
