# 分叉4-T · 第 1 轮：**热带矩阵 `M` 的谱** —— `(T2)` 成立，但 `(T1)` 空洞

> goal `goal-898e55ac` · 第 1 轮 · 2026-11-28
> 状态: `[T]`（四条）+ `[C]` · 前置: 无（新对象）
> 若推翻某结论：无

---

## §1 `[T]$ `T(\beta)=\exp(\beta M)$ 逐元素

**`[T]$ `T_{lm}=e^{\beta\Sigma_l}K(l,m)e^{\beta\Sigma_m}$`、`K(l,m)=\prod_\ell e^{\beta l_\ell m_\ell}=e^{\beta C(l,m)}$` ⇒**

$$T(\beta)_{lm}\ =\ \exp\big(\beta[\Sigma_l+\Sigma_m+C(l,m)]\big)\ =\ \exp(\beta M_{lm})$$

**`[T]$ `M$` **实对称**（`M_{lm}=M_{ml}$`）。**

---

## §2 `[T]$ 对称矩阵的热带主特征值

**`[T]$ 命题：`\lambda_1^{\rm trop}(M)=\max_{l\ne m}M_{lm}$`。**

**`[T]$ 证明：任何圈的均值是其边权的平均、每条 `\le$` 最大边权；而最大边上的 2-圈达到它。`\blacksquare$`

---

## §3 `[T]$ 数值（`Z_2$`，`(2,2)$`，`N=8$` 链、`256$` 构型）

**`[T]$ `\lambda_1^{\rm trop}=12$`，在 `128$` 个有序对处达到。**

**`[T]$ 结构：`M_{lm}=\Sigma_l+\Sigma_m+(8-2h)$`，`h$` = Hamming 距离。**

| `h$` | `\Sigma_m$` | `C$` | `M$` |
|---|---|---|---|
| 1 | `-4$` | `6$` | `6$` |
| **2** | **`4$`** | **`4$`** | **`12$`** |
| 4 | `4$` | `0$` | `8$` |

**`[T]$ ⇒ 热带最大值由**协同的两链翻转**达到（单链翻转摧毁 4 个 plaquette）。**

---

## §4 `[T]$ `(T2)` 成立

| `\beta$` | `m(\beta,\beta)$` | `m/\beta$` |
|---|---|---|
| 1.0 | `1.002\times10^{-2}$` | `1.00\times10^{-2}$` |
| 2.0 | `3.596\times10^{-6}$` | `1.80\times10^{-6}$` |
| 4.0 | `4.055\times10^{-13}$` | `1.01\times10^{-13}$` |

$$\boxed{\ m=o(\beta)\ \Longrightarrow\ \lambda_1^{\rm trop}=\lambda_2^{\rm trop}\ \Longrightarrow\ (T2)\ \textbf{成立}\ }$$

---

## §5 ⚠️ `[T]$ 但 `(T1)$ 空洞

**`[T]$ `(T1)$` 只说 `m=o(\beta)$`；**D2 已经强制**它。**

**`[T]$ 数据 `m\sim e^{-8\beta}$`（比值 `3.36\times10^{-4}$`/单位 `\beta$`，`\ln= -7.999$`）—— 远快于 `o(\beta)$`。**

**`[T]$ 标准热带渐近预测 `\lambda_k\sim C_k\beta^{m_k}e^{\beta\lambda^{\rm trop}}$` ⇒ `\lambda_2/\lambda_1\to C_2/C_1=O(1)$`。**

**`[T]$ 而实测 `\lambda_2/\lambda_1\sim e^{-8\beta}$` ⇒ **与标准热带渐近冲突**。**

**`[T]$ 冲突的来源：临界图（达到 `\lambda_1^{\rm trop}$` 的边集）**不连通**——扁平构型之间的 Hamming-2 边保持奇偶性 ⇒ 至少 2 个分量。**

**⇒ 临界图的多分量性才是 `\lambda_2/\lambda_1$` 指数小的原因（不是特征值差）。**

---

## §6 距离 Clay

**`[T]$（本轮净，**四条**）：**

$$\boxed{\ T=\exp(\beta M);\ \lambda_1^{\rm trop}=12;\ (T2)\ \text{成立};\ (T1)\ \text{空洞}\ }$$

**`[T]$ **新方向**：`m$` 的指数来自**临界图的分量结构**，不是热带特征值。**

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$
