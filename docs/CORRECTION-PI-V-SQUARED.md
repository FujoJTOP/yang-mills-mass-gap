# ★ 撤回与修正：`P` 的**正确可逆权重是 `\pi=v^2$`**，不是 `v$`

> (C1)+(C2) 攻关第 5 轮（goal `goal-7ad12799`）。
> **本轮的主要产出是一次自我纠错**：第 2 轮把 `P=D^{-1}TD/\lambda_1$` 的可逆权重写成 `\pi=v$`，**错了**；正确是 `\pi=v^2$`。
> 修正后 Poincaré 恒等式**精确成立**（`40/40$`，误差 `\le2.2\times10^{-16}$`）。

---

## §1 错误与修正

### 第 2 轮写的（**错**）

$$\text{「}\pi_iP_{ij}=\pi_jP_{ji}\ \text{with}\ \pi=v\text{」}\qquad\Longleftarrow\ \textbf{WRONG}$$

### 正确的推导

**`A$` 对称正元、`v$` Perron 向量（`Av=\lambda_1v$`）、`D={\rm diag}(v)$`、`P=D^{-1}AD/\lambda_1$`。**

$$P_{ij}=\frac{A_{ij}v_j}{\lambda_1v_i}$$

**可逆性 `\pi_iP_{ij}=\pi_jP_{ji}$` 要求**

$$\frac{\pi_i}{\pi_j}=\frac{P_{ji}}{P_{ij}}=\frac{A_{ji}v_i/v_j}{A_{ij}v_j/v_i}=\Big(\frac{v_i}{v_j}\Big)^{2}\qquad(\text{用 }A_{ji}=A_{ij})$$

$$\boxed{\ \pi_i\ \propto\ v_i^{2}\ }$$

**⇒ **`\pi=v^2$`（归一化后）是唯一正确的可逆权重。**`

### 数值确认

| 检验 | 结果 |
|---|---|
**`\|\Pi P-P^{T}\Pi\|_{\max}$（`\Pi={\rm diag}(v^2)$）** | **`1.39\times10^{-17}$** ✓ |
**`\|\pi P-\pi\|_{\max}$（平稳性）** | **`2.78\times10^{-16}$** ✓ |
**`\|\Pi P-P^{T}\Pi\|_{\max}$（`\Pi={\rm diag}(v)$，错的）** | **`1.57\times10^{-2}$** ✗ |

---

## §2 修正后的正确定理（`[T]$`）

### 定理（Poincaré 恒等式）

**设 `A$` 对称正元、`v$` Perron 向量、`P=D^{-1}AD/\lambda_1$`、`\pi=v^2/\sum v^2$`。则**

1. **`P$` 行和为 1（随机）；**
2. **`P$` 关于 `\pi$` **可逆**（`\pi_iP_{ij}=\pi_jP_{ji}$`）⇒ 在 `\ell^2(\pi)$` 上**自伴**；**
3. **`\pi$` 是 `P$` 的**平稳分布**（`\pi P=\pi$`）；**
4. $$\boxed{\ \frac{\lambda_2}{\lambda_1}\ =\ 1-\mathrm{Gap}_{\rm Poincar\acute e},\qquad
\mathrm{Gap}_{\rm Poincar\acute e}:=\inf_{f\not\equiv\rm const}\frac{\langle f,(I-P)f\rangle_\pi}{\mathrm{Var}_\pi(f)}\ }$$

### 证明

**由 2、3，`P$` 在 `\ell^2(\pi)$` 上自伴、`\mathbf 1$` 是 `P$` 的本征值 `1$` 的本征向量。谱定理：**

$$\langle f,(I-P)f\rangle_\pi=\sum_{k\ge2}(1-\mu_k)\big|\langle\phi_k,f\rangle_\pi\big|^{2},\qquad
\mathrm{Var}_\pi(f)=\sum_{k\ge2}\big|\langle\phi_k,f\rangle_\pi\big|^{2}$$

**其中 `\mu_k=\lambda_k(A)/\lambda_1$`。取 `inf$` 即 `\min_{k\ge2}(1-\mu_k)=1-\lambda_2/\lambda_1$`。** `\blacksquare$`

### 数值确认（`40$` 个随机正元矩阵）

| `n$` | `1-\lambda_2/\lambda_1$` | `\mathrm{Gap}_{\rm Poincar\acute e}$` | 差 |
|---|---|---|---|
`3$` | `1.201389496230$` | `1.201389496230$` | `0$` |
`8$` | `0.705870382852$` | `0.705870382852$` | `1.1\times10^{-16}$` |
`5$` | `0.743574013178$` | `0.743574013178$` | `2.2\times10^{-16}$` |
`4$` | `0.645757311903$` | `0.645757311903$` | `1.1\times10^{-16}$` |

$$\boxed{\ \textbf{40/40 精确（}\le2.2\times10^{-16}\textbf{）}\ }$$

---

## §3 `\pi=v^2$` 的物理含义（这不是巧合）

**对转移矩阵 `T=M_fKM_f$`，`v$` 是**基态波函数**（`Tv=\lambda_1v$`）。**

$$\pi=v^2\ /\ \textstyle\sum v^2\ =\ \textbf{基态概率密度（Born 规则）}$$

**⇒ 修正后的 Poincaré 结构正是**基态变换（ground-state transformation）**：`P=D^{-1}TD/\lambda_1$` 是**在 Born 测度下**的随机转移矩阵。**

**⇒ 第 2 轮把权重写成 `v$` 是**漏了一半平方**；修正后结构自洽（平稳性 `\pi P=\pi$` 同时成立）。**

---

## §4 连带修正：`\tau$` 的 `2\tau$` 界（第 2 轮 §2）

**第 2 轮 §2 的证明用了「`\sum_i\pi_ix_i=0\Rightarrow\sum_i\pi_i(Px)_i=0$`」，当时取 `\pi=v$`。**

**取 `\pi=v$` 时该式**不成立**（`v$` 不是平稳分布）⇒ **原证明有缺口。**`

**修正：取正确的 `\pi=v^2$`（平稳分布），同一论证成立：**

$$\sum_i\pi_i(Px)_i=\pi^{T}Px=(\pi^TP)^{T}x=\pi^{T}x=0 .$$

$$\boxed{\ \Rightarrow\ \big\|Px\big\|_\infty\le2\tau(P)\|x\|_\infty\quad(\textbf{对 }\pi\textbf{-均零 }x)\ \Longrightarrow\ \lambda_2/\lambda_1\le2\tau(P)\ }$$

**⇒ **结论（`2\tau$` 界）不变，但证明必须用 `\pi=v^2$`。**`

---

## §5 本轮状态

| 件 | 判 |
|---|---|
**第 2 轮「`\pi=v$` 可逆」** | **撤回（`[NG]$`）** |
**修正：`\pi=v^2$` 可逆 + 平稳** | **`[T]$`**（数值 `1.4\times10^{-17}$`） |
**Poincaré 恒等式（`\pi=v^2$`）** | **`[T]$`**（40/40，`\le2.2\times10^{-16}$`） |
**`\pi=v^2$` = Born 规则/基态测度** | **`[T]$`（结构解释）** |
**`2\tau$` 界（修正证明）** | **`[T]$`** |
**第 3–4 轮 `\tau$` vacuousness（平移不变）** | **不受影响**（用的是 `\tau$` 的 max 定义，与权重无关） |

---

## §6 下一手

**修正后谱型路线是干净的：**

$$\textbf{(C2)}\iff\mathrm{Gap}_{\rm Poincar\acute e}(\pi=v^2)\ \ge\ m_0\gt0\quad\text{一致于 }a$$

**下一轮：**

1. **在**我的模型**（非单点 `jm$`-截断）上算 `\mathrm{Gap}_{\rm Poincar\acute e}$ 的 `\beta$`-依赖；**
2. **造 Poincaré 不等式的**局域化**证明：用 `P=D^{-1}TD/\lambda_1$` 的"条件期望"分解（按空间切片/链分组），把 `\mathrm{Var}_\pi$` 分解成局部方差之和，每项用局部的 `\mathrm{Gap}$` 控制。**

**（模型限制不变：不碰单点 `L=(1,1,1,1)$` 的 `jm$`-截断、`S_4$`-扫描、`jm\to\infty$`。）**
