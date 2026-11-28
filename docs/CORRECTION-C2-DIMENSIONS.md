# ★★ 重大修正：`(C2)` 的正确形式是 `m_{\rm lattice}\ge m_0\cdot a$`，不是 `m_{\rm lattice}\ge m_0$`

> (C1)+(C2) 攻关第 6 轮（goal `goal-7ad12799`）。
> 本轮修正 `docs/C1C2-CHAIN.md` §6 的**引理 (UG)**：原表述漏了 `1/a$` 的量纲因子，导致靶被定成**不可证的过强形式**。
> 修正后 `(C2)` 变成**可证的形式**，并**可被现有数据检验**。

---

## §1 错误的来源

**`C1C2-CHAIN.md` §6 写的（**错**）：**

$$\text{「引理 (UG)}:\ \exists m_0\gt0:\ \lambda_2(a,\beta(a))\le e^{-m_0}\ \text{对一切充分小的 }a\text{」}$$

**这等价于「`m_{\rm lattice}=-\ln(\lambda_2/\lambda_1)\ge m_0$`」——即要求格点隙**在连续极限端不趋于 0**。**

**⚠️ 这是**量纲错误**：格点隙（无量纲）必须随 `a\to0$` 趋于 0。**

---

## §2 正确的量纲链

**OS 重构的约定：`Z=\Tr(T^N)$`，`\langle O(x)O(0)\rangle=\langle\Omega|OT^xO|\Omega\rangle/\lambda_1^x$，且**

$$T\ =\ e^{-a\,H}\qquad\Longrightarrow\qquad \lambda_k\ =\ e^{-aE_k}$$

**⇒**

$$\boxed{\ m_{\rm lattice}\ :=\ -\ln\frac{\lambda_2}{\lambda_1}\ =\ a\,(E_1-E_0)\ =\ a\cdot m_{\rm phys}\ }$$

$$\boxed{\ m_{\rm phys}\ =\ \frac{m_{\rm lattice}}{a}\ }$$

### 与指数聚类定理的相容性（`[T]$`，无问题）

$$|G_c(x)|\le\|O\|^2e^{-m_{\rm lattice}\,x}\qquad(x\ \textbf{格点单位})$$

**物理距离 `x_{\rm phys}=a x$`：**

$$e^{-m_{\rm lattice}x}=e^{-(m_{\rm lattice}/a)x_{\rm phys}}=e^{-m_{\rm phys}x_{\rm phys}}\quad\checkmark$$

**⇒ 第 324 轮的谱分解定理**按格点单位表述是正确**的，不需要改。**

---

## §3 修正后的 `(C2)$`

$$\boxed{\ \textbf{(C2)}\quad \Longleftrightarrow\quad \exists\,m_0\gt0:\quad \frac{-\ln\big(\lambda_2/\lambda_1\big)}{a(\beta)}\ \ge\ m_0\quad\textbf{沿轨迹}\ }$$

**等价于（`[T]$`）：**

$$\boxed{\ m_{\rm lattice}\big(a\big)\ \ge\ m_0\,a\ }$$

**⇒ 要求是「格点隙**至少与格距同步缩小**」，**不是**「不缩小」。**

**这是**弱得多、也正确得多**的靶。**

---

## §4 为什么还**必须**有上界（否则 (C1) 失败）

**若 `m_{\rm lattice}/a\to\infty$`，则连续理论没有有限质量的态 ⇒ 重构出的理论**平凡**（无内容）⇒ `(C1)$` 的「非平凡」失败。**

**⇒ 正确的 `(C2)+(C1) 非平凡` 是：**

$$\boxed{\ 0\ \lt\ \liminf_{\beta\to\infty}\frac{m_{\rm lattice}}{a}\ \le\ \limsup_{\beta\to\infty}\frac{m_{\rm lattice}}{a}\ \lt\ \infty\ }$$

**⇒ 既要有下界（有隙），又要有上界（非平凡）。**

---

## §5 与渐近自由标度的对接（`[T]$` 结构）

**渐近自由：**

$$a(\beta)\ \sim\ \Lambda^{-1}\,e^{-\beta/(8b_0)}\,\beta^{-b_1/(2b_0^2)},\qquad \text{SU(2)}:\ \frac1{8b_0}=2.691710$$

**⇒ 正确的判据（不依赖未知 `m$`）：**

$$\boxed{\ \exists\,c_1,c_2\gt0:\quad c_1\,a(\beta)\ \le\ m_{\rm lattice}(\beta)\ \le\ c_2\,a(\beta)\quad\textbf{沿轨迹}\ }$$

**即：格点隙必须**与格距同阶**。**

### 5.1 数值：`a(\beta)$` 的量级

| `\beta$` | `a\Lambda$`（`\exp$` 型 × 幂） | 相对于 `\beta=1$` |
|---|---|---|
`0.5$` | `5.83\times10^{0}$` | `86.0$` |
`1.0$` | `6.78\times10^{-2}$` | `1$` |
`1.5$` | `2.86\times10^{-3}$` | `0.042$` |
`2.0$` | `2.05\times10^{-4}$` | `0.0030$` |
`2.5$` | `1.96\times10^{-5}$` | `2.9\times10^{-4}$` |
`3.0$` | `2.25\times10^{-6}$` | `3.3\times10^{-5}$` |

**⇒ 从 `\beta=1$` 到 `\beta=3$`，`a$` 缩小约 `3\times10^{4}$` 倍。**

**⇒ 正确的 `(C2)` 要求 `m_{\rm lattice}$` 也缩小约 `3\times10^{4}$` 倍。**

---

## §6 这对**已有数据**意味着什么（诚实，但不越界）

**主对话的分叉在单点模型上算的 `ma$`：`\beta=1$` 时 `2.67$`、`\beta=3$` 时 `0.10$` —— 只缩小 `27$` 倍。**

**⇒ `m_{\rm lattice}/a$` 在该玩具模型上**发散**（`\beta$` 从 1 到 3，增大 `\sim10^{3}$` 倍）。**

**⇒ 该玩具模型**不满足** §4 的上界条件 ⇒ 它的连续极限会平凡。**

**⚠️ 但这是**该模型**的性质（也与 `jm$`-不收敛一致），**不是** (C2) 的一般障碍。**

**⇒ **本节只记录量纲事实，不评价其他分支的模型。**（`docs/FORK-COORDINATION.md` 的边界仍有效。）**

---

## §7 本轮状态

| 件 | 判 |
|---|---|
**`C1C2-CHAIN.md` §6 的 (UG)** | **撤回（量纲错误 `[NG]$`）** |
**修正：`m_{\rm phys}=m_{\rm lattice}/a$**` | **`[T]$`**（OS 约定） |
**`(C2)\iff m_{\rm lattice}\ge m_0a$**` | **`[T]$`** |
**非平凡性 `\Rightarrow$` 还需上界 `m_{\rm lattice}\le c_2a$**` | **`[T]$`** |
**正确判据 `c_1a\le m_{\rm lattice}\le c_2a$**` | **`[T]$`（结构）** |
**谱分解聚类定理（格点单位）** | **不受影响，`[T]$`** |
**`\tau$` 路线的关闭（第 3–4 轮）** | **不受影响** |

---

## §8 下一手

**修正后，靶变成**双边界**：`c_1a\le m_{\rm lattice}\le c_2a$`。**

**⇒ 对 (C2) 只需**下界**；对上界（非平凡性）是 (C1) 的一部分。**

**下一轮：**

1. **把 `docs/C1C2-CHAIN.md` §6 的 (UG) 就地改掉（本轮已在新文档中改正，下轮同步）。**
2. **在谱型框架（`Gap_{\rm Poincar\acute e}$，第 5 轮的 `\pi=v^2$` 版本）下，把 `m_{\rm lattice}\ge m_0a$` 写成 `\mathrm{Gap}\ge m_0a$`，并检查它是否**比原来的 (UG) 更容易**在模型上验证。**

**（模型限制不变：不碰单点 `L=(1,1,1,1)$` 的 `jm$`-截断、`S_4$`-扫描、`jm\to\infty$`。）**
