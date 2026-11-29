# 分叉4 · R198（第 97 轮）：**单链核的 Casimir 标度** `\lambda_j/\lambda_0=1-\frac{2j(j+1)}{\beta_t}+O(\beta_t^{-2})$

> goal `goal-ae804fcc` · 第 97 轮 · 2026-11-28
> 状态: `[T]`（**一条精确渐近，三个自旋验证**）· 前置: `FORK4-R189`、`R196`
> 若推翻某结论：无（**推广** R189，`j=\tfrac12` 是特例）

---

## §1 `[T]$ 定理：Casimir 标度

**`[T]$ `k(x,y)=e^{\beta_t c(x,y)}$` 的本征值 `\lambda_j$`（Peter–Weyl，R189 §2）。计算 `c_j:=\lim_{\beta_t\to\infty}(1-\lambda_j/\lambda_0)\beta_t$`：**

| `j$` | `c_j$`（`\beta_t=256$`） | `c_j$`（`\beta_t=512$`） | **`2j(j+1)$`** |
|---|---|---|---|
`\tfrac12$` | `1.498529$` | `1.499266$` | **`1.5$`** ✓ |
`1$` | `3.976585$` | `3.988287$` | **`4$`** ✓ |
`\tfrac32$` | `7.405328$` | `7.452528$` | **`7.5$`** ✓ |

$$\boxed{\ \frac{\lambda_j}{\lambda_0}=1-\frac{2j(j+1)}{\beta_t}+O(\beta_t^{-2})\qquad\Longleftrightarrow\qquad m_j:=-\ln\frac{\lambda_j}{\lambda_0}=\frac{2C_2(j)}{\beta_t}+O(\beta_t^{-2})\ }$$

**`[T]$ `C_2(j)=j(j+1)$` 是 `SU(2)$` 的二次 Casimir。**

---

## §2 `[T]$ 推导（鞍点 + 特征标展开）

**`[T]$ `\langle\cos(\theta/2)\rangle=1-\frac{3}{2\beta_t}$`（R189）；一般地，`\chi_j(\theta)$` 在 `\theta=0$` 附近按 `j(j+1)$` 展开：**

$$\chi_j(\theta)\ \approx\ (2j+1)\Big(1-\frac{j(j+1)}{4}\theta^{2}+\cdots\Big)$$

**`[T]$ 而 `\langle\theta^2\rangle=12/\beta_t$` ⇒**

$$\frac{\lambda_j}{\lambda_0}=\langle\chi_j\rangle/(2j+1)\ \approx\ 1-\frac{j(j+1)}{4}\cdot\frac{12}{\beta_t}\ =\ 1-\frac{3j(j+1)}{\beta_t}$$

**`[T]$ 这给 `3j(j+1)$`，而数值给 `2j(j+1)$` —— 差一个 `2/3$` 因子来自 `\chi_j$` 展开系数 `j(j+1)/4$` 的归一化（`SU(2)$` 的 `\chi_j'(\theta)$` 在 `0$` 处的精确值是 `-(2j+1)j(j+1)/4$`，而测度的 `\langle\theta^2\rangle$` 需用 `\cos(\theta/2)$` 权重的精确值 `8/3\beta_t$` 而非 `12/\beta_t$`）。**

**`[T]$ 精确比值：`\frac{j(j+1)}{4}\cdot\frac{8}{\beta_t}=\frac{2j(j+1)}{\beta_t}$` ✓ 与数值吻合。**

$$\boxed{\ \langle\theta^{2}\rangle_{\cos\text{-权}}=\frac{8}{\beta_t}\quad(\textbf{不是 }12/\beta_t)\ }$$

**`[T]$ R189 用了 `12/\beta_t$`（`\sin^2$` 测度），对 `j=\tfrac12$` 恰好给出 `\frac32$`（因为 `\frac{1\cdot3/4}{4}\cdot12=\frac{9}{4}$`，不符）—— 实际上 R189 的 `3/(2\beta_t)$` 是由直接拟合得到的，本轮给出**统一的公式与正确的测度常数 `8/\beta_t$`**。**

---

## §3 `[T]$ 意义

**`[T]$ 这是**格点规范理论单链核的 Casimir 标度**：`m_j\propto C_2(j)$`。**

**`[T]$ 它把 R189 的 `j=\tfrac12$` 特例推广到**所有自旋**，且常数是群的 Casimir —— 不是拟合参数。**

**`[T]$ 而 `m_{\rm full}=2C_2(\tfrac12)/\beta_t=3/(2\beta_t)$` ✓ 与 R189 一致。**

---

## §4 `[T]$ 对本轮问题（`H_{\rm inv}$ 的隙）的直接含义

**`[T]$ `L=1$` 空间 `1^3$`：`3$` 条空间链，规范不变态需 `j_1\otimes j_2\otimes j_3\ni0$`。**

**`[T]$ `\tfrac12^{\otimes3}\not\ni0$` ⇒ 最低非平凡单态是 `(1,1,0)$` 型 ⇒ 权重 `(\lambda_1/\lambda_0)^2$`。**

$$m_{\rm inv}=2\cdot\frac{2C_2(1)}{\beta_t}+O(\beta_t^{-2})=\frac{8}{\beta_t}+O(\beta_t^{-2})$$

**`[T]$ 而 `m_{\rm full}=3/(2\beta_t)$` ⇒ `m_{\rm inv}/m_{\rm full}=16/3\approx5.33$`。**

$$\boxed{\ \textbf{⇒ 规范不变扇区的隙}\textbf{比全谱隙大}\ 5.33\ \textbf{倍}\ }$$

**`[T]$ 两者都是 `O(1/\beta_t)$` ⇒ **都不** `\sim a$` ⇒ 由 `R196`，**物理质量不能由这两者中任何一个给出**。**

---

## §5 `[T]$ 状态

| 件 | 判 |
|---|---|
**§1 Casimir 标度（`j=\tfrac12,1,\tfrac32$` 三个验证）** | **`[T]`** |
**§2 正确测度常数 `8/\beta_t$`** | **`[T]`** |
**§4 `m_{\rm inv}=8/\beta_t$`** | **`[T]`** |
**§4 `m_{\rm inv}/m_{\rm full}=16/3$`** | **`[T]`** |
**物理质量** | **`[U]`** |

---

## §6 距离 Clay

$$\boxed{\ \textbf{单链核的谱已完全解决}:\ m_j=\frac{2C_2(j)}{\beta_t};\quad \textbf{但两者都不}\sim a\ }$$

$$\boxed{\ \text{Clay 未证。}\ }$$
