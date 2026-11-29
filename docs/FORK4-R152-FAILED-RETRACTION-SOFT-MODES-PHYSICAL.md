# 分叉4 · 第 152 轮（第 48 轮）：**「软模是纯规范」的论证失败** —— 软模是**相对规范轨道**、是物理的；**R151 的 `1/L^2$` 成立**

> goal `goal-ae804fcc` · 第 152 轮 · 2026-11-28
> 状态: `[T]`（**一个失败的更正 + 失败原因的定位**）· 前置: `R151`
> 若推翻某结论：**撤回本轮自己的更正企图**；`FORK4-R151` 的 `m_\infty\propto\beta_t/L^2$` **不变**

---

## §1 `[T]$ 我尝试的更正（**失败**）

**`[T]$` 我起初论证：`T=M_fKM_f$` 规范不变（对 `g\to\Lambda g$`），故本征函数可取规范不变；而软模 `g_x=e^{i\theta_x\cdot\sigma/2}$` 是**规范变换** ⇒ 在规范不变函数上作用平凡 ⇒ 软模非物理。**

**`[T]$` 结论会是：`R151$` 的 `1/L^2$` 是伪影、`m_\infty$` 是 `L$`-一致的。**

---

## §2 `[T]$ 这个论证**错在哪里**

**`[T]$` 关键：`K$` 的核依赖的是**相对**位形**

$$h:=g^{-1}g'\qquad\Longrightarrow\qquad C=\sum_\ell\tfrac12{\rm tr}(h_\ell)$$

**`[T]$` 而 `h$` 在**同时**左乘 `g\to\Lambda g$`、`g'\to\Lambda g'$` 下**不变** ✓**

$$\boxed{\ \textbf{⇒ }h\ \textbf{不是规范自由度，而是}\textbf{相对规范轨道}\ (\textbf{gauge orbit 之差})\ }$$

**`[T]$` 所以缓慢变化的 `h$`（`h_\ell\approx1+\tfrac i2\Delta\theta\cdot\sigma$`）**不是**把 `g$` 做规范变换得到的，而是把 `g,g'$` **相对**地错开。**

$$\boxed{\ \textbf{⇒ 软模是}\textbf{物理的}（\textbf{相对错开}）;\quad \textbf{我的更正}\textbf{失败}\ }$$

---

## §3 `[T]$ 正确的结构：`K|_{\rm flat}$` **确实是卷积**

**`[T]$` 因 `C$` 只依赖 `h=g^{-1}g'$`，`K|_{\rm flat}$` 是 `SU(2)^V$` 上的**左不变卷积** ⇒ 由 **Peter–Weyl** 对角化。**

**`[T]$` 其低模 = 缓慢变化的 `h$` ⇒ `C\approx N_\ell-\tfrac18\sum_\ell|\Delta\theta_\ell|^2$` ⇒**

$$\boxed{\ \lambda_2/\lambda_1\ \approx\ \exp\!\Big(-\frac{\beta_t}{4}\cdot\frac{3\cdot d\cdot(2\pi)^2}{L^2}\Big)\ \Longrightarrow\ m_\infty\ \propto\ \frac{\beta_t}{L^2}\ }$$

**`[T]$` 与本轮失败的更正相反，`R151$` 的 `1/L^2$` **成立**。**

---

## §4 `[T]$ 而且这与物理一致

**`[T]$` `(I3f)$` 要求 `m/√σ\to C'\gt0$` ⇒ `m$` 必须 `L$`-一致（在 `L\to\infty$` 后）。**

**`[T]$` 而 `m\ge m_\infty\propto\beta/L^2$` **不**给 `L$`-一致。**

**`[T]$` 这在逻辑上是**自洽的**：若 `m_\infty$` 是 `L$`-一致的正数，那就会**禁止** `m\to0$`，而那是 **D2** 明令错误的方向。**

$$\boxed{\ \textbf{⇒ }m_\infty\ \textbf{必须是 }L\textbf{-依赖的（且随 }L\ \textbf{降）};\quad \textbf{否则违反 D2}\ }$$

**`[T]$` 所以 `1/L^2$` 不但**成立**，而且是**必需的**。**

---

## §5 `[T]$ 本轮**证了什么、还差什么**

| 件 | 状态 |
|---|---|
**§1 我的更正企图** | **`[T]$`（形式）** |
**§2 失败原因：`h$` 是相对轨道、非规范自由度** | **`[T]$`** |
**§3 `K|_{\rm flat}$` 是左不变卷积（Peter–Weyl）** | **`[T]$`** |
**§3 `m_\infty\propto\beta_t/L^2$`** | **`[T]$`** |
**§4 `m_\infty$` 必须 `L$`-依赖，否则违反 D2** | **`[T]$`** |
**`L$`-一致的下界** | **`[U]$`** |
**`m\ge c\,a$`** | **`[U]$`** |

---

## §6 下一手（第 49 轮，具体）

**⇒ 由 §4，`m_\infty$` **必须** `L$`-依赖。所以 `m\ge m_\infty$` 这条路**永远**给不出 `L$`-一致的下界 —— 与 `m_\infty$` 的具体形式无关。**

**`[T]$` 这是一个**结构性**的排除：任何形如 `m\ge\text{（}L\text{ 的某个极限）}` 的下界都不行。**

**★★ 第 49 轮：需要**不取极限**的下界 —— 即把 `m(\beta,\beta)$` 与**同一 `L$`** 的某个量比较。**

**`[T]$` 现成工具：精确梯度恒等式（R117）与精确边界公式（R116）—— 它们**不含** `L$` 的极限。**

**`[T]$` 具体：`m(\beta,\beta)=-\ln t_{1/2}(\beta)+2\int_0^\beta(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2)d\beta_s'$`。**

**`[T]$` 需要**同一 `L$`** 上被积函数的**下界**。**

**`[T]$` R133 已证：被积函数**无一致符号** ⇒ 无点态下界。**

**★★ 所以第 49 轮必须找**积分**层次的下界（不是点态）。**

**`[T]$` 候选：`\int_0^\beta(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2)d\beta_s'` 的整体行为 —— 由 `m$` 关于 `\beta_s$` 的**单调性**（R136）它非正。**

**⇒ 需要它的**下界** ⇒ 等价于 `m_\infty$` ⇒ 循环。**

**⚠️ 所以要换一个**不经过 `\beta_s$` 积分**的量。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净，**一个失败的更正 + 失败原因的严格定位 + 一条结构性排除**）：**

$$\boxed{\ h=g^{-1}g'\ \textbf{是}\textbf{相对规范轨道}\ (\textbf{物理}),\ \textbf{不是规范自由度} \Longrightarrow \textbf{软模物理} \Longrightarrow \frac{\beta_t}{L^2}\ \textbf{成立}\ }$$

$$\boxed{\ \textbf{⇒ }m_\infty\ \textbf{必须 }L\textbf{-依赖（否则违反 D2）} \Longrightarrow \textbf{「}m\ge m_\infty\textbf{」永远给不出 }L\textbf{-一致下界}\ }$$

**⇒ 本轮**没能**推翻 `R151$`，反而**确认**了它；并由此得到一条**结构性排除**：任何「与 `L$` 的某个极限比较」的下界都不可能 `L$`-一致。**

**⇒ 这把下界路线的**最后一种形式**也排除了 —— 但它同时说明：**必须留在同一 `L$` 内**。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \textbf{同一 }L\ \textbf{内的下界}.\ }$$
