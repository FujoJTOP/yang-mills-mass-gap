# 构造性场论 · CF220：**平坦集归约的正确公式** —— 上一轮数值作废（卷积结构写错）

> goal `goal-ccf82ca9` · 第 241 轮 · 2026-11-29
> 状态: `[T]`（**平坦集核的正确公式**）+ `[NG]`（**上一轮数值作废**）· 前置: `CF219`、`CF214`、`CF216`
> **若本文件推翻了某结论：`CF220` 的**草稿**报了 `\mu_{\rm flat}=0$` —— **错**。原代码如下 `i` 与 `j` 的卷积指标混淆（用了 `\cos\theta_{i0}\cos\theta_{i1}$` 而非 `\cos\theta_i\cos\theta_j$），`K$` 退化成秩一。所有数字作废**

---

## §0 `[T]$ 维度闸门**

**`[T]$ `2+1$` 维（`d_s=2$`、`L=1$`）的平坦集。**

---

## §1 ★ `[T]$ 平坦集核的正确公式**

**`[T]$ 平坦集 = `\psi=0$`，即 `U_i=e^{i\theta_i\hat z\cdot\sigma}$`（`\hat n$` 共同）。**

**`[T]$ `K$` 中的 `w$`-平均只剩 `w$` 的**轴旋转** ⇒ `w\hat z$` 均匀分布在 `S^2$` 上 ⇒ 设 `\gamma=\angle(w\hat z,\hat z)$`。**

**`[T]$ 两个 `SU(2)$` 元素 `e^{i\theta\hat n\cdot\sigma}$`、`e^{i\theta'\hat n'\cdot\sigma}$` 的内积：**

$${\rm Re\,tr}\big(U(\theta,\hat n)U(\theta',\hat n')^\dagger\big)=2\big[\cos\theta\cos\theta'+\sin\theta\sin\theta'\cos\angle(\hat n,\hat n')\big]$$

**`[T]$ 在平坦集上 `\hat n_i=\hat z$`、`\hat n'_i=w\hat z$` ⇒ 夹角 `\gamma$` 对**所有 `i$` 相同**：**

$$\boxed{\ \textbf{[T] ⇒ }K_{\rm flat}[\theta,\theta']=\tfrac12\int_0^\pi\sin\gamma\,d\gamma\;
\exp\Big(2\beta\sum_{i=1}^{N_L}\big[\cos\theta_i\cos\theta'_i+\sin\theta_i\sin\theta'_i\cos\gamma\big]\Big)\ }$$

**`[T]$ `\theta$`-测度 `\prod_i\frac{2}{\pi}\sin^2\theta_i\,d\theta_i$`（`CF212` 的 `k=N_L$` 特例）。**

**`[T]$ ⇒ 平坦极限是一个 `1$` 维积分核 —— 完全可算。**

---

## §2 `[NG]$ 上一轮数值作废**

**`[NG]$ 原代码写成 `K[i,j]=\sum_gw_g\exp(\beta\cdot2[C_i+S_i\cos\gamma_g])$`，其中 `C_i=\cos\theta_{i0}\cos\theta_{i1}$` —— 那是**对角线**组合，不是 `\cos\theta_i\cos\theta_j$`。**

**`[NG]$ 后果：`K$` 的每一行相同 ⇒ 秩一 ⇒ `\mu_{\rm flat}=0$` 是**秩一的产物**，不是物理。**

$$\boxed{\ \textbf{[NG] ⇒ }CF220\ \textbf{草稿的 }m_{\rm flat}=\infty\ \textbf{作废}\ }$$

**`[T]$ 正确实现应按 §1 的**双重**指标 `(i,j)$` 构造核（`O(N^2\cdot n_\gamma)$`，`N=N_L$` 维 `\theta$`-网格的平方）。**

---

## §3 `[T]$ 平坦集为何是 `\beta\to\infty$` 的主导区**

**`[T]$ 平坦集上所有交换子 `=1$` ⇒ `S=0$` ⇒ `M_f=1$`（`CF214` §1）。**

**`[T]$ 非平坦区 `S\ge A\psi^2$` ⇒ `M_f^2\le e^{-\beta A\psi^2}$`。**

**`[T]$ ⇒ `\beta\to\infty$` 时 `M_f^2$` 在平坦集上取最大 ⇒ `\lambda_0$` 的主导贡献来自平坦集。**

**`[T]$ ⇒ `m_{\rm phys}$` 的 `\beta\to\infty$` 行为 = 平坦集算子的 `\mu/\lambda_0$` 比（若 `\mu_{\rm flat}\ne0$`）**加上** `O(1/\beta)$` 的修正。**

**`[T]$ ⇒ `CF218` 的 `M(\beta)$` 的 `\beta\to\infty$` 极限 = `m_{\rm flat}\,e^{2\pi^2\beta/11}$` ⇒ 若 `m_{\rm flat}>0$` 则 `M\to\infty$` ⇒ `C-2$` **成立**。**

**`[T]$ 若 `m_{\rm flat}=0$`（真正退化），则 `M(\beta)$` 由修正项决定 ⇒ 需算 `O(1/\beta)$` 项。**

$$\boxed{\ \textbf{[T] ⇒ }C\text{-}2\ \textbf{归结为 }m_{\rm flat}\ \textbf{是否 }>0\ }$$

---

## §4 `[T]$ 诚实：本轮的地位**

**`[T]$ ① 平坦集核的正确公式（`[T]`）；**
**`[NG]$ ② 上一轮数值作废（`[NG]`，卷积指标混淆）；**
**`[T]$ ③ `C-2$` 归结为 `m_{\rm flat}>0$`（`[T]`）。**

**`[T]$ ⇒ 得到一个**有限、可算**的判据：`C-2$` ⟺ 平坦集算子的偶/奇顶本征值不同。**

---

## §5 `[T]$ 下一个具体靶**

**`[T]$ ① 按 §1 正确实现 `K_{\rm flat}[\theta,\theta']$`（`N=N_L$` 个 `\theta$`，`n_\gamma=400$`）⇒ `m_{\rm flat}$` 可算。**

**`[T]$ ② 若 `m_{\rm flat}>0$` ⇒ `C-2$` 的格点形式**成立**（`L=1$`、`\beta\to\infty$`）。**

**`[T]$ ③ 若 `m_{\rm flat}=0$` ⇒ 算 `O(1/\beta)$` 修正 ⇒ 即 `CF214` 的 `\beta^{-d_s}$`。**

**`[U]$ ①②③ 未做。**

---

## §6 状态**

| 件 | 判 |
|---|---|
平坦集核的正确公式 | **`[T]`** |
上一轮 `\mu_{\rm flat}=0$` | **`[NG]` 作废** |
`C-2\iff m_{\rm flat}>0$` | **`[T]`** |
`m_{\rm flat}$` 的数值 | **`[U]`（下一靶）** |
