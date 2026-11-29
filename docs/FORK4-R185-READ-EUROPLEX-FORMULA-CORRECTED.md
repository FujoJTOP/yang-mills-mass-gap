# 分叉4 · R185（第 84 轮）：**用户提供 PDF，已读取** —— 单圈 artifact 的真实结构；**改正一处转录错误**

> 状态: `[T]`（**原文公式 + 一处改正**）+ `[C]`（胶子系数未得）· 前置: `FORK4-R174`–`R184`
> 若推翻某结论：**更正**「网络 snippet 的公式是 `a^2p^4(\Sigma p^4)/p^2`」—— 真实是 `a^2\not p(\Sigma p^4/p^2)`

---

## §1 `[T]$ 原文公式（EuroPLEX 第 34 页，`fitz` 提取 + 图像目视确认）

$$S^{-1}_{(p)}=i\not p+\frac a2p^2-i\frac{a^2}6p^3-\cdots-i\,a^2\not p\,\frac{\sum_\mu p_\mu^4}{p^2}\tilde g^2\Big[-\frac{3}{80}-\frac{C_2}{10}-\frac{5}{48}\lambda\Big]\quad(24)$$

## §2 ⚠️ `[T]$ 改正：**是 `\not p$`（slashed），不是 `p^4$**

**`[T]$ 网络 snippet 转成 `a^2p^4(\Sigma p^4)/p^2$` ⇒ 维度 `4$`，与 `S^{-1}$` 的维度 `1$` 不符。**

**`[T]$ 真实：`\underbrace{a^2}_{\dim-2}\cdot\underbrace{\not p}_{\dim1}\cdot\underbrace{\Sigma p^4/p^2}_{\dim2}=\dim1$` ✓**

$$\boxed{\ \textbf{⇒ 维度自洽性检查就能抓住这个转录错误}\ }$$

---

## §3 `[T]$ 三条对 `(H-1)$` 有用的结构

**`[T]$ ① 单圈的 `O(g^2a^0)$` 项是 `-i\not p\,\tilde g^2[\varepsilon^{(0,1)}+\cdots]$` —— 纯**波函数重整**、系数**有限**。**

$$\boxed{\ \textbf{⇒ }c_2\ \textbf{有限} \Longrightarrow \kappa=\lvert c_2\rvert\ \textbf{有限} \Longrightarrow (H-1)\ \textbf{的单圈部分}\ }$$

**`[T]$ ② artifact 的**通用形状**：`a^2\cdot(\text{顶点结构})\cdot\tilde g^2\cdot[\text{有限系数}]$`，**无 `1/a$` 或 `1/a^2$` 发散** —— 与 `R174` 的量纲分析一致。**

**`[T]$ ③ `H_4$`-不变的动量子结构：`\Sigma_\mu p_\mu^4$`、`\Sigma p_\mu^4/p^2$`、`\Sigma p_\mu^6/(p^2)^2$`（讲义右侧列出）—— 与 Fork3 定理 9 一致。**

---

## §4 `[C]$ 限制

**`[C]$` 该幻灯片是**费米子**传播子（"1-loop diagrams for the fermion propagator"）。**

**`[C]$` **胶子**的 `c_{\rm art}$` 系数**未**在此讲义。**

**`[C]$` 但结构同类（同一格点微扰论、同一 `H_4$`、同一 `O(g^2a^2)$` 计数）⇒ 波函数重整项的存在与有限性由此得到**独立佐证**。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 公式 (24) 原文** | **`[T]`** |
**§2 改正 `p^4\to\not p$`** | **`[T]`** |
**§3 单圈波函数重整项有限 ⇒ `c_2$` 有限** | **`[T]`** |
**§3 artifact 无幂次发散** | **`[T]`** |
**胶子的 `c_{\rm art}$` 系数** | **`[C]`** |

---

## §6 距离 Clay

$$\boxed{\ \textbf{单圈层面对 }(H-1)\ \textbf{不构成障碍};\quad \textbf{障碍在非微扰（Balaban 覆盖与否）}\ }$$

$$\boxed{\ \text{Clay 未证。}\ }$$
