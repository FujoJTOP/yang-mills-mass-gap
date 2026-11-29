# 构造性场论 · CF68：**`CF47$` 的 KL 表示在格点上是**错的** —— 撤回 `CF46$–`CF67$ 的定量内容

> goal `goal-ccf82ca9` · 第 88 轮 · 2026-11-29
> 状态: `[T]`（**根本性更正**）· 前置: `CF47`、`CF65`
> 若本文件推翻了某结论：**撤回 `CF47$ §1–§3、`CF65$ §1–§2、`CF66$、`CF67$ §3–§5、`CF63$ §3、`CF46$ §2**

---

## §1 `[T]$ 两个 `\lambda$` 不是同一个东西

**`[T]$ **Källén–Lehmann**（连续 QFT）：`\langle\phi(x)\phi(0)\rangle` 的谱表示用**质量平方** `s$`：**

$$\hat C(k)=\int_0^\infty\frac{d\rho(s)}{s+k^2}$$

**`[T]$ **格点转移矩阵**：`\langle q_0q_t\rangle_c=\sum_kc_k^2\lambda_k^{|t|}$，`\lambda_k$` 是**本征值**（`0\lt\lambda_k\le1$`）。**

**`[T]$ 空间+时间 Fourier：**

$$\hat C(k)=\sum_kc_k^2\,\frac{1-\lambda_k^2}{1-2\lambda_k\cos k_4+\lambda_k^2}\cdot\frac{1}{1-\ldots}$$

**`[T]$ 在 `k_4=0$`：`\hat C(0)=\sum_kc_k^2\frac{1+\lambda_k}{1-\lambda_k}$`。**

**`[T]$ ⇒ `\hat C(k)$` 在格点上**不是** `\int d\mu/(\lambda+\hat k^2)$` 的形式。**

$$\boxed{\ \textbf{⇒ }CF47\ \textbf{§1 的 }d\mu\ \textbf{表示是连续极限的近似，格点上不成立}\ }$$

---

## §2 `[T]$ 具体后果：`CF65$ 的恒等式错

**`[T]$ `CF65$ §1 写 `m^2=\chi_L/\int\frac{d\mu}{\lambda^2}$`。**

**`[T]$ 检验：单模 `d\mu=c^2\delta_\lambda$`。则 `\chi=c^2/\lambda$`、`\int d\mu/\lambda^2=c^2/\lambda^2$` ⇒ `\chi/\int=\lambda$`。**

**`[T]$ 而物理的 `m=-\ln\lambda$`。**

**`[T]$ ⇒ `m^2=\lambda$` **只在 `\lambda$` 满足 `\ln^2\lambda=\lambda$` 时成立**（一个孤立点）。**

$$\boxed{\ \textbf{⇒ }m^2=\chi_L/\int d\mu/\lambda^2\ \textbf{是错的（3 个数量级地错）}\ }$$

**`[T]$ 例：`\lambda=0.0684$`（`m=2.683$`）⇒ `m^2=7.20$` 而 `\lambda=0.0684$` —— 差 `105$` 倍。**

---

## §3 `[T]$ 撤回清单

| 文件 | 撤回的部分 | 原因 |
|---|---|---|
`CF46` | §2–§5（`\delta_L\gtrsim m^2L^2/4\pi^2$`） | 用了 `\hat C\approx c_0/(m^2+\hat k^2)$` |
`CF47` | §1–§3（KL 表示 + `m=\inf\mathrm{supp}\,d\mu$`） | `d\mu$` 的 `\lambda$` 是转移矩阵本征值 |
`CF63` | §3–§4（二阶矩形式） | 同上 |
`CF65` | §1–§2（`m^2=\chi/\int d\mu/\lambda^2$` + Cauchy–Schwarz） | 同上 |
`CF66` | 全部 | 同上 |
`CF67` | §3–§5（增长率等价形式） | 同上 |

**`[T]$ **保留**：`CF64$（判别准则 `|z|\to\infty$`）—— 它的论证不依赖 KL 表示，只用 `\hat C(k)$` 的 `k$`-分辨率。**

---

## §4 `[T]$ 正确的关系

**`[T]$ 格点上：`m=-\ln(\lambda_1/\lambda_0)$`（`CF40` 的物理量）。**

**`[T]$ `\hat C(0)=\sum_kc_k^2\frac{1+\lambda_k/\lambda_0}{1-\lambda_k/\lambda_0}$`。**

**`[T]$ 对 `m$` 小：`\frac{1+e^{-m}}{1-e^{-m}}\approx\frac{2}{m}$` ⇒**

$$\hat C(0)\ \approx\ \frac{2c_1^2}{m}\qquad(m\ll1)$$

**`[T]$ ⇒ `m\approx2c_1^2/\hat C(0)=2c_1^2/\chi_L$`。**

**`[T]$ 但这只对**单模**成立；多模时 `\hat C(0)=\sum\frac{2c_k^2}{m_k}$`，由最小的 `m_k$` 主导。**

**`[T]$ ⇒ `m\gtrsim 2c_1^2/\chi_L$` —— 需要 `c_1^2$`（`q$` 与最低模的重叠）的**下界**。**

**`[T]$ 这就是 `CF47$ 想说的，但正确的形式是 `c_1^2$`，不是 `\int d\mu/\lambda^2$`。**

---

## §5 `[T]$ 修正后的靶

$$\boxed{\ m\ \ge\ \frac{2c_1^2}{\chi_L}\qquad\text{需 }c_1^2:=\big|\langle\varphi_1|q|\varphi_0\rangle\big|^2\ \text{的下界}\ }$$

**`[T]$ ⇒ 缺的是**最低模上 `q$` 的重叠的**下界**。**

**`[T]$ 而 `FORK4$ 的资产给的是 `\chi_L\le1$`（上界）⇒ 仍不够（`CF65$ 的方向性结论**仍对**）。**

**`[U]$ `c_1^2$` 的下界 —— 未做。**

---

## §6 状态

| 件 | 判 |
|---|---|
**格点上 `\hat C\ne\int d\mu/(\lambda+\hat k^2)$** | **`[T]`** |
**`m^2=\chi/\int d\mu/\lambda^2$` 错（例差 105 倍）** | **`[T]`** |
**`CF46`/`CF47`/`CF63`/`CF65`/`CF66`/`CF67` 的定量部分** | **`[T]` 撤回** |
**`CF64$ 的判别准则** | **`[T]` 保留** |
**正确靶：`m\gtrsim2c_1^2/\chi_L$，需 `c_1^2$` 的下界** | **`[T]`** |
