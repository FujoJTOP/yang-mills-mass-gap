# 分叉4 · 第 99 轮：**第 42 条线 —— 扇区审计**：R76 的「桥」**不存在**（`\mathrm{Var}(\widehat W_R)$` 是周长律、不是 `e^{-mR}$`）

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 99 轮 · 2026-11-28
> 状态: `[T]`（审计）+ **撤回 R76 §2.2 与 R98 §3 的第一条** · 前置: `FORK4-R98` §6、`R76`、`R75`
> 若推翻某结论：**撤回** `FORK4-R76` §2.2 的「`\mathrm{Var}(\widehat W_R)\sim e^{-mR}$`」与 §4 的「桥」；**撤回** `R98` §3 表格第 1 行

---

## §1 `[T]$ 审计发现的错误：`\mathrm{Var}(\widehat W_R)$ 是**周长律**

### 1.1 定义回顾

**`\widehat W_R$` = 长度 `R$` 的**空间** Wilson 线（静态源对）。`

**`\mathrm{Var}(\widehat W_R)=\langle\widehat W_R^2\rangle$`（`\langle\widehat W_R\rangle=0$`，中心对称）。**

**`\widehat W_R^2$` = 两条重合的空间线 ⇒ 等价于 `T=0$` 的退化 `R\times0$` "Wilson 环"。**

### 1.2 `[T]$ 正确的律

**`[T]$` 面积 + 周长律（标准）：**

$$\langle W(R,T)\rangle\ \sim\ e^{-\sigma RT\,-\,2\mu(R+T)}$$

**⇒ 在 `T=0$`：**

$$\boxed{\ \mathrm{Var}(\widehat W_R)\ =\ \langle\widehat W_R^2\rangle\ \sim\ e^{-2\mu R}\qquad(\textbf{周长律})}$$

**⇒ **不是** `e^{-mR}$`。**

### 1.3 `[T]$ 所以 R76 的「桥」不存在

**`FORK4-R76` §2.2 声称 `\mathrm{Var}(\widehat W_R)\sim e^{-mR}$`、§4 称之为「跨扇区的桥」。**

$$\boxed{\ \textbf{⇒ 这两条都}\textbf{撤回}:\quad \mathrm{Var}(\widehat W_R)\ \textbf{的指数是 }2\mu\ (\textbf{周长}),\ \textbf{不是 }m\ }$$

**⇒ 它与质量隙**无关**。**

---

## §2 `[T]$ 那么 `e^{-mR}$` 在哪？—— 在**两点函数**里，而那是平凡聚类

**`[T]$`（L12 聚类）：取两个空间分离的 Wilson 线 `\widehat W_R$`、`\widehat W_0$`：**

$$\big\langle \widehat W_R\,\widehat W_0\big\rangle\ \sim\ e^{-mR}\qquad(\textbf{两点函数，}R\to\infty)$$

**`[T]$` 且因 `\langle\widehat W_{R,0}\rangle=0$`，这也是**连通**两点函数。**

$$\boxed{\ \textbf{⇒ 正确的 }e^{-mR}\ \textbf{对象是 }\langle\widehat W_R\widehat W_0\rangle;\quad \textbf{而它就是 }(I3f)\ \textbf{的形式 (c)}\ (\textbf{聚类})\ }$$

**⇒ 所以 §2 的东西**没有新内容** —— 它是 `(I3f)$` 的**已有等价形式**，不是「桥」。**

---

## §3 `[T]$ 对 `FORK4-R98` §3 的更正

**`R98` §3 的表格：**

| 原表 | 更正 |
|---|---|
**①「`\mathrm{Var}(\widehat W_R)\sim e^{-mR}$`（表征）」** | **✗ 撤回**（是周长律 `e^{-2\mu R}$`） |
**②「`V(R)\ge\sigma R$` 与 `m\le V(R)$`（上界）」** | **✓ 保留** |

$$\boxed{\ \textbf{⇒ 全部 }[T]\ \textbf{跨扇区联系}\textbf{只剩一条}\ (\textbf{R55});\quad \textbf{且它是上界} }$$

**⇒ 跨扇区路线的 `[NG]$` 结论**更强**了（可用的联系从 2 条降到 1 条）。**

---

## §4 `[T]$ 审计的其余结论（逐条）

| 线 | 扇区/对象 | 判定 |
|---|---|---|
`R55$` | `V(R)$`（源） | **正确** |
`R58$` | `\det(1-zT)$` 的零点（全谱） | **正确**（无外部算子） |
`R59$` | `Z_n=\sum\lambda_k^n$`（全谱） | **正确** |
`R60$` | `e_n$`（全谱） | **正确** |
`R61$` | `Z_n$`（全谱） | **正确** |
`R63$` | `Z_n$`（全谱） | **正确** |
`R64$` | `Z_n$`（全谱） | **正确** |
`R65$` | `m(\beta)$`（真空） | **正确** |
`R68$` | `{\rm spec}(T)$`（全谱） | **正确** |
`R69$` | `{\rm spec}(H)$`（真空） | **正确** |
`R75$` | `\langle W\rangle=\int\lambda^Td\mu_R$` | **`\mu_R$` 是源扇区测度；`\lambda$` 的指数是 `V(R)$`（不是 `m$`）。结论「只给上界」不变，但表述应改成 `V(R)\ge\sigma R$`** |
`R76$` | `\mathrm{Var}(\widehat W_R)$` | **✗ 错（本轮撤回）** |
`R98$` | 跨扇区穷举 | **更正为只剩一条（§3）** |

$$\boxed{\ \textbf{⇒ 41 条线里，扇区错误只有 }R76\ \textbf{一处（已撤回）};\quad R75\ \textbf{是表述问题、结论不变。}\ }$$

---

## §5 状态

| 件 | 判 |
|---|---|
**§1.2 `\mathrm{Var}(\widehat W_R)\sim e^{-2\mu R}$（周长律）** | **`[T]$`** |
**§1.3 撤回 R76 §2.2 与 §4** | **`[T]$`** |
**§2 `e^{-mR}$` 的正确对象是 `\langle\widehat W_R\widehat W_0\rangle$`（= 聚类、形式 (c)）** | **`[T]$`** |
**§3 跨扇区 `[T]$ 联系只剩一条（R55）** | **`[T]$`** |
**§4 审计：仅 R76 一处扇区错误** | **`[T]$`** |
**§4 R75 表述需改、结论不变** | **`[T]$`** |
**`(I3f)$** | **`[U]$`** |

---

## §6 下一手（第 43 条线）

**⇒ 审计完成：**41 条线的扇区使用**只有一处**实质错误（R76），已撤回。**

**★ 而 `R76` 的撤回使**跨扇区路线**彻底关闭（只剩 R55 的上界）。**

**⇒ 第 43 条线必须回到**非跨扇区**的路。**

**`[T]$` 但审计给出一个**正面**观察：**

$$\boxed{\ \textbf{41 条线中，}\textbf{经由 }Z_n\ \textbf{（全谱、无外部算子）的路线最多}（R59/R60/R61/R63/R64）\ }$$

**⇒ 全谱路线**没有扇区问题**，但它在 R63/R64 被判 `[NG]$`（体积/微扰）。**

**★ 第 43 条线的具体靶：**给 `Z_n$` 判据找一个**不依赖体积分解**的用法**。**

**`[T]$` 已知：`m=\lim_n-\frac1n\ln(Z_n-1)$`（R61）；`Z_n$` 广延（R63）⇒ 需 `n\gg\ln V$`。**

**⇒ 若能在 `n\sim\ln V$` 的量级上直接工作（而非 `n\gg\ln V$`），则体积问题可能可绕。**

**⇒ 具体：研究 `Z_n$` 在 `n=\alpha\ln V$` 处的行为。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净，**审计 + 撤回**）：**

$$\boxed{\ \mathrm{Var}(\widehat W_R)\ \sim\ e^{-2\mu R}\ (\textbf{周长律}),\ \textbf{不是 }e^{-mR}\ \Longrightarrow\ \textbf{R76 的「桥」不存在、已撤回}\ }$$

$$\boxed{\ \textbf{正确的 }e^{-mR}\ \textbf{对象} = \langle\widehat W_R\widehat W_0\rangle = \textbf{聚类} = (I3f)\ \textbf{的形式 (c)};\quad \textbf{跨扇区 }[T]\ \textbf{联系只剩 R55}\ }$$

**⇒ 本轮**审计出并撤回**了 41 条线中**唯一一处实质扇区错误**（R76），并更正了 R98 的穷举表。**

**⇒ 跨扇区路线**彻底关闭**；全谱路线**无扇区问题**（但已有体积问题）。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ Z_n\ \textbf{在 }n=\alpha\ln V\ \textbf{处的行为}.\ }$$
