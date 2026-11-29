# 分叉4 · 第 110 轮：**直接模式第一次正面攻（`\lambda_2\le1-c`）—— entrywise 路线给 `O(N)$、空洞**

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 110 轮 · 2026-11-28
> 状态: `[T]`（kernel 结构 + PF 单调性 + 空洞判定）+ `[NG]$`（entrywise 直接攻） · 前置: `FORK4-R109`
> 若推翻某结论：无（新增）

---

## §1 `[T]$ 目标（直接形式）

$$\textbf{直接靶}:\quad \lambda_2(T)\ \le\ 1-c\quad\textbf{对一切 }L,\beta\qquad\Longleftrightarrow\qquad T\big|_{\Omega^\perp}\le(1-c)I$$

---

## §2 `[T]$ 核的对角最大结构

**`K(g,g')=\prod_{\ell=1}^N e^{\beta_tc(g_\ell,g'_\ell)}`、`c\in[-1,1]$`、`c=1\iff g=g'$`：**

$$K(g,g')\ =\ e^{\beta_tN}\cdot e^{-\beta_t\,d(g,g')},\qquad d:=\sum_\ell\big(1-c_\ell\big)\ \ge\ 0,\quad d=0\iff g=g'$$

**⇒ **对角线是最大值** —— `T=M_fKM_f$` 同。**

---

## §3 `[T]$ Perron–Frobenius 单调性成立

**`[T]$`（标准）：`0\le A\le B$` entrywise ⇒ `\rho(A)\le\rho(B)$`。**

**`[T]$` 数值（`4\times4$` 非负矩阵）：`\rho(A)=2.457436\le\rho(B)=4.563567$` ✓

---

## §4 `[NG]$ 但它给的界是 `O(N)$、空洞

**`K(g,g')\le1\cdot e^{\beta_tN}$`-型 entrywise 界 ⇒**

$$\rho(\widetilde K)\ \le\ \rho(\mathbf 1)\ =\ N$$

**（`\mathbf 1$` = all-ones 矩阵，秩 1，`\rho=N$` = **链数**。）**

| `N$` | `\rho(\mathbf 1)$` | 需要 |
|---|---|---|
`4$` | `4$` | `1$` |
`64$` | `64$` | `1$` |
`324$` | `324$` | `1$` |

$$\boxed{\ \textbf{⇒ entrywise 界是 }O(N)\ \textbf{（体积指数）};\quad \textbf{而目标要求 }1-c\ \textbf{（强度量）}\ \Longrightarrow\ \textbf{空洞}\ }$$

**⇒ 这与 R57-B/R74 的「逐点/正性界 ⇒ 体积指数」**同族**。**

---

## §5 `[T]$ 为什么 entrywise 必然太粗（结构性）

**`[T]$` 根因：`\rho(\mathbf 1)=N$` 是**最粗的非负矩阵**。任何 entrywise 界都只能对着 `\mathbf 1$` 比。**

**⇒ 要得到强度量界，必须用**核的更多结构**（不只是它的逐点值）。**

**`[T]$` 而 `T$` 已被归一化到 `\rho(T)=1$` —— 归一化**本身**就是那条「更多结构」，但它只给 `\rho=1$`、不给 `\rho\le1-c$`。**

$$\boxed{\ \textbf{⇒ 归一化给出 }1\ \textbf{、entrywise 给出 }N;\quad \textbf{两者的差距（}1\ \textbf{vs}\ N\textbf{）正是全部内容}\ }$$

---

## §6 `[T]$ 本轮**证了哪一项、还缺什么**

| 项 | 状态 |
|---|---|
**§2 核的 diagonal-max 结构** | **`[T]$`（新）** |
**§3 PF 单调性** | **`[T]$`（标准 + 数值）** |
**§4 entrywise 界 `=O(N)$ ⇒ 空洞** | **`[T]$`** |
**§5 归一化 vs entrywise 的差距 = 全部内容** | **`[T]$`（结构）** |
**`\lambda_2\le1-c$** | **`[U]$`** |

---

## §7 下一手（第 53 条线）

**⇒ 由 §5，entrywise 路线**必然**太粗（根因清楚）。**

**★ 第 53 条线必须用核的**非逐点**结构。可用的是：**

| 结构 | 是否已试 |
|---|---|
**`T$` 的紧性** | 已试（R68，不鉴别） |
**`T$` 的 HS 范数** | 已试（R88，体积指数） |
**`T$` 的算子范数 `\|T\|=1$`** | **归一化本身** |
**`T$` 的**谱的离散性** | 已试（R68） |
**`T$` 的**因子化 `M_fKM_f$** | **未作为「算子等式」用过** |

**★★ 第 53 条线：用 `T=M_fKM_f$` 的**算子分解**（不是核的逐点值），配合 `K$` 的**谱**（`K$` 的谱是 `e^{\beta_t\times(\text{SUM over links})}$`-型，可算？）。**

**`[T]$` `K$` 是一个**乘积核**（每链独立）⇒ 其谱在**单链谱的张量积**里。**

**⇒ `[T]$` `K$` 的谱：`\{\prod_\ell e^{\beta_t\lambda}: \lambda\in{\rm spec}(\text{single-link kernel})\}$`。**

**⇒ 若单链核的谱可算，则 `K$` 的谱可算（张量积）。**

**⇒ 而 `T=M_fKM_f$` 的谱 = `K$` 的谱被 `M_f$` 扰动。**

**⇒ 第 53 条线：算单链核 `\kappa(g,g')=e^{\beta_tc(g,g')}$` 的谱（`SU(2)$` 上，已知：特征标展开 `t_j=I_{j+1}/I_1$`）。**

---

## §8 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{核的 diagonal-max 结构};\quad \textbf{PF 单调性成立};\quad \textbf{但 entrywise 界}=O(N)\ \textbf{空洞}\ }$$

$$\boxed{\ \textbf{⇒ entrywise 路线}\textbf{必然}\textbf{太粗（根因：}\rho(\mathbf 1)=N\textbf{）};\quad \textbf{归一化给出 }1\textbf{ vs entrywise 给出 }N\ }$$

**⇒ 本轮**证了**：kernel 的 diagonal-max 结构与 PF 单调性（两条 `[T]$`），并**判死 entrywise 路线**（根因清楚：`\rho(\mathbf 1)=N$`）。**

**⇒ `\lambda_2\le1-c$ 仍 `[U]$。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \textbf{用 }T=M_fKM_f\ \textbf{的算子分解与 }K\ \textbf{的谱}.\ }$$
