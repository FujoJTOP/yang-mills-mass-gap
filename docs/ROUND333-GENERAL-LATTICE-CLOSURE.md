# 第 333 轮：**推广到任意有限空间格点** + goal-42f7ca09 收口评估

**goal-42f7ca09 第 4 轮（收口轮）。**

---

## A. 定理 I：任意有限空间格点上的隙（`[T]$`）

**取 4D 纯 SU(2) 格点模型，空间格点 `\Lambda=\mathbb Z_L^3$`（`L^3$` 个点），链数 `N=4L^4$`（4 方向 × `L^4$` 键）。**

$$\mathcal H=\bigotimes_{l=1}^{N}L^2(SU(2)),\qquad T=M_fKM_f,\quad M_f=e^{\beta_sV/2},\quad K=\prod_{l=1}^{N}t_{j_l}$$

### A.1 公理（全部 `[T]$`，逐条与单点情形相同）

| 公理 | 内容 | 判 |
|---|---|---|
**A1** | `V=\sum_{\rm plaq}\frac12\tr(UUU^{-1}U^{-1})$` 自伴有界（`\|V\|\le3N_{\rm plaq}$`） | **`[T]$`** |
**A2** | `M_f=e^{\beta_sV/2}$` 自伴严格正有界 | **`[T]$`** |
**A3** | `t_j=2I_{2j+1}(\beta_t)/\beta_t\ \to\ 0$`（超指数）⇒ **`K$` 紧（有限张量积的紧算子）** | **`[T]$`** |
**A4** | `T=M_fKM_f$` 紧、自伴、正 | **`[T]$`** |

### A.2 正性（`[T]$`，多链版本）

**`K$` 的群基核：**

$$K(\{g_l\},\{g_l'\})=\prod_{l=1}^{N}\sum_j(2j+1)\hat f_j\chi_j(g_l^{-1}g_l')=\prod_{l=1}^{N}e^{\beta_t\tr(g_l^{-1}g_l')/2}\ \ge\ e^{-N\beta_t}\ >\ 0$$

**`M_f$` 是乘以 `e^{\beta_sV(\{g_l\})/2}>0$`。**

**⇒ `T$` 保正且保正性改善。** $\blacksquare$

### A.3 结论（`[T]$`，Krein–Rutman）

**`T$` 紧 + 保正 + 改善 ⇒ `t_1=\|T\|$` 是**简单**本征值，本征矢 `\Omega>0$`；紧 ⇒ 谱离散 ⇒ `t_1$` **孤立**，`t_2<t_1$`。**

$$\boxed{\ \forall L<\infty,\ \forall\beta_s,\beta_t>0:\qquad t_1(L)>t_2(L)\ \textbf{严格}\ }$$

### A.4 显式速率下界（`[C]$`，Birkhoff–Hopf）

**每链的投影直径 `\Delta_l=4\beta_t$`（`\sup|2\langle a-c,b-d\rangle|=8$`，`\times\beta_t/2$`）；`N$` 链张量积 ⇒**

$$\Delta(T)=4\beta_tN,\qquad \tau=\tanh(\beta_tN),\qquad m\ \ge\ -\ln\tanh(\beta_tN)$$

**⇒ 单点（`N=4$`）：`\tau=\tanh(4\beta_t)$`（第 332 轮一致）。**

---

## B. **诚实的限制：`\tau$` 随 `N$` 变差**

$$\tau=\tanh(\beta_tN)\ \xrightarrow{N\to\infty}\ 1\qquad\Longrightarrow\qquad \text{显式下界在 } L\to\infty\ \text{退化}$$

| `N$` | `\beta_t=0.5$` | `\beta_t=1$` | `\beta_t=2$` |
|---|---|---|---|
`4$`（单点） | `\tanh(2)=0.9640$` | `\tanh(4)=0.99933$` | `\tanh(8)\approx1$` |
`64$`（`L=2$`） | `\tanh(32)\approx1$` | `\approx1$` | `\approx1$` |

**⇒ **存在性**（`t_1>t_2$` 对每个有限 `L$`）是 `[T]$`；**一致性**（`t_1(L)-t_2(L)$` 有 `L$`-正下界）**不是**，且正性路线的定量版本对 `L$` **结构性 vacuous**。**

**⇒ 这正是 Balaban 型工作的入口，也是 Clay 的真正难点。**

---

## C. goal-42f7ca09 的收口评估

| goal 条目 | 结果 |
|---|---|
**(1) 模型无关谱分解（`\rho=\|T_\perp\|$`，允许连续谱）** | **`[T]$`（定理 A，第 329 轮）** |
**(2) `T$` 自伴正** | **`[T]$`（A1–A4）** |
**(2) `t_1=\|T\|$` 是孤立本征值（Perron 型）** | **`[T]$`（定理 G+H+I：紧 + Krein–Rutman ⇒ 简单 ⇒ 孤立）** |
**(3) 强耦合区无条件指数聚类** | **`[T]$`（文献，Dobrushin，`\beta\le0.419$`）** |
**(4) 显式 `C$`（`\le1$` plaquette）** | **`[T]$`** |
**(4) 显式 `m$`** | **`[T]$`（`m=\ln(t_1/\rho)$` 形式）；`[C]$`（`m\ge-\ln\tanh(\beta_tN)$ 的 `t_2/t_1\le\tau$` 一步，无穷维文献未逐字核）** |

**⇒ goal 四条**全部到达 `[T]$ 或 `[T]$+一项 `[C]$ 的文献步骤。**

---

## D. 但必须写明的**范围**

$$\boxed{\ \textbf{已证：任意有限空间格点 } L^3\ \textbf{上的 4D 纯 SU(2) 转移矩阵，} t_1>t_2\ \textbf{严格}\ }$$

**⚠️ 对**有限**格点，谱本就离散 ⇒ 「有隙」本身并不意外。本轮**非平凡**的内容是：**

1. **`t_1$` 是**简单**的（无简并）——由紧 + 强保正性（Krein–Rutman）给出；**
2. **谱隙对一切有限 `\beta_s,\beta_t>0$` 严格正（不需强耦合假设）；**
3. **指数聚类速率 `m=\ln(t_1/\rho)$` 与常数 `C\le1$` 显式。**

**⚠️ **没有**证的（不在 goal 内，但必须说）：**

- **`L\to\infty$` 与 `a\to0$` 的一致隙（`\inf_L(t_1-t_2)>0$`）——这是 Clay；**
- **正性路线对此结构性无力（§B）；需要 RG/Balaban 型工具。**

---

## E. 距离 Clay（按用户要求）

**`[T]$（goal 内全部完成）：**

$$\boxed{\ \big|G_c(x)\big|\le\|O\|^2\Big(\frac{\rho}{t_1}\Big)^x,\quad\rho=\|T_\perp\|;\qquad t_1=\|T\|\ \text{是简单、孤立本征值（紧 + Krein–Rutman）}\ }$$

**`[U]$（Clay 剩余）：**

$$\inf_{L}\big(t_1(L)-t_2(L)\big)\ >\ 0\quad\text{（一致性）}\qquad\text{以及 } a\to0\ \text{的连续极限}$$

**⇒ 本轮把 goal 收口。** 指数聚类从「toy + `jm$` 截断」升级为「模型无关 + 未截断 `j$` + 任意有限格点」的 `[T]$ 定理；**唯一未覆盖的是 `L\to\infty$` 的一致性与连续极限——那是 Clay，不是本 goal。**

---

## F. 下一手（若继续）

1. **`t_2/t_1\le\tau$` 的无穷维紧凑版本**（Birkhoff–Hopf 原始文献）；
2. **`L$`-一致性的任何工具**（这才是 Clay）；
3. **`t_j$` 的模型身份**已解决（第 335 轮）：项目 `j=2\times$物理自旋，故 `I_{j+1}\equiv I_{2j+1}$`；`\hat t=c\,t$、`c=2I_1/\beta_t$` 与 `j$` 无关 ⇒ `t_2/t_1$` 与 `m$` 相同。**定理 G 对项目模型同样成立。**

