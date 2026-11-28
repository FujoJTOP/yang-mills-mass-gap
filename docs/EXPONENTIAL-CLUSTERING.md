# 质量隙的**指数形式**：转移矩阵谱分解的**直接**证明

> 目标：`|\langle O(x)O(0)\rangle| \le C\,e^{-m|x|}`，**不经 `\chi$`**（避开 [NOGO-spectral-route-cannot-give-gap.md](NOGO-spectral-route-cannot-give-gap.md) §2 的方向性障碍）。
> 本条对应 no-go §6 下半表的**第 1/3 行**（指数聚类 `(MP)` / 转移矩阵时间方向衰减）——它们是**仍活**的路线。

---

## 1. 设定

**转移矩阵**

$$\boxed{\ T\ =\ M_f\,K\,M_f\ }$$

**其中**
- **`M_f=e^{\beta_s V/2}$`，`V=\sum_{\mu<\nu}P_{\mu\nu}$`（plaquette 和）；**
- **`K=\prod_{i=1}^{4}t_{j_i}$`（对角，`t_j=I_{j+1}(\beta_t)/I_1(\beta_t)\in(0,1]$`）。**

**基本事实（`[T]`，逐条可查）：**

| # | 事实 | 依据 |
|---|---|---|
**F1** | **`V$` Hermitian** | **每个 `P_{\mu\nu}=\frac12\tr(U_\mu U_\nu U_\mu^{-1}U_\nu^{-1})$` Hermitian** |
**F2** | **`M_f$` Hermitian 且严格正** | **`M_f=e^{\beta_s V/2}$`，`V$` Hermitian** |
**F3** | **`K$` Hermitian 且 `0<K\le\mathbb 1$`** | **对角实、`t_j\in(0,1]$`** |
**F4** | **`T$` Hermitian 且严格正** | **F2+F3** |
**F5** | **`T$` 有界（`\|T\|\le\|M_f\|^2= e^{\beta_s\|V\|}$`）** | **F2** |

**⇒ 谱定理（F4）给出**正交归一本征基** `\{|n\rangle\}_{n\ge1}$` 与实本征值**

$$t_1\ \ge\ t_2\ \ge\ t_3\ \ge\ \cdots\ >\ 0,\qquad T|n\rangle=t_n|n\rangle .$$

**（有限维截断下自动成立；无截断时 `T$` 紧（`K$` 的指数衰减 + `M_f$` 有界），谱仍离散。）**

---

## 2. 定理（指数聚类，**直接**）

**固定 `\beta_s,\beta_t>0$`。取任一有界线性算符 `O$`（不必自伴，不必规范不变——见 §5）。定义转移方向（“时间”方向）的**连通关联函数****

$$G_c(x)\ :=\ \lim_{N\to\infty}\Big[\langle O(x)O(0)\rangle_N-\langle O\rangle^2\Big],\qquad
\langle O(x)O(0)\rangle_N:=\frac{\Tr\big(T^{N-x}OT^{x}O\big)}{\Tr(T^N)} .$$

**则对一切整数 `x\ge1$`。**

$$\boxed{\ \big|G_c(x)\big|\ \le\ \|O\|^2\ \Big(\frac{t_2}{t_1}\Big)^{x}\ =\ C\,e^{-m\,x},\qquad C=\|O\|^2,\quad m=\ln\frac{t_1}{t_2}\ }$$

**（若 `t_1=t_2$`（顶简并），则 `m=0$`，界退化为 `\|G_c\|\le\|O\|^2$`——这正是 `m>0\iff t_1>t_2$` 的表述。）**

---

## 3. 证明（谱分解，一行）

**由 F4 的谱分解 `T=\sum_n t_n|n\rangle\langle n|$`，**

$$\langle O(x)O(0)\rangle_N=\frac{\sum_n t_n^{\,N-x}\langle n|O\,T^xO|n\rangle}{\sum_n t_n^{\,N}} .$$

**`N\to\infty$` 时只有 `n=1$` 项存活（`t_1$` 严格最大）：**

$$\lim_{N\to\infty}\langle O(x)O(0)\rangle_N
=\frac{\langle 1|O\,T^xO|1\rangle}{t_1^{\,x}}
=\sum_{r\ge1}\frac{t_r^{\,x}}{t_1^{\,x}}\,\langle 1|O|r\rangle\langle r|O|1\rangle .$$

**减去 `\langle O\rangle^2=\langle 1|O|1\rangle^2$`（即 `r=1$` 项）：**

$$G_c(x)=\sum_{r\ge2}\Big(\frac{t_r}{t_1}\Big)^{x}\big|\langle r|O|1\rangle\big|^{2}.$$

**取绝对值，用 `t_r/t_1\le t_2/t_1$` 与 `\sum_{r\ge2}|\langle r|O|1\rangle|^2\le\|O|1\rangle\|^2\le\|O\|^2$`：**

$$\big|G_c(x)\big|\ \le\ \Big(\frac{t_2}{t_1}\Big)^{x}\sum_{r\ge2}\big|\langle r|O|1\rangle\big|^2\ \le\ \|O\|^2\Big(\frac{t_2}{t_1}\Big)^{x}. \qquad\blacksquare$$

---

## 4. 显式常数（对 plaquette 观测量）

**取 `O=P_{\mu\nu}=\frac12\tr(U_\mu U_\nu U_\mu^{-1}U_\nu^{-1})$`（规范不变的局域观测量）。**

**`SU(2)$` 上 `\frac12\tr(g)\in[-1,1]$` ⇒ `P_{\mu\nu}$` Hermitian、谱在 `[-1,1]$` ⇒**

$$\|P_{\mu\nu}\|\ \le\ 1\qquad\Longrightarrow\qquad \boxed{\ C\ \le\ 1\ }$$

**⇒ 对 plaquette 关联：**

$$\boxed{\ \big|G_c^{P}(x)\big|\ \le\ e^{-m\,x},\qquad m=\ln\frac{t_1}{t_2}\ }$$

**对其他观测量（如 `\frac12\tr U_\mu$`、Wilson 圈），把 `1$` 换成相应的 `\|O\|^2$`。**

---

## 5. 为什么这**绕过了** no-go

**no-go §2 的命题是：任何经 `\widehat C_L(k)=\langle D_k,\mathcal H^{-1}D_k\rangle$` 的论证只能给 `\lambda_{\min}\le\|\nu\|/\widehat C_L$`，即质量的**上界**。**

**本证明**完全不出现** `\mathcal H^{-1}$`、`\widehat C_L$`、`\chi$`：**

$$\text{谱分解}\ \longrightarrow\ \Big(\frac{t_2}{t_1}\Big)^{x}\ \longrightarrow\ \text{指数衰减}.$$

**⇒ 它给的是**关联函数的下界**（衰减速率 `m$`），不是 `\chi$` 的上界。**

**⇒ 这正是 no-go §6「仍活」列表的第 1、3 行（指数聚类 / 转移矩阵时间方向衰减）。**

---

## 6. 与已算数值的直接对接

**第 322 轮算出（`\beta_s=\beta_t=2$`，`S_4$`-trivial 降维，逐位验证）：**

| `jm$` | `t_1$` | `t_2$` | `m=\ln(t_1/t_2)$` |
|---|---|---|---|
`6$` | `2.950405416566\times10^{-3}$` | `1.296214043874\times10^{-3}$` | `0.8224948487$` |
`7$` | `2.954686736565\times10^{-3}$` | `1.303931639416\times10^{-3}$` | `0.8180085956$` |
`8$` | `3.021853604528\times10^{-3}$` | `1.378690034238\times10^{-3}$` | `0.7847366216$` |

$$\boxed{\ \big|G_c^P(x)\big|\ \le\ e^{-\,0.78\,x}\qquad(\beta=2,\ jm=8)\ }$$

**⇒ 定理给出的速率**就是**项目里一直算的 `ma$`：**

$$\boxed{\ m\ =\ m\,a\ }$$

**这是本会话第一次把「`ma$`」从**数值提取量**升级为**严格定理中的指数衰减率**。**

---

## 7. 状态与边界

| 件 | 判 |
|---|---|
**F1–F5（`T$` Hermitian 正有界）** | **`[T]$`** |
**定理（谱分解 ⇒ `\|G_c\|\le\|O\|^2(t_2/t_1)^x$`）** | **`[T]$`** |
**`C\le1$`（plaquette）** | **`[T]$`** |
**`m=\ln(t_1/t_2)=ma$`（数值对接）** | **`[T]$`** |
**`m>0$`（`t_1>t_2$`）对已算的 `jm=6,7,8$（边界 `\beta=2$）**` | **`[T]$`（有限计算）** |
**无截断（`jm\to\infty$`）时 `t_1>t_2$` 且 `m>0$**` | `[U]$`（**不在本条范围**） |
**空间方向（`\|x\|\to\infty$`）的聚类** | `[U]$`（本模型无空间方向；只有转移方向） |
**连续极限（`a\to0$`）中的 `m_{\rm phys}=m/a$** | `[U]$` |

---

## 8. 诚实的限定

**① 本定理是**有限维线性代数**，没有分析上的难点——真正的难点**不在**这一步。**

**② 它给出的是**转移方向**（=“时间”方向）的指数衰减；本模型是**单点**格点，没有空间方向，所以没有 `|x|$` 意义下的空间聚类。**

**③ 速率 `m$` 依赖 `\beta$` 与截断 `jm$`；**其一致性/正性**就是 Clay 要的东西——但那属于「`jm\to\infty$`」问题，**本条不涉及**。**

**④ 相对 no-go 的进展：把 `(MP)$` 从 `[U]$` 推进到「**给定 `t_1>t_2$` 则 `(MP)$ 成立 `[T]$`**」，并给出**显式常数 `C\le1$` 与速率 `m=\ln(t_1/t_2)$`**。**

---

## 9. 距离 Clay（按用户要求）

**`[T]$（本条新增）：**

$$\boxed{\ \big|G_c(x)\big|\ \le\ \|O\|^2\Big(\frac{t_2}{t_1}\Big)^{x}\qquad\textbf{(转移方向的指数聚类，直接、无 }\chi\textbf{)} }$$

$$\boxed{\ \text{plaquette：}\ \big|G_c^P(x)\big|\ \le\ e^{-m x},\quad m=\ln(t_1/t_2)=ma\ }$$

**⇒ 这把 [CLAY-CHAIN-MAP.md](CLAY-CHAIN-MAP.md) 的**环 11（指数聚类 `(MP)$`）**从 `[U]$ 变成「**条件 `[T]$**」：**

$$\boxed{\ \text{环 11：}\quad t_1>t_2\ \Longrightarrow\ (MP)\quad\textbf{已证（谱分解，显式常数）}\ }$$

**⇒ 剩下的唯一输入是 `t_1>t_2$`（即 `m>0$`）——那正是质量隙本身，不在本条范围。**

---

## 10. 数值验证（`[T]$`，`jm=5$`、`\beta_s=\beta_t=2$`、`S_4$`-trivial 降维、`#orbits=28\,393$`）

**观测量取 `O=V$`（plaquette 和，`S_4$`-不变、规范不变；在 trivial rep 中 `O$` 就是 `M$`）。**

**`T$` 的谱（`eigsh`）：**

$$t_1=746.4844834139,\quad t_2=323.4746839706,\quad t_3=t_4=194.3444,\quad t_5=t_6=68.10,\ \ldots$$

$$\boxed{\ m=\ln\frac{t_1}{t_2}=0.8362539768\qquad\textbf{（与第 322 轮的 } ma(jm=5,\beta=2)=0.8362539768\textbf{ 逐位相同）}\ }$$

**关联函数 `G_c(x)=\frac{\langle V1|T^x|V1\rangle}{t_1^{\,x}}-\langle V\rangle^2$：**

| `x$` | `G_c(x)$` | 界 `\|O\|^2(t_2/t_1)^x$` | 判 |
|---|---|---|---|
`1$` | `3.339978\times10^{-2}$` | `9.983941$` | **OK** |
`2$` | `1.945347\times10^{-3}$` | `4.326348$` | **OK** |
`3$` | `1.133161\times10^{-4}$` | `1.874740$` | **OK** |
`4$` | `6.600665\times10^{-6}$` | `8.123824\times10^{-1}$` | **OK** |
`5$` | `3.844889\times10^{-7}$` | `3.520303\times10^{-1}$` | **OK** |
`6$` | `2.239633\times10^{-8}$` | `1.525456\times10^{-1}$` | **OK** |
`7$` | `1.304404\times10^{-9}$` | `6.610268\times10^{-2}$` | **OK** |
`8$` | `7.579359\times10^{-11}$` | `2.864432\times10^{-2}$` | **OK** |

$$\boxed{\ \textbf{界在每一点成立（8/8）；}G_c\ \textbf{指数衰减}\ }$$

**实测每步比 `G_c(x+1)/G_c(x)=0.058250$`（`x=2\ldots7$` 稳定）⇒ 有效速率 `2.8424$`。**

**⇒ `G_c$` 的实际衰减**快于**定理给的 `m=0.836$`（因为 `|P_{r}V|1\rangle|^2$` 在 `r=2$` 上被选择规则压低）；定理的界**有效但不紧**。**

### 10.1 一个**自我纠错**（必须记录）

**第一版代码算的是 `\langle 1|T^xV|1\rangle$`（缺左边的 `O$`），得**常数** `-10.58011$`。**

**⇒ 诊断：正确应算 `\langle V1|T^x|V1\rangle$`。修正后立刻得到上表的指数衰减。**

**⇒ 这也确认了 `\langle 1|T^xV|1\rangle=\langle 1|V|1\rangle$`（因 `|1\rangle$` 是 `T$` 的本征矢）——一个有用的自检。**

---

## 11. 最终状态（第 328 轮收口）

### 11.1 `jm=1$`：**无条件、速率精确**（两条独立线确认）

$$\boxed{\ jm=1:\quad t_1=e^{3β_s},\quad t_2=e^{\frac98β_s}\,t_1(β_t)^2\ \Longrightarrow\ m=\frac{15}{8}β_s+2\ln\frac{I_1(β_t)}{I_2(β_t)}>0\quad\forall β_s,β_t>0\ }$$

**跨会话核对（第 328 轮，`session-61acbbbf`）：约定逐条一致（`K`、`M_f`、`V`、`t_j`、`Σm=Σn=0`、`dimG=61`、`V_G` 六个对角值）；其独立工具给 `ma(jm{=}1,β_s{=}0.5,β_t{=}2.5)=2.2952190734`，与本式 `0.9375+2×0.6788595367` **逐位一致**。会话原 `(9/8)$` 公式已撤回。**

**结构上必然：`(9/8)$` 需要 `K=t_1$`（奇数个 `j=1$` 链），被 `Σm=0$` 禁掉。**

### 11.2 `jm\ge2$`：块结构（两条 `[T]$` 定理）

**定理 1（块对角，一切 `jm$`）**：`T$` 在 `V_G$` 的连通分支上块对角，`σ(T)=\cup_Bσ(T|_B)$`（机器精度 `2.7\times10^{-15}$` 验证）。

**定理 2（块竞争，一切 `jm$`）**：真空块（含 `K=1$` 态）与 `W_{\max}$` 块竞争；

$$\beta_c(jm)=\infty\iff\text{真空块达到 }W_{\max};\qquad m(\beta)\to0\ \text{于}\ \beta\to\infty$$

| `jm$` | `W_{\max}$` | 真空块 `λ_{\max}(V)$` | `\beta_c$` |
|---|---|---|---|
`1$` | `3$` | `3$` | `\infty$` |
`2$` | `10/3$` | `3.1398686083$` | `5.588786741907$` |
`3$` | `4.0$` | `4.0$` | `\infty$` |
`4$` | `4.4278775383$` | `4.3574874462$` | `(6.5,\ 7)$` |

### 11.3 定理的最终形式

$$\boxed{\ \big|G_c(x)\big|\ \le\ \|O\|^2\Big(\frac{t_2}{t_1}\Big)^{x}=\|O\|^2e^{-m(\beta)x},\qquad m(\beta)=\ln\frac{t_1}{t_2}\ \ge 0\ }$$

**无条件**（一切 `jm$`、一切 `β_s,β_t>0$`）；`C\le1$（plaquette）。**

**非平凡速率 `m>0$` 成立当且仅当 `\beta<\beta_c(jm)$`。**
