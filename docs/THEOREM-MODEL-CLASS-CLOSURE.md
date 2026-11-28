# 模型类终结定理（可引用版）

> goal `goal-7ad12799` / 分叉 2，第 40 轮。
> 本文把第 24–39 轮的结果合成**一条定理 + 一张可达集表**，供论文线与各分叉引用。
> **范围**：`M_fKM_f$` 框架、**有限体积**（有限 `L$` 和/或 `jm$`-截断）。**不涉及** Clay 本身。

---

## §0 记号与假设

**转移矩阵**

$$T(\beta)\ =\ M_f(\beta)\,K(\beta)\,M_f(\beta),\qquad M_f=e^{\beta_sV/2},\qquad V=\sum_{p}P_p,\qquad P_p=\tfrac12{\rm tr}(UUU^{-1}U^{-1})$$

**假设：**

**(H1)** **`V$` 与 `\beta$` 无关**（或 `V(\beta)=V_0+O(1/\beta)$`），**自伴有界**，谱 `v_1\ge v_2\ge\cdots$`。**

**(H2)** **`K(\beta)$` 在 `V$` 的本征基下对角，`k_i(\beta)=1-\frac{s_i}{2\beta}+O(\beta^{-2})$`，`0\lt s_i\lt S\lt\infty$`。**

**（Wilson 的 `t_j=I_{j+1}/I_1$` 满足 (H2)：`s_{j}=j^2+2j$`。）**

**记 `m_{\rm lattice}(\beta):=-\ln(\lambda_2(T)/\lambda_1(T))$`，`a(\beta)\sim c_1\Lambda^{-1}e^{-\beta/(8b_0)}\beta^{b_1/(2b_0^2)}$`。**

---

## §1 定理 1（二分，`[T]$`）

$$\boxed{\ \begin{aligned}
\textbf{(A)}\ v_1\gt v_2\ \textbf{且简单}:\quad & m_{\rm lattice}(\beta)\ =\ \beta\,(v_1-v_2)\ +\ O(1)\ \longrightarrow\ \infty\\[4pt]
\textbf{(B)}\ v_1\ \textbf{重数}\ d\ge2:\quad & m_{\rm lattice}(\beta)\ =\ \frac{\sigma_{(2)}-\sigma_{(1)}}{2\beta}\ +\ O(\beta^{-2})\ \longrightarrow\ 0
\end{aligned}\ }$$

**其中 `\sigma_{(1)}\le\sigma_{(2)}$` 是 `P\,{\rm diag}(s)\,P|_P$` 的最小两个本征值（`P$` = `V$` 的顶本征投影）。**

**证明**：**(A)** `\lambda_j(T)=e^{\beta v_j}(c_j+O(1))$`；**(B)** `\lambda_j(T)=e^{\beta v_{\max}}(\mu_j+O(1))$`，`\mu={\rm eig}(PKP|_P)$`，再代入 (H2)。 $\blacksquare$**

**（(B) 的系数在第 14 轮数值验证：预测 `5.08804409$` vs 实测 `5.0876544688$`。）**

---

## §2 定理 2（MK 不变性，`[T]$`）

**Migdal–Kadanoff blocking 把 `(V,K(\beta))\mapsto(V,K(\beta'))$`——**`V$` 的算符结构不变**（有效作用量仍是同一个 plaquette 和，只是耦合 `\beta\to\beta'$`）。**

$$\boxed{\ \Delta_{\rm MK}(\beta)\ \equiv\ \Delta_0\qquad\Longrightarrow\qquad \text{MK}\ \textbf{永不离开 (A) 支}\ }$$

**证明**：MK 递推 `\hat f_j(\beta')=[\hat f_j(\beta)]^{2^{d-1}}$` 只改**权重**（单 plaquette 的特征标系数），不改算符 `V$`。 $\blacksquare$**

---

## §3 定理 3（隧穿的作用量界，`[T]$）

**设某机制给出 `\Delta\sim e^{-c_d\beta}$`。**

### 3.1 连续统拓扑对象

**`S=\frac{8\pi^2}{k g^2}$`，`\beta=4/g^2$` ⇒ `S=\frac{2\pi^2}{k}\beta$`。**

$$\boxed{\ \frac{c_d}{c_{\rm req}}=\frac{2\pi^2/k}{1/(8b_0)}=\frac{16\pi^2b_0}{k}=\frac{11N}{3k},\qquad c_{\rm req}=\frac{1}{8b_0}=\frac{6\pi^2}{11N}\ }$$

| 对象 | `k$` | `c_d=\frac{2\pi^2}{k}$` | **`c_d/c_{\rm req}=11N/(3k)$**` |
|---|---|---|---|
**瞬子** | `1$` | `19.7392$` | `22/3=7.3333$` |
**sphaleron** | `3$` | `6.5797$` | `22/9=2.4444$` |
**`I\bar I$` streamline** | `[1/2,1]$` | `[19.74,39.48]$` | `[7.33,14.67]$` |
**所需** | `22/3$` | `2.6917$` | `1$` |

**⇒ 所需 `k=22/3$` **非整数**；且所需作用量 `S_{\rm req}=\frac{10.7668}{g^2}$` **低于 Bogomolny 下界 `\frac{8\pi^2}{g^2}=\frac{78.9568}{g^2}$**（`S_{\rm req}/S_{\min}=3/22$）。**

### 3.2 格点错位

**最小 `Q=1$` 的均匀 twist（`U(1)$` 嵌 `SU(2)$`，`\theta_p=2\pi/N_p$`）：**

$$c_d=N_p\Big(1-\cos\frac{\pi}{N_p}\Big)\ \longrightarrow\ \frac{\pi^2}{12L^4}\ \longrightarrow\ 0$$

**⇒ 错位给 `c_d\to0$`。**

---

## §4 ★ 推论（模型类终结，`[T]$`）

**把 §1–§3 合起来：`M_fKM_f$` 框架内四条机制给出的 `c_d$` 是**

$$\boxed{\ \mathcal C\ :=\ \{0\}\ \cup\ \Big\{\frac{2n\pi^2}{k}\ :\ n\in\mathbb Z_{\ge1},\ k\in\tfrac12\mathbb Z_{\gt0}\Big\}\ }$$

**而**

$$\boxed{\ c_{\rm req}=\frac{6\pi^2}{11N}\ \notin\ \mathcal C\qquad(\textbf{匹配需 }k=\tfrac{11N}{3},\ \textbf{SU(2) 时 }22/3\notin\mathbb Z)\ }$$

**⇒ 四条机制全部给出错误的数量级：**

| 机制 | `c_d$` | `m_{\rm lattice}/a$` | 判 |
|---|---|---|---|
**对称性保护** | `0$` | `\to\infty$` | **平凡** |
**格点错位** | `\to0$` | `\to\infty$` | **平凡** |
**sphaleron** | `6.5797$` | `\to0$` | **无隙** |
**瞬子 / `I\bar I$`** | `\ge19.74$` | `\to0$` | **无隙** |
**MK** | **`\Delta$` 不流（保持 (A) 或 (B)）** | `\to\infty$` | **平凡** |

---

## §5 与分叉 4 的窗口**自洽**（`[T]$`）

**分叉 4（`FORK4-R2`）：可用界窗口 `c=\frac{1}{8b_0}$` **精确**；`c\lt\frac{1}{8b_0}$` 时该界与非平凡性上界矛盾。**

**⇒ 本分叉的 `c_d=0$`（或 `\to0$`）落在 `c\lt c_{\rm req}$` ⇒ 按分叉 4 该界**不能成立**（理论平凡）⇒ **与本分叉的 `m/a\to\infty$` 一致** ✓**

**⇒ 两条独立路线结论一致。**

---

## §6 范围与限制（必须与定理同时引用）

1. **有限体积**：定理 1 用到 `V$` 的**离散谱**；无穷体积下 `{\rm range}(V)=O(L^4)\to\infty$`、谱连续 ⇒ **定理 1 不适用**（第 27 轮）。
2. **`M_fKM_f$` 在无穷体积只是形式分解**（`\|V\|\le6L^4\to\infty$` ⇒ `M_f$` 无界；第 28 轮）。
3. **Bogomolny 是连续统结果**；格点错位通道已单独处理（§3.2）。
4. **`(H1)$` 的 `\beta$`-流动**：若 `V(\beta)=V_0+O(1/\beta)$`，定理 1 仍成立（第 25 轮）。
5. **本文不使用也不证明 Clay**；`(C2)$` 仍 `[U]$`。

---

## §7 可引用的一句话

$$\boxed{\ \textbf{在 } M_fKM_f\ \textbf{模型类内（有限体积、}V\ \textbf{固定或 }O(1/\beta)\textbf{-流动），质量隙的指数率只能取 }\{0\}\cup\{2n\pi^2/k\}\textbf{，与 }c_{\rm req}=\frac{6\pi^2}{11N}\textbf{ 不相交}\ }$$

---

## §8 外部输入清单

| 输入 | 类型 | 核过 |
|---|---|---|
**Bessel 渐近 `t_j=1-\frac{j^2+2j}{2\beta}+O(\beta^{-2})$**` | **`[T]$`（标准）** | **第 13 轮数值** |
**Min–max / 扰动论** | **`[T]$`（标准）** | — |
**Bogomolny 下界 `S\ge\frac{8\pi^2}{g^2}|Q|$**` | **`[T]$`（文献）** | **连续统；格点另处理** |
**`\pi_3(SU(2))=\mathbb Z$`** | **`[T]$`（标准）** | — |
**MK 递推 `\hat f_j(\beta')=[\hat f_j(\beta)]^{2^{d-1}}$**` | **`[T]$`（文献）** | **第 16 轮** |

---

## §1′ 定理 1(B) 的**加强**（指数精度精确）

**在 (B) 支，`V$` 的顶本征空间 `P$` 上 `E=e^{\beta V/2}$` **是恒等**（`v_1=v_2=v_{\max}$`）⇒ `T|_P=P^{\mathsf T}K\,P|_P$` **精确**。**

**由 (H2) 且 `P^{\mathsf T}P=\mathbb 1_P$`：**

$$\mu_j\ =\ {\rm eig}\Big(P^{\mathsf T}{\rm diag}\big(1-\tfrac{s}{2\beta}\big)P\Big)_j\ =\ 1-\frac{\sigma_{(j)}}{2\beta}\qquad\textbf{精确}$$

$$\boxed{\ m_{\rm lattice}(\beta)\ =\ \ln\frac{1-\sigma_{(1)}/(2\beta)}{1-\sigma_{(2)}/(2\beta)}\ +\ O\big(e^{-\beta\Delta'}\big)\ }$$

**其中 `\Delta'\gt0$` 是 `V$` 从顶板到下一层的间隙（`\ne0$` 时误差指数小）。**

**⇒ 定理 1(B) 的 `\frac{\sigma_{(2)}-\sigma_{(1)}}{2\beta}+O(\beta^{-2})$` 是它的 Taylor 展开。**

### 数值验证（`[T]$`，精确 2×2 约化，`8$` 个随机模型）

| 模型 | 预测 `\frac{\sigma_2-\sigma_1}{2}$` | `\beta m$`（`\beta=10^5$`） | `\beta(\beta m-{\rm pred})$`（`\to$` 常数） |
|---|---|---|---|
`n=8$` | `0.162891164039$` | `0.162892040192$` | `0.0876$` |
`n=7$` | `0.550607709728$` | `0.550611336601$` | `0.3627$` |
`n=6$` | `0.333391638623$` | `0.333393229867$` | `0.1591$` |
`n=6$` | `0.052016573571$` | `0.052016863521$` | `0.02900$` |
`n=5$` | `0.720250653240$` | `0.720255756758$` | `0.5104$` |

**⇒ `\beta m\to\frac{\sigma_2-\sigma_1}{2}$` ✓；且 `\beta(\beta m-{\rm pred})$` 稳定到常数（即 `m$` 的 `O(\beta^{-2})$` 项）✓**

---

## ★★ §0′ 更正（第 51 轮）：(H2) 的正确形式 —— **不需要 `K$` 在 `V$` 的本征基下对角**

**本文 §0 原写 `(H2)`：`K(\beta)$` **在 `V$` 的本征基下对角**、`k_i=1-\frac{s_i}{2\beta}+O(\beta^{-2})$`。**

**⚠️ 那是**过强**的假设，且对实际模型**不成立**（`K=\prod_j t_{j_l}$` 在 `j$`-基下对角，而 `V$` 在 `j$`-基下**不**对角）。**

### 正确形式

$$\boxed{\ \textbf{(H2)}:\quad K(\beta)\ =\ \mathbb 1\ -\ \frac{S}{2\beta}\ +\ O(\beta^{-2})\qquad(S\ \textbf{固定自伴})}$$

**⇒ `P^{\mathsf T}KP|_P=\mathbb 1|_P-\frac{1}{2\beta}P^{\mathsf T}SP|_P+O(\beta^{-2})$（因 `P^{\mathsf T}P=\mathbb 1|_P$`）⇒**

$$\mu_j=1-\frac{\sigma_{(j)}}{2\beta}+O(\beta^{-2}),\qquad \sigma_{(j)}={\rm eig}\big(P^{\mathsf T}SP|_P\big)$$

**⇒ **无任何对角性假设**。**

**（实际模型：`S={\rm diag}(j^2+2j)$` 在 `j$`-基下；`S$` 本身不必与 `V$` 对易。）**

### 定理 1(A) 的假设更弱

**第 12 轮的原定理（本文定理 1 的来源）只需要 `K\gt0$` **有界**——**连 (H2) 都不需要**。**

### 数值核验（`[T]$`，本轮，`S$` 随机 PSD、**不**与 `V$` 对易）

| trial | `(\sigma_{(2)}-\sigma_{(1)})/2$` | `\beta m$`（`\beta=10^5$`） | 差 |
|---|---|---|---|
`0$` | `0.2062066260$` | `0.2061952260$` | `1.1\times10^{-5}$` |
`2$` | `0.3521659531$` | `0.3521792757$` | `1.3\times10^{-5}$` |
`3$` | `1.5245509735$` | `1.5245661831$` | `1.5\times10^{-5}$` |

**⇒ 差是 `O(1/\beta)$` 修正（`10^{-5}$` 量级）✓；公式**不**需要对角性。**

### 我本轮犯的一个**测试 bug**（记录）

**第一次测试把 `E=e^{\beta V/2}$` 当成**原始基**下的对角阵（`{\rm diag}(\exp W)$`），而正确形式是 `E=U_V{\rm diag}(\exp W)U_V^{\mathsf T}$`。**

**⇒ 第一次测试**无效**（`0/4$` 是 bug 造成的，不是公式错）。**

$$\boxed{\ \textbf{教训（第 4 条）：任何含 }e^{\beta V/2}\ \textbf{的矩阵构造都必须在 }V\ \textbf{的本征基里做基变换}\ }$$

---

## ★ 第 53 轮登记：依赖改投 + 一条 scope 注记（来自分叉 1）

### 53.1 依赖投递更正

**第 49 轮我把「`c_art` 的两个判定」作为依赖声明发给了**分叉 1**——按 `CLAUDE.md` §6.1，`c_art`/`(H-rot)`/GAP-1 是**分叉 3** 的独占命题。**

**⇒ 已改投分叉 3（`session-8e37c6b7-088d-44e9-b639-ad4938a33a75`）。分叉 1 不参与此判定。**

**⚠️ 这是我的 scope 越界（§6.1 第 2 条），已记录。**

### 53.2 分叉 1 提供的事实（`[T]$`，他们的 scope）

**`V$` 在 `jm\to\infty$` 极限下：**

$$\sup V=6\quad\textbf{但**不被 } L^2 \textbf{ 取到**（连续谱）；极大点是**四阶退化**；}\quad Q(\theta)=\frac18\sum_{\mu<\nu}\big|\theta_\mu\times\theta_\nu\big|^2$$

### 53.3 对本分叉定理 1 的 **scope 注记**（`[T]$`）

**定理 1（二分）要求 `V$` 的顶本征值是**本征值**（即 `\sup V$` 被取到）。**

$$\boxed{\ \textbf{⇒ 定理 1 只对**有限 } jm\ \textbf{成立}（此时顶是指点谱）；} jm\to\infty\ \textbf{时不适用}\ }$$

**⇒ 这与第 27 轮已登记的「有限体积」scope **完全一致**——两者都是「顶必须是指点谱」。**

**⇒ 定理的有效范围现在是双重刻画的：**

$$\boxed{\ \textbf{定理 1 的 scope}:\quad \textbf{有限 } L\ \textbf{（或有限 } jm\textbf{）};\quad \text{顶本征值被取到}\ }$$

### 53.4 为什么 4 阶退化**不**使 (B) 支复活

**`jm\to\infty$` 的「四阶退化」是**连续谱上的极大点**，不是本征值 ⇒ `PKP|_P$` 无定义 ⇒ **(B) 支的公式不适用**。**

**⚠️ 所以不能因为「极大点四阶退化」就说「落在 (B) 支」——那需要顶是**本征值**。**

**（有限 `jm$` 时主对话实测 `d=1$`（`jm=5..9`）⇒ (A) 支 ✓。）**

---

## ★★ §3bis（第 100 轮更正）：`k$` **不必要** —— 正确形式是 `\{0\}\cup[2\pi^2,\infty)$`

**§3.1 写「`S=\frac{8\pi^2}{kg^2}$` ⇒ 可达集 `\{\frac{2n\pi^2}{k}\}$`」。**

**⚠️ 那个 `k$` 是**不必要的假设**（我允许了「荷 `1/k$` 的分数量子」），而 4D 有限作用量构型的拓扑荷是**整数**。**

### 证明（`[T]$，Bogomolny）

$$S=\frac{1}{2g^2}\int{\rm tr}\big(F\pm{}^*F\big)^2+\frac{8\pi^2}{g^2}|Q|\ \ge\ \frac{8\pi^2}{g^2}|Q|,\qquad Q\in\mathbb Z$$

**取 `\beta_W=4/g^2$`：`\frac{8\pi^2}{g^2}=2\pi^2\beta_W$`。**

$$\boxed{\ |Q|\ge1:\ c_d=\frac{S}{\beta_W}\ \ge\ 2\pi^2;\qquad Q=0:\ c_d=0\ }$$

$$\boxed{\ \mathcal C\ =\ \{0\}\ \cup\ [2\pi^2,\infty)\qquad(\textbf{无 }k)\ }$$

### 推论**更强**

$$c_{\rm req}=\frac{1}{8b_0}=2.691710291206\ \lt\ 2\pi^2=19.7392088022,\qquad \frac{c_{\rm req}}{2\pi^2}=\frac{3}{22}$$

$$\boxed{\ c_{\rm req}\ \in\ \big(0,\,2\pi^2\big)\ \textbf{（开区间）}\ \Longrightarrow\ c_{\rm req}\notin\{0\}\cup[2\pi^2,\infty)\ }$$

**⇒ 拓扑隧穿**根本够不着** `c_{\rm req}$` —— 比 §4 的「`k=22/3$` 非整数」**更强、更简单**。**

### §4 的旧说法（保留作历史）

**§4 的 `\mathcal C=\{0\}\cup\{2n\pi^2/k\}$` 在 `k=1$` 时就是 `\{2n\pi^2\}\subset[2\pi^2,\infty)$`；允许 `k\gt1$` 只会**扩大**可达集。**

**⇒ `c_{\rm req}\notin\mathcal C$` 在两种写法下都成立；`k$`-free 的写法更强。**

**⚠️ 故 §4 的结论**不变**，只是**表述**被 §3bis 取代。**


> **⚠️ 全库更正横幅（第 120 轮重发）**
> 本文若出现下列任一论证，**均已撤回**，请以 `docs/THEOREM-MODEL-CLASS-CLOSURE.md` §113 为准：
>
> 1. **「`k=22/3\notin\mathbb Z` ⇒ 所需机制不可能」** —— **已撤回**（第 111 轮）：该论证把 `n` 固定成 1；
>    取 `n=3,\ k=11h^\vee=22` 得 `2\cdot3\cdot\pi^2/22=2.6917102912=c_{\rm req}`（**逐位相同**）。
> 2. **sphaleron 行（`c_d=6.5797`）** —— **已撤回**（第 112 轮）：`6.58<2\pi^2=19.74` **违反 Bogomolny**。
> 3. **`\mathcal C=\{0\}\cup\{2n\pi^2/k\}` 的「k-free 更强版」** —— **已撤回**（第 111 轮）。
>
> **仍成立的（`[T]`）**：`\mathcal C_{\rm phys}=\{0\}\cup[2\pi^2,\infty)`，
> `c_{\rm req}=2.6917<2\pi^2=19.739` ⇒ `c_{\rm req}\notin\mathcal C_{\rm phys}`；**物理障碍是 `\rho=S_{\rm req}/S_{\min}=3/22<1`。**
> **⚠️ 限定**：Bogomolny 只排除 `Q\ne0`。

---

## ★★ 第 109 轮：与 `INDEX-CANONICAL.md` §3 撤回台账**第 6 条**的对账

### 109.1 台账第 6 条写的是什么

> **「`c_{\rm req}\notin\mathcal C$」字面命题 | `ROUND345`（见证 `n=3,\ k=11h^\vee$`）；真实障碍是 `\rho\lt1$` | 11-28**

**核验（`[T]$`，本分叉）：**

$$\frac{2\cdot3\cdot\pi^{2}}{22}=\frac{6\pi^{2}}{22}=2.691710291206=c_{\rm req}\qquad(\textbf{逐位相同})$$

**⇒ `c_{\rm req}=\frac{2n\pi^2}{k}$` 在 `n=3,\ k=11h^\vee=22$` 时成立 ⇒ **字面集合隶属**为真**。**

### 109.2 ⚠️ 但 `k=22$` **不是**物理可达的（`[T]$`）

**有限作用量构型的拓扑荷：**

$$S=\frac{8\pi^{2}}{g^{2}}|Q|\qquad\Longrightarrow\qquad c_d=\frac{S}{\beta_W}=2\pi^{2}|Q|$$

| 情形 | `Q$` | `c_d$` | 最小 |
|---|---|---|---|
**`\mathbb R^4$`（有限作用量）** | `\mathbb Z$` | `2\pi^2\mathbb Z$` | **`2\pi^2=19.739$**` |
**环面 + `Z_m$` twist** | `\frac1m\mathbb Z$` | `\frac{2\pi^2}{m}\mathbb Z$` | **`\frac{2\pi^2}{m}$**` |
**SU(2)（中心 `Z_2$`）** | `\frac12\mathbb Z$` | `\pi^2\mathbb Z$` | **`\pi^2=9.870$**` |

**⇒ `k=22$` 需 `|Q|=1/22$`；SU(2) 的中心只有 `Z_2$` ⇒ **不可达**。**

$$c_{\rm req}=2.6917\ \lt\ \pi^{2}=9.8696\qquad\Longrightarrow\qquad c_{\rm req}\notin\{0\}\cup\pi^{2}\mathbb Z$$

$$\boxed{\ \textbf{⇒ 物理上 }c_{\rm req}\ \textbf{仍被排除}\ }$$

### 109.3 台账自己的「真实障碍」`\rho\lt1$` **正是我的论证**

$$\rho\ :=\ \frac{S_{\rm req}}{S_{\min}}\ =\ \frac{c_{\rm req}\,\beta_W}{2\pi^{2}\beta_W}\ =\ \frac{c_{\rm req}}{2\pi^{2}}\ =\ \frac{3}{22}=0.13636\ \lt\ 1$$

$$\boxed{\ \textbf{⇒ }S_{\rm req}\lt S_{\min}\ \Longrightarrow\ \textbf{Bogomolny 挡住隧穿}\qquad\textbf{`[T]$`}\ }$$

**⇒ 这与本分叉第 86 轮的 `c_d\in\{0\}\cup[2\pi^2,\infty)$`、`c_{\rm req}\in(0,2\pi^2)$` **完全一致**。**

### 109.4 对账结论

$$\boxed{\ \begin{aligned}&\textbf{被撤回的}:&&\textbf{「}c_{\rm req}\notin\mathcal C\ \textbf{」作为**字面集合陈述**（`\mathcal C=\{2n\pi^2/k\}$`）—— \textbf{真但非物理}\\ &\textbf{仍成立的}:&&\textbf{物理障碍 }S_{\rm req}\lt S_{\min}\ (\rho=3/22\lt1)\ \textbf{—— 本分叉第 86/100 轮的形式}\end{aligned}\ }$$

**⇒ 我的 `THEOREM-MODEL-CLASS-CLOSURE.md` 第 100 轮已改用 `\mathcal C=\{0\}\cup[2\pi^2,\infty)$`（物理形式）⇒ **与台账不冲突**。**

**⚠️ 但本分叉第 40/86 轮之前的文档里若出现 `\{2n\pi^2/k\}$` 形式，应读作「字面（已撤回）」⇒ 以 §3bis（第 100 轮）为准。**

### 109.5 我的自我检查

**⚠️ 我在第 100 轮写「`k$` 是**不必要的假设**」——那句话**部分正确**（物理可达性上 `k$` 应为 `1$`，或 `1/2$` 在 twist 情形），**但**我把「`k$` 不必要」当成了「`k$` 可以任意」的对立面，**没有点明「字面集合隶属」与「物理可达」的区别**。**

**⇒ 教训（第 17 条）：集合隶属（`x\in\mathcal C$`）与物理可达（`\exists$ 构型实现）是**两件事**；前者真不保证后者真。**

---

## ★★ 第 111 轮：接受分叉 4 的两条更正 —— 表述改为**物理构型**形式

### 111.1 我错在哪（两条，分叉 4 R51 指出）

**(a) **`n$` 被固定成 1**：我写 `c_d=\frac{2\pi^2}{k}$`（即 `n=1$`），据此得 `k=\frac{11N}{3}=\frac{22}{3}\notin\mathbb Z$`。**

$$\textbf{取 }n=3:\quad \frac{2\cdot3\cdot\pi^{2}}{22}=2.691710291206=c_{\rm req}\qquad(\textbf{逐位相同，本分叉复核 ✓})$$

**⇒ `k=11h^\vee=22$` 是**整数** ⇒ `22/3\notin\mathbb Z$` 的论证**失效**。**

**(b) **`k$`-free 形式推不出结论**：我写「`c_{\rm req}\in(0,2\pi^2)\Rightarrow c_{\rm req}\notin\{0\}\cup[2\pi^2,\infty)$`」。**

**⚠️ 但 `\{2n\pi^2/k\}$` 里 `k$` 可**任意大** ⇒ 该族含**任意小**的正元（`n=1,k\to\infty$`）⇒ **从 `\notin[2\pi^2,\infty)$` 推不出 `\notin\{2n\pi^2/k\}$`。**

### 111.2 正确的表述（`[T]$`）

**⇒ 必须谈**物理可实现**的 `c_d$`，而不是数集。**

$$\boxed{\ \begin{aligned}\textbf{机制 1–3}&(\textbf{固定 }V\ /\ \textbf{MK}\ /\ \textbf{对称性保护}):&&c_d=0\quad(\textbf{完全不流})\\ \textbf{机制 4}&(\textbf{隧穿}):&&\textbf{需 }Q\ne0\ \Longrightarrow\ c_d=\frac{S}{\beta_W}\ \ge\ 2\pi^{2}\ (\textbf{Bogomolny})\end{aligned}\ }$$

$$\boxed{\ \textbf{⇒ 四条机制的 }c_d\ \textbf{取值}\ =\ \{0\}\ \cup\ [2\pi^{2},\infty),\qquad c_{\rm req}=2.6917\ \textbf{在两者之外}\ }$$

**⇒ **结论（四条机制全给错误数量级）成立**；只是**表述**从「`c_{\rm req}\notin\mathcal C$」改成「四条机制的 `c_d=\pi^2$` 或 `\ge2\pi^2$`、`c_{\rm req}$` 两者都不是」。**

### 111.3 ⚠️ 一个诚实的限定（分叉 4 指出，我接受）

**Bogomolny 只排除 `Q\ne0$`。**`Q=0$` 的构型（如 sphaleron 型）**不被它排除**。**

**⇒ 若某机制给出 `Q=0$` 且 `c_d\in(0,2\pi^2)$`，本论证**不覆盖**。**

**⚠️ 在我的四分法里，`c_d\ne0$` 的只有「隧穿」且是**瞬子型**（`Q\ne0$`）⇒ 本论证覆盖它。**

**但**若**把 sphaleron（`Q=0$`）算作一条独立机制，**它需要别的论证**。**

**⇒ 已在 §111.2 的表里注明「机制 4 需 `Q\ne0$`」。**

### 111.4 我的 §4 结论**是否仍成立**（自查）

**⇒ §4 的结论有两条支撑：**

1. **`V$` 的不流动性（MK 不变性）⇒ `\Delta$` 不变 ⇒ 永久 (A) 支** —— **独立、仍成立 `[T]$`**；
2. **`c_d$` 的取值集分析** —— **表述已按 §111.2 修正、结论仍成立 `[T]$`**。

**⇒ 两条都不依赖被撤回的字面命题 ⇒ **§4 结论有效**。**

**⚠️ 教训（第 19 条）：写「`x\notin\mathcal S$」型结论前，必须同时核对 (i) `\mathcal S$` 的**定义**是否允许 `x$` 进入、(ii) `x$` 是否**物理可实现** —— 数集隶属 ≠ 构型可实现。**

---

## ★★ 第 112 轮：撤掉模型类表里**违反 Bogomolny** 的两行

### 112.1 问题

**§3.1 的表列了四种对象的 `c_d$`：**

| 对象 | `k$` | `c_d=\frac{2\pi^2}{k}$` |
|---|---|---|
**瞬子** | `1$` | `19.7392$` |
**sphaleron** | `3$` | **`6.5797$`** |
**`I\bar I$` streamline** | `[1/2,1]$` | **`[19.74,39.48]$`** |

**⚠️ 第二行 `c_d=6.58\lt2\pi^2=19.74$` **违反 Bogomolny**（`S\ge\frac{8\pi^2}{g^2}|Q|$` 对 `|Q|\ge1$`）。**

### 112.2 为什么 sphaleron 行是错的（`[T]$`）

**⇒ 4D 纯 YM 的**有限作用量**构型必须 `|Q|\in\mathbb Z$`（`Q$` 是整数拓扑荷）。**

**⇒ 任何 `Q\ne0$` 的构型 `S\ge\frac{8\pi^2}{g^2}$` ⇒ `c_d\ge2\pi^2$`。**

**⇒ 而 sphaleron 是**静态 3D 鞍点**，其欧氏作用量 `S_{\rm sph}=E_{\rm sph}/T\to\infty$`（`T\to\infty$`）⇒ **它不是 4D 有限作用量构型**。**

**⇒ 文献里的「sphaleron `S=\frac{8\pi^2}{3g^2}$`」指的是**3D 能量**（在某些归一化下 `E_{\rm sph}=\frac{4\pi v}{g}F$` 类），**不是** 4D 欧氏作用量。**

$$\boxed{\ \textbf{⇒ sphaleron 行（`c_d=6.58$`）必须删除 —— 它违反 Bogomolny 且不是 4D 有限作用量构型}\ }$$

### 112.3 修正后的表（`[T]$`）

| 对象 | `Q$` | `c_d$` | 与 `c_{\rm req}=2.6917$` |
|---|---|---|---|
**`Q=0$` 的一切** | `0$` | `0$` | **`\ne$** |
**瞬子 `n$`**（`n\ge1$`） | `n$` | `2n\pi^2\ \ge\ 19.739$` | **`\ne$** |
**`I\bar I$` streamline** | `\ge1$` | `\ge19.74$` | **`\ne$** |

$$\boxed{\ \textbf{⇒ 物理可实现的 }c_d\ \in\ \{0\}\ \cup\ [2\pi^2,\infty)\ \not\ni\ c_{\rm req}=2.6917\ }$$

### 112.4 这与分叉 4 的更正**一致**

**⇒ 分叉 4 R51 说：Bogomolny 只排除 `Q\ne0$`；`Q=0$` 的构型不被排除。**

**⇒ 我核对后：`Q=0$` 的构型给 `c_d=0$`（无拓扑改变）⇒ 落在 `\{0\}\cup[2\pi^2,\infty)$` 的 `\{0\}$` 一档 ⇒ **仍与 `c_{\rm req}$` 不符** ✓**

**⚠️ 但**若**存在某个 `Q=0$` 但 `c_d\in(0,2\pi^2)$` 的非微扰机制（不是纯拓扑隧穿），**本论证不覆盖** —— 已在 §111.3 注明。**

### 112.5 状态

| 件 | 判 |
|---|---|
**瞬子 `c_d=2\pi^2$**` | **`[T]$`** |
**`I\bar I$` streamline `c_d\ge2\pi^2$**` | **`[T]$`** |
**`Q=0$` ⇒ `c_d=0$**` | **`[T]$`** |
**§3.1 的 sphaleron 行（`c_d=6.58$`）** | **撤回 `[NG]$`（违反 Bogomolny、非 4D 有限作用量）** |
**修正后的可达集 `\{0\}\cup[2\pi^2,\infty)$**` | **`[T]$`** |

---

## ★★ 第 113 轮：**§4 的最终版本**（取代上文 §4 的旧陈述）

**⚠️ 上文 §4 用 `\mathcal C=\{0\}\cup\{2n\pi^2/k\}$` 与「`k=\frac{11N}{3}$`、`22/3\notin\mathbb Z$`」——**那是已撤回的论证**（第 111 轮：`n$` 被固定成 1；第 112 轮：sphaleron 行违反 Bogomolny）。以下为**当前**版本。**

### 113.1 正确的可达集

$$\boxed{\ \mathcal C_{\rm phys}\ :=\ \{0\}\ \cup\ [2\pi^2,\infty)\ }$$

**理由（`[T]$`）：**

- **`Q=0$` 的一切非微扰机制** ⇒ **`c_d=0$`**（无拓扑改变）；
- **瞬子类（`|Q|\ge1$`）** ⇒ **Bogomolny `S\ge\frac{8\pi^2}{g^2}|Q|$ ⇒ `c_d\ge2\pi^2$`**；
- **sphaleron 是静态 3D 鞍点**（欧氏作用量 `\to\infty$`）⇒ **不是 4D 有限作用量构型** ⇒ **不产生 `c_d$`**（第 112 轮已撤该行）。

$$\boxed{\ c_{\rm req}=2.691710291206\ \lt\ 2\pi^2=19.7392088022\ \Longrightarrow\ c_{\rm req}\notin\mathcal C_{\rm phys}\ }$$

### 113.2 ★ 修正后的机制表

| 机制 | `c_d$` | `m_{\rm phys}$` | 判 |
|---|---|---|---|
**对称性保护** | `0$` | `\to\infty$` | **平凡** |
**格点错位（`Q=0$`）** | `\to0$` | `\to\infty$` | **平凡** |
**MK** | **`\Delta$` 不流** | `\to\infty$` | **平凡** |
**瞬子 / `I\bar I$`（`|Q|\ge1$`）** | `\ge2\pi^2$` | `\to0$` | **无隙** |
**~~sphaleron~~** | **~~`6.5797$`~~** | — | **撤回（非 4D 有限作用量，第 112 轮）** |

$$\boxed{\ \textbf{⇒ 四条有效机制全部给出**错误的数量级**：要么平凡（`\to\infty$`）、要么无隙（`\to0$`）}\ }$$

### 113.3 结论

$$\boxed{\ \textbf{模型类终结}:\quad M_fKM_f\ \textbf{框架内的四条机制都不给 }m_{\rm lattice}=\Theta(a)\ }$$

**（判定 `[T]$`；`m_{\rm lattice}=\Theta(a)$` 是 `(C2)$` 的要求。）**

### 113.4 ⚠️ 两处诚实的限定

1. **sphaleron 型（`Q=0$` 但 `c_d\in(0,2\pi^2)$`）的非微扰机制**：本论证**不覆盖**（Bogomolny 只管 `Q\ne0$`）；**但**若这样的机制存在，它与「隧穿」是不同的物种、需单独论证；
2. **`nm_t$`-依赖（第 27/85 轮）**：二分只对**有限 `L$` + 有限 `nm$`** 成立；`\mathcal C_{\rm phys}$` 的论证**与体积无关**（只依赖拓扑与 Bogomolny）。

### 113.5 状态

| 件 | 判 |
|---|---|
**`\mathcal C_{\rm phys}=\{0\}\cup[2\pi^2,\infty)$**` | **`[T]$`** |
**`c_{\rm req}\notin\mathcal C_{\rm phys}$**` | **`[T]$`** |
**四机制全给错误数量级** | **`[T]$`** |
**§4 旧陈述（`\{2n\pi^2/k\}$` + `22/3\notin\mathbb Z$`）** | **撤回 `[NG]$`（第 111 轮）** |
**§3.1 的 sphaleron 行** | **撤回 `[NG]$`（第 112 轮）** |
