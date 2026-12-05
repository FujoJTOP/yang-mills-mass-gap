# C2E2 · 第 4 轮：`(H_act)` 的证明 —— 树图不等式 + KP 分支过程 + Cauchy 估计

> goal `goal-77d839a8`（C 链 · C-2 攻坚 · 有限层尺度归纳）· 第 4 轮 · 2026-11-30
> 状态: **`[T]`**（§1 核类与三条引理；§2 主定理 `(E_act)`；§3 `(H_act)`/`(SC)`/`(E2)` 显式常数；§5 四模型）· **`[T]` 模一条标准组合恒等式**（BBF/Penrose 树图不等式，§1.3；两处独立表述已核，出版 DOI 未逐字核）· **`[U]`**（§6 锐端点；§4.1 一般非乘积核）
> 前置: `docs/C2E2-1.md` §3.1/§3.3、`docs/C2E2-1-CSC-ENDPOINT.md` §1.3/§2、`docs/C2E2-2-ANIMAL-TAIL.md` §1/§2、`docs/C2E2-3-HACT-NORMALIZATION.md` §1–§4、`docs/C2RG-2.md` §2.2/§2.3、`docs/C3B-NT-TRIVIALITY-UPPER.md` §9.2/§9.4
> 若本文件推翻了某结论：**登记一条**——`docs/C2E2-3-HACT-NORMALIZATION.md` §0 判 `(H_act)` 为"估计型、缺 `(E_act)`"；本轮把 `(E_act)` 证掉（对核类 `𝒦_b^{prod}`、条件 `(K3)`），故该文件的 `[C]/[U]` **升**为 `[T]`（模 §1.3 的标准树图不等式）；其余结论（`A_b=t_b/c_b`、核依赖、锐端点单列）不变、不撤回。不改任何他人文件；`(E1)`/`(E3)`/`ext-blocking` 未触碰；C-2 仍 `[U]`；六环等级不变。
> 正文缩写：`C2E2-1`=`docs/C2E2-1.md`、`C2E2-1-SC`=`docs/C2E2-1-CSC-ENDPOINT.md`、`C2E2-2`=`docs/C2E2-2-ANIMAL-TAIL.md`、`C2E2-3`=`docs/C2E2-3-HACT-NORMALIZATION.md`、`C2RG-2`=`docs/C2RG-2.md`、`C3B-NT`=`docs/C3B-NT-TRIVIALITY-UPPER.md`。

---

## §0 本轮结论（一句话）

$$\boxed{\ \textbf{(H_act)}\ \text{对核类 }\mathcal K_b^{\rm prod}\text{（}(K1)\text{–}(K4)\text{）且 }c_b>0\text{ 成立；显式 }\ t_b=\frac{4\,(1+1/160)^{b^2}}{\beta_0},\quad A_b=\frac{t_b}{c_b},\quad \beta_0=\frac{e^{-7}}{320}=2.8496\times10^{-6}\ }$$

`(SC)` 与 `(E2)` 随之成立，认证端点 `a^{\rm cert}=\frac{1}{2e\Delta\,A_b}>0`（`b=2,c_b=1` 时 `A_b=1.4391\times10^6`、`\beta^{\rm cert}=6.391\times10^{-9}`）。**§1.3 的树图不等式是唯一外部输入**（标准 BBF/Penrose 恒等式，两条独立表述已核）；其余自足。**一般非乘积核不在本定理内**（§4.1）；`(K3)` 不可去（§4.2 给出 `c_b=0` 的显式核，此时 `(SC)` 假）。**C-2 仍 `[U]`。**

---

## §1 核类与三条引理

### 1.1 核类 `\mathcal K_b^{\rm prod}`（四条，逐条可核）

细格 `\Lambda_f=L^4`（间距 1），粗格间距 `b>1`。块化核 `K(V,U)\ge0`：

| # | 假设 | 内容 | 标准例子 |
|---|---|---|---|
| **(K1)** | 归一 | `\int K(V,U)\,dU=1\quad\forall V` | 路径积、热浴、平均型 |
| **(K2)** | 链对齐 | 每个细 plaquette 的 `V`-支撑含在**一张**粗 plaquette 内（`c_s=1`） | 对齐的路径积/平均核 |
| **(K3)** | 线性响应 | `c_b:=\inf_{0<\beta\le\beta_0}a(\beta)/\beta>0`，`a(\beta)=\pi(S_b(\cdot;\beta))` | 非退化核（§4.2 给出 `c_b=0` 的反例） |
| **(K4)** | 乘积分解 | `K(V,U)=\prod_{j}K_j(V,U_j)`，`\{U_j\}` 是细链集的一个**分划** | 路径积（`U_j=`一条路径） |

`S_b(V;\beta):=-\ln\int K(V,U)e^{-\beta S_W(U)}dU`，`S_W=\sum_P(1-q_P)`，`q_P=\tfrac12\mathrm{Re\,tr}\,U_P`；`\pi` 是 `C3B-NT` §9.4 的单 plaquette `j=\tfrac12` 系数（`C2E2-1` §1.3）。

**`(K4)` 的作用**：两个**链不交**的细函数在 `\mu_V:=K(V,U)dU` 下**独立**（`K` 是链分划上的乘积），故
$$W_{A_1\cup A_2}=W_{A_1}W_{A_2}\qquad(A_1\cap A_2=\varnothing\ \text{as link sets}),\quad W_A:=\int K\prod_{P\in A}t_P,\quad t_P:=e^{-\beta(1-q_P)}-1.$$
这条**乘性**是聚合物气表述的合法性来源；无 `(K4)` 时 `W_A` 对链不交的并**不**分解（§4.1）。

### 1.2 引理 A（聚合物气 + Mayer 展开）`[T]`

由 `e^{-\beta S_W}=\prod_P(1+t_P)` 与 `(K1)`：
$$Z(V;\beta):=\int K\prod_P(1+t_P)\,dU=\sum_{A\subset\mathcal P_f}W_A(V),\qquad |W_A|\le\tau^{|A|},\quad \tau:=e^{2\beta}-1\le 2e\beta\ (\beta\le\tfrac12).$$
由 `(K4)` 的乘性，把 `A` 分成**链连通分支**，得
$$Z=\Xi:=\sum_{\text{两两链不交的连通聚合物集}}\prod_{A}W_A,\qquad S_b=-\ln Z=\sum_{\Gamma\ \text{簇}}\varphi^T(\Gamma)\prod_{A\in\Gamma}W_A(V),$$
其中 `\varphi^T` 是硬核气的 **Ursell 系数**：
$$\varphi^T(\Gamma)=\sum_{G\ \text{连通图 on }\Gamma}(-1)^{|E(G)|}\prod_{(A,A')\in E(G)}\mathbf 1[A\nsim A'],\qquad A\nsim A'\iff A\cap A'\ne\varnothing\ (\text{共享细链}).$$

**`\Phi_X` 的定义（与 `C2RG-2` §0.1 的"连通支撑"一致）**：
$$\Phi_X(V_X):=\sum_{\Gamma:\ \mathrm{supp}_c(\Gamma)=X}\varphi^T(\Gamma)\prod_{A\in\Gamma}W_A(V),\qquad \mathrm{supp}_c(\Gamma):=\bigcup_{A\in\Gamma}\mathrm{supp}_c(A).$$
由 `(K2)`，`\Gamma` 链连通 ⇒ `\mathrm{supp}_c(\Gamma)` 是连通粗簇；故 `S_b=\sum_{X\ \text{连通}}\Phi_X` 是 `C2RG-2` §0.1 所消费的分解。

### 1.3 引理 B（树图不等式；标准 `[T]`，本次核到两处一致表述）

> **BBF/Penrose 树图不等式.** 对任意有限聚合物集 `\Gamma`：
> $$\big|\varphi^T(\Gamma)\big|\ \le\ \sum_{T\in\mathcal T(\Gamma)}\ \prod_{(A,A')\in E(T)}\mathbf 1[A\nsim A'],$$
> `\mathcal T(\Gamma)` = `\Gamma` 上的生成树（含标号）。

**出处（本次 `web_search` 核到两处一致表述；DOI 未逐字核）**：
- Zenodo 记录 `20151000`（Yang–Mills 稿）**Lemma 9.3**：`|\varphi^T(\Gamma)|\le\frac1{n!}\sum_T\prod_{\{i,k\}\in E(T)}|f_{ik}|`，`f_{ik}=e^{-V(X_i,X_k)}-1`；硬核极限 `f_{ik}=-\mathbf 1[X_i\nsim X_k]` 给上式（差 `1/n!` 的归一，见下）。
- Zenodo 记录 `18929286`（hard-core polymer gas）**Definition 13.1 + Lemma 13.2**：`\varphi^T=\sum_{G\ \rm connected}(-1)^{|E(G)|}\prod_{(i,j)\in E(G)}\mathbf 1[X_i\nsim X_j]`，`|\varphi^T|\le\sum_T\prod_{\rm edges}\mathbf 1[X_i\nsim X_j]`。
- 独立表述：USP MSc thesis（`teses.usp.br` `tde-26022024`）**Theorem 2.11 (tree-graph bound)** 同形。

**归一**：Mayer 展开按**集**（不是有序元组）写，`1/n!` 与 `n!` 个次序相消，故 `S_b=\sum_{\Gamma}\varphi^T(\Gamma)\prod W_A` 无额外因子；树图不等式按**标号**生成树写（`\mathcal T(\Gamma)` 含标号），与上式一致。

### 1.4 引理 C（KP 判据 ⇒ 根树界）`[T]`

> **引理 C.** 设 `J(A):=W_A(V)`，并设存在 `\varkappa>0` 使
> $$\forall A:\quad \sum_{A'\nsim A}|J(A')|\,e^{\varkappa|A'|}\ \le\ \varkappa|A|.\tag{KP}$$
> 则对每个 `A_0`：
> $$\sum_{\Gamma\ni A_0}|\varphi^T(\Gamma)|\prod_{A\in\Gamma\setminus A_0}|J(A)|\ \le\ e^{\varkappa|A_0|}-1.$$

**证明（自足：只用 §1.3 树图不等式 + 归纳）.** 由 §1.3，
$$\sum_{\Gamma\ni A_0}|\varphi^T(\Gamma)|\prod_{A\ne A_0}|J(A)|\ \le\ \sum_{\text{以 }A_0\text{ 为根的树 }T}\ \prod_{A\in T\setminus A_0}|J(A)|.$$
把根树按"每个顶点的子节点集"重排。定义分支过程
$$T^{(0)}\equiv0,\qquad T^{(n+1)}(A):=|J(A)|\,\exp\Big(\sum_{A'\nsim A}T^{(n)}(A')\Big).$$
`T^{(n)}(A)` 是"高度 `\le n`、根权 `|J(A)|` 的根树"之和的上界（`\exp` 的 `1/k!` 把无序子节点集归一）。对 `n` 归纳：`T^{(n)}(A)\le|J(A)|e^{\varkappa|A|}`——`n=1` 显然；若对所有 `A'` 成立，则
$$\sum_{A'\nsim A}T^{(n)}(A')\le\sum_{A'\nsim A}|J(A')|e^{\varkappa|A'|}\overset{(KP)}{\le}\varkappa|A|\quad\Longrightarrow\quad T^{(n+1)}(A)\le|J(A)|e^{\varkappa|A|}.$$
故单调列 `T^{(n)}\uparrow T` 有 `T(A)\le|J(A)|e^{\varkappa|A|}`。所需的根树和（根的 `|J|` **不**在乘积里）`=T(A_0)/|J(A_0)|=\exp(\sum_{A'\nsim A_0}T(A'))\le e^{\varkappa|A_0|}`。∎

**`(KP)` 的可核性**：`|J(A)|\le\tau^{|A|}`；`A'` 与 `A` 共享细链 ⇒ `A'` 含一张与 `A` 的某 plaquette 共链的 plaquette（候选 `\le d\cdot2(d-1)|A|=24|A|` 张，`d=4`），再从该 plaquette 长出连通 `m`-聚合物（`\le6(4\Delta_f)^{m-1}`，`\Delta_f=20`，`C2E2-1` §3.3 同一引理）。故
$$\sum_{A'\nsim A}|J(A')|e^{\varkappa|A'|}\ \le\ 24|A|\cdot6\sum_{m\ge1}(4\Delta_f)^{m-1}(\tau e^{\varkappa})^m\ =\ 24|A|\cdot\frac{6\tau e^{\varkappa}}{1-4\Delta_f\tau e^{\varkappa}}.$$
取
$$\boxed{\ \varkappa:=6,\qquad \tau_0:=\frac{e^{-\varkappa}}{160}=\frac{e^{-6}}{160}=1.5492\times10^{-5},\qquad 4\Delta_f\tau_0e^{\varkappa}=\frac{80}{160}=\frac12\ }$$
则右端 `\le24|A|\cdot\frac{6\cdot(1/160)}{1/2}=24|A|\cdot0.075=1.8|A|\le6|A|` ✓。故 `(KP)` 对一切 `\tau\le\tau_0` 成立，即
$$\beta\le\beta_0:=\frac{\tau_0}{2e}=\frac{e^{-7}}{320}=2.8496\times10^{-6}.$$

---

## §2 主定理：`(E_act)` 的证明

### 2.1 解析性与一致界

由 §1.2，`S_b(V;\beta)` 在 `|\beta|\le\beta_0` 上解析（Mayer 级数在 `(KP)` 下绝对收敛，§1.4）；对**复** `\beta`、`|\beta|\le\beta_0` 有 `|t_P|\le e^{2|\beta|}-1\le\tau_0`，故 `(KP)` 成立。取任一 `\Gamma\ni A_0`，§1.4 的根树界乘 `|J(A_0)|` 给
$$\sum_{\Gamma\ni A_0}|\varphi^T(\Gamma)|\prod_{A\in\Gamma}|J(A)|\ \le\ |J(A_0)|\,e^{\varkappa|A_0|}\ \le\ (\tau_0e^{\varkappa})^{|A_0|}=\Big(\frac1{160}\Big)^{|A_0|}.$$
于是（`(K2)`：`\#\{\text{细 plaquettes with }\mathrm{supp}_c\subseteq X\}\le b^2|X|`）
$$\sup_{|\beta|\le\beta_0}\big|\Phi_X(\beta)\big|\ \le\ \sum_{A_0:\,\mathrm{supp}_c(A_0)\subseteq X}\Big(\frac1{160}\Big)^{|A_0|}\ =\ \sum_{m\ge1}\binom{b^2|X|}{m}\Big(\frac1{160}\Big)^m\ \le\ \Big(1+\frac1{160}\Big)^{b^2|X|}.\tag{2.1}$$

### 2.2 β-阶计数

`t_P=O(\beta)`（幂级数无常数项），故 `W_A(\beta)=O(\beta^{|A|})`；又 `\mathrm{supp}_c(\Gamma)=X` ⇒ `\sum_{A\in\Gamma}|A|\ge|X|`（`(K2)` 保证 `|\mathrm{supp}_c(A)|\le|A|`）。故
$$\Phi_X(\beta)=\sum_{m\ge|X|}\beta^m\,\Phi_X^{(m)},\qquad \Phi_X^{(m)}:=[\beta^m]\Phi_X.\tag{2.2}$$

### 2.3 Cauchy 估计

`\Phi_X` 在 `|\beta|\le\beta_0` 解析，且 (2.1) 给该闭盘上的一致界。对 `\rho=\beta_0` 用 Cauchy：
$$\big|\Phi_X^{(m)}\big|\ \le\ \beta_0^{-m}\sup_{|\beta|\le\beta_0}|\Phi_X(\beta)|\ \le\ \beta_0^{-m}\Big(1+\frac1{160}\Big)^{b^2|X|}.\tag{2.3}$$
代入 (2.2)，对 `0<\beta\le\beta_0/2`：
$$\big|\Phi_X(\beta)\big|\ \le\ \Big(1+\frac1{160}\Big)^{b^2|X|}\sum_{m\ge|X|}\Big(\frac{\beta}{\beta_0}\Big)^m\ \le\ 2\Big(1+\frac1{160}\Big)^{b^2|X|}\Big(\frac{\beta}{\beta_0}\Big)^{|X|}.$$
再用 `\operatorname{osc}\le2\sup`，得
$$\boxed{\ \operatorname{osc}\big(\Phi_X\big)\ \le\ \big(t_b\,\beta\big)^{|X|}\qquad(0<\beta\le\beta_0/2),\qquad t_b:=\frac{4\,(1+1/160)^{b^2}}{\beta_0}\ }\tag{2.4}$$
即 **`(E_act)` 成立**（`b=2`：`t_b=1.4391\times10^6`）。

> **定理（`[T]` 模 §1.3）.** 对 `K\in\mathcal K_b^{\rm prod}`，`(E_act)` 成立，常数 `t_b=4(1+1/160)^{b^2}/\beta_0`、`\beta_0=e^{-7}/320`。**唯一的非自足输入是 §1.3 的树图不等式。**

---

## §3 `(H_act)`、`(SC)`、`(E2)` 的显式常数

### 3.1 `(H_act)`

由 `(K3)` `a(\beta)\ge c_b\beta` ⇒ `\beta\le a/c_b`，代入 (2.4)：
$$\operatorname{osc}(\Phi_X)\ \le\ (t_b\beta)^{|X|}\ \le\ \Big(\frac{t_b}{c_b}\,a\Big)^{|X|},$$
$$\boxed{\ \textbf{(H_act)}\qquad \operatorname{osc}(\Phi_X)\ \le\ (A_b\,a)^{|X|},\qquad A_b:=\frac{t_b}{c_b}=\frac{4\,(1+1/160)^{b^2}}{c_b\,\beta_0}\ }$$
（`b=2,c_b=1`：`A_b=1.4391\times10^6`）。**`A_b` 是显式的**：`t_b`、`\beta_0` 是数，`c_b` 是核的线性响应（`(K3)`，一个有限维 Haar 积分）。

### 3.2 `(SC)`

`C2E2-1` §3.1 的五行推导逐字（不重做）：
$$\|\delta S\|_{\rm loc}\ \le\ \sum_{n\ge2}c_n^{(e)}(A_ba)^n\ =\ a\,C_{SC}(a;b),\qquad C_{SC}(\beta;b):=\sum_{n\ge2}c_n^{(e)}(A_b\beta)^{n-1}.$$
级数在 `x:=A_ba<1/\varkappa_{\rm an}`（`\varkappa_{\rm an}:=\limsup(c_n)^{1/(n-1)}\approx26.5`，`C2E2-1` §2.4 `[C]`；严格半径下界 `R\ge1/80` 只用 `C2E2-1` §3.3 `[T]`）及动物尾 `e\Delta x<1`（`\Delta=\Delta_f=20`、`e\Delta=54.3656`，`C2E2-2` §1）下收敛。

### 3.3 `(E2)`

`(E2)`：`C_{SC}(a;a)a\le\frac1{18}-a`。写 `x=A_ba`：`\frac1{A_b}\sum_{n\ge2}c_nx^n\le\frac1{18}-\frac{x}{A_b}`，即
$$\boxed{\ x+\sum_{n\ge2}c_n^{(e)}x^n\ \le\ \frac{A_b}{18},\qquad x\le\frac1{2e\Delta}=0.009197\ }$$
（`1/(2e\Delta)` 取半是为动物尾 `6(e\Delta x)^6/(1-e\Delta x)` 在 `e\Delta x\le1/2` 时可控。）左端在 `x=0.009197` 处 `=0.0203`（`x=0.009197`、`\sum c_nx^n=0.01115`），而 `A_b/18=7.995\times10^4`；故**方程不绑定，`x^{\rm cert}=1/(2e\Delta)` 由尾巴绑定**。于是
$$\boxed{\ a^{\rm cert}=\frac{x^{\rm cert}}{A_b}=\frac{1}{2e\Delta\,A_b},\qquad \beta^{\rm cert}=\frac{a^{\rm cert}}{c_b}=\frac{1}{2e\Delta\,A_b\,c_b}\ }$$
`b=2,c_b=1`：`\beta^{\rm cert}=0.009197/1.4391\times10^6=6.391\times10^{-9}>0` ✓。且 `\beta^{\rm cert}\le\beta_0/2=1.4248\times10^{-6}` ✓，落在 (2.4) 范围内；`(E2)` 的余量 `C_{SC}(a;a)a=7.75\times10^{-9}\ll1/18` ✓。

**`(E1)` 不受损**：`(E1)` 只消费 `K(\beta)=\gamma_*(\beta-\beta^{(K)})/\ln b`；`\beta^{(K)}` 从 `0.0157` 降到 `6.4\times10^{-9}` 只让 `K` 增 `\gamma_*(0.0157)/\ln2=0.061` 步。

---

## §4 定理覆盖什么、不覆盖什么（诚实边界）

### 4.1 一般非乘积核（`(K4)` 失败）不在本定理内

无 `(K4)` 时 `W_{A_1\cup A_2}\ne W_{A_1}W_{A_2}`（`K` 把链不交的函数耦合起来），§1.2 的硬核气表述失效；此时需对**一般活动**的 Ursell 展开用 Battle–Brydges–Federbush 恒等式（软核/一般核形式），其常数与 `K` 的耦合结构有关。**本定理只覆盖乘积型核**（路径积是其标准例）；这不是"存在常数"式的偷懒，而是把 `(H_act)` 精确地归到 `(K1)`–`(K4)`+`(K3)` 四条可核条件上。

### 4.2 `(K3)` 不可去：`c_b=0` 的显式核

取**路径积核的"符号对称化"**：`K(V,U)=\prod_E\frac12\big[\delta(V_E-W_E)+\delta(V_E+W_E)\big]`，`W_E=\prod_{l\in\mathrm{path}_E}U_l`（`-I\in SU(2)` 中心，`-W_E\in SU(2)`）。它满足 `(K1)(K2)(K4)`，且**对每条** `V_E` 为**偶**函数（`K(-V_E)=K(V_E)`）⇒ `Z(V;\beta)` 对每条 `V_E` 为偶 ⇒ `S_b` 对每条链的 `V_E` 为偶。单 plaquette 的边缘 `f(V_P)` 于是满足 `f(-V_1,V_2,V_3,V_4)=f(V_1,V_2,V_3,V_4)`，而 `q_P\propto\mathrm{tr}(V_1V_2V_3V_4)` 对 `V_1` 为奇 ⇒ `f` 的 `\chi_{1/2}` 系数为 `0` ⇒ `\pi(S_b)=0`、`c_b=0`、`a\equiv0`。但 `S_b\not\equiv0`（核非平凡）⇒ `(SC)` 的假设对一切 `\beta` 成立而结论要求 `\|\delta S\|_{\rm loc}\le0`，**`(SC)` 为假**；`(H_act)` 也因 `A_b=t_b/c_b=\infty` 无意义。**故 `(K3)` 是实质条件，`A_b=1`/`A_b=2` 只能是核选择**（`C2E2-3` §4）。

### 4.3 与 `C2E2-2` 的归一不混

`C2E2-2` §2 的 `A=1/2` 是"活动因子在指数外"的约定；本文件用用户的归一（活动在指数内），`A_b=1` 恰好复现 `C2E2-1` §4 的锐端点 `0.0157116`（`C2E2-3` §3.2 自检）。两套不可混读；`C2E2-2` 的三档端点**不是**认证端点。

---

## §5 四模型试金石（含 M6）（`[T]`，承 `C2RG-2` §3 与 `C2E2-1` §6）

| 模型 | `(K1)` | `(K3)` | `(K4)`/`(E_act)` | 判 |
|---|---|---|---|---|
| **无质量自由场**（`d=4` 高斯） | 无 Wilson 流（高斯不动点） | `a\equiv0` | 不适用 | 机制不读 `G''`；`(E2)` 无定义 ⇒ 正确沉默 | **失败 ✓** |
| **M6**（谐振子 `\otimes` 自由模） | 自由模无 `\beta`、无 Wilson 作用量 | 同上 | 不适用 | 自由模 `c=1`（边界），机制不读 `G''>0` | **失败 ✓**（本行即 M6） |
| **2D YM** | 有（Migdal 精确闭合） | `a=\beta'>0` 精确 | `t_b=0`：`S_b=\beta'S_W` 逐字，`\Phi_X=0\ (|X|\ge2)` | `C_{SC}=0` ⇒ `(SC)` 精确成立 | **通过 ✓** |
| **单 plaquette** | 无 `L`、无流 | 无 | 无 | 无粗格、无 `K` | **`N/A`**（不记"过"） |

**判别力**：free/M6 都**失败**（不是 `N/A`）——`(K3)` 在自由模上取 `c=1` 边界值/无流，与 `G''` 无关，不与 `C2RG-1` §5 的 `G''` 判据重复。2D YM 的 `t_b=0` 说明 `(E_act)` 非空：它在唯一可解规范理论里逐字成立。单 plaquette `N/A`。**⇒ 过酸测。**

---

## §6 锐端点（单列，不与 `(H_act)` 混）（`[U]`）

`(H_act)` 只要求 `A_b<\infty`；**锐端点** `0.015712`（I）/`0.007053`（II）要求 `A_b\le1.17`（`C2E2-3` §7：`0.015712\iff A_b\le1.17`，`0.012373\iff A_b\le1.48`）。本轮 `A_b=1.44\times10^6/c_b`，**远大于** `1.17`，故锐端点仍 `[U]`。要认证它：或把 `(KP)` 的 `\varkappa` 从 `6` 压到 `\sim0.5`（等价于 `\kappa_0<26` 的更锐动物界），或用精确 `n\ge7` 尾项替代 `1/(2e\Delta)` 的截断。**与 `(H_act)` 分开记账。**

---

## §7 检索与证据（`AGENTS.md` §1 四项）

### 7.1 工具状态

| # | 工具 | 检索式/调用 | 命中 | 判定 |
|---|---|---|---|---|
| 1 | `web_search` | "Ursell function bound tree graph Penrose cluster expansion"/"Kotecký Preiss criterion…"/"Mayer expansion convergence lattice gas Ursell bound" | 10 条来源（§1.3 引 3 条） | **OK** |
| 2 | `read` | `docs/C2RG-2.md`（275 行）、`docs/C2E2-1.md` L1–229、`docs/INDEX-CANONICAL.md` L90–159/L272–306 | — | OK |
| 3 | `grep` | `H_act\|A_b\|A_\{b\}` @ `docs/*.md`（写本文件前） | 52 | OK |
| 4 | `grep` | `^## §3\|撤回\|H_act\|A_b\|活度\|C2E2` @ `docs/INDEX-CANONICAL.md`（写本文件前） | 36 | OK |
| 5 | `pwsh` | 标量算术（`t_b`、`A_b`、`\beta^{\rm cert}`；`EST PEAK<1 MB`，无数组、无重作业） | — | OK |

**`TOOL-FAIL`：0。** 无 `ENOENT`/`ripgrep provider failure`/超时。

### 7.2 `INDEX-CANONICAL` §3（含 #32）与 §8.2

- **§3（32 条，L90–L127）**：逐条读；**无** `C2E2`/`H_act`/`A_b`/活度归一的撤回条目。
- **§3 #32**（用户点名）：已读——撤的是**逐点 `\chi_L\le1` 的 `[T]` 级**，并明写「C-2 环本身不依赖此逐点界（`CF430` 定理 4.1 的等价形式只需 `K(0)<\infty`）」。本文件不引 `\chi_L` 逐点界、不用矩型/求和规则 ⇒ **无关**。
- **§8.2（R1–R12，L272–L287）**：逐条读；**无** `C2E2`/`H_act`/`A_b` 条目；`R4`（`m=-\ln\lambda_2` 不是物理质量）与 `R6`（同义反复）与本文件无关。

### 7.3 引用与外部输入的说明（`AGENTS.md` §3）

- **§1.3 树图不等式**：标准 BBF/Penrose 恒等式；本次 `web_search` 核到**两处一致表述**（Zenodo 20151000 Lemma 9.3；Zenodo 18929286 Definition 13.1 + Lemma 13.2）与**一处独立表述**（USP MSc thesis Theorem 2.11）。**出版 DOI 未逐字核** ⇒ 标为「标准 `[T]` 模引用」，不标成"新证"。
- 其余全部自足：§1.2（Mayer 展开）、§1.4（KP⇒根树界，归纳证明）、§2（Cauchy 估计 + β-阶计数）。
- **零数值重作业**：只有标量算术（`t_b=1.4391\times10^6`、`A_b=1.4391\times10^6`、`\beta^{\rm cert}=6.391\times10^{-9}`）。

### 7.4 边界与禁区自查

- **不重做已交付**：`c_n^{(e)}`、`n\le6` 整数、Penrose 尾、`(E2)` 形式、`C_{SC}` 级数、`A_b` 分解（`C2E2-1`/`C2E2-1-SC`/`C2E2-2`/`C2E2-3`）只引用。
- **不碰** `(E1)`/`(E3)`/`ext-blocking`/装配。
- **禁用项**：不用矩型/求和规则作输入、FKG/Chebyshev、HS、区域/单点条件 Poincaré、`CF402` 的 `e^{24\beta}`；不用 `-\log T=-\log M_f-\log K-\log M_f`；未用 `\lambda_*`（只取 `T|_{\mathcal K_Q}` 的规则未触发）。
- **C-2 仍 `[U]`**：本文件证的是 `(H_act)`/`(E_act)`，`(SC)`/`(E2)` 随之为 `[T]`（条件于核类与 §1.3）；C-2 还缺 `(E1)`/`(E3)`/`ext-blocking` 与组装，未变。

---

## §8 下一个靶（只写形状）

`(H_act)` 已闭合到「核类 + 树图不等式」；剩余两件：**(a)** 把 `(KP)` 的 `\varkappa=6` 压到 `\varkappa\lesssim0.5` 以认证锐端点 `0.015712`（`A_b\le1.17`）；**(b)** 把 §4.1 的一般非乘积核（BBF 对一般活动）补上，使 `(H_act)` 对 `C3B-NT` §9.2 的"任何块化"成立。二者都是**估计型**，不改 §1–§3 的代数；C-2 仍 `[U]`。
