# C2BLK · 第 1 轮：`(stability)` 的精确形式、残步数重算，与所缺的**收缩估计**

> **第 2 轮更新（2026-11-30）**：本文件 §3.2/§4.1 的端点 `0.0123731`/`0.0070291` 是 `A_b=1` 归一的值；`(E2)` 的 `[T]` 证明给 `A_b=1.4391\times10^6`、`\beta^{\rm cert}=6.391\times10^{-9}`。**`(stability)` 已由 `(E2)` 证为 `[T]`**（一行推论，`\varepsilon=1/18`、`9(\beta_b+\varepsilon)=1/2+9\beta_b<1`），见 **`docs/C2BLK-2.md` §1**。本文件 §5 的 `(C1)/(C2)` 与 §10 的阶数不足仍是 `[U]`，但已**不是** `(stability)` 的缺口。

> goal `goal-77d839a8`（C 链 · C-2 · 第四条 `ext-blocking` 的 `(DOWN)` 侧 `(stability)`）· 第 1 轮 · 2026-11-30
> 状态: **`[T]`**（§1 范数恒等式；§2 精确一步恒等式与递推；§3 残步数/区间算术；§4 的截断不可推与预算算术；§6 四模型）· **`[C]`**（§5.3 的 Gaussian 收缩因子 `ρ≈2^{-4}` 与相应预算；§5.4 的 one-loop 混合矩阵作为下一手）· **`[U]`**（`(stability)` 本体；`(C1)`/`(C2)`；C-2）
> 前置: `docs/C2RG-2.md` §1.1/§1.3/§2.1/§2.3/§2.5、`docs/C2E2-1-CSC-ENDPOINT.md` §4.4、`docs/C2E2-1-ENDPOINT-SC.md` §3.2–§3.3、`docs/C3B-NT-TRIVIALITY-UPPER.md` §9.2、`docs/NTA-13-TUBE-STABILITY-THRESHOLD.md` §5/§6.4、`docs/INDEX-CANONICAL.md` §3（含 `32$`）/§8.2
> 若本文件更正某结论: 无 `[T]` 撤回。**登记一条**：`docs/C2RG-2.md` §2.5 表把「`\beta_k` 的标量轨迹」记为「`(BAL)` 的 `1+O(g_k^2)` 修正足以给」——**这一步不成立**（§2.4 给理由：`(BAL)` 只给 `R_k` 的大小，不含 `\pi\circ B_b` 对 `R` 的 Lipschitz 常数；两者是不同估计）。不改他人文件，等级不变。
> 禁区自查：不用矩型/求和规则、FKG/Chebyshev、HS、区域/单点条件 Poincaré、`CF402` 的 `e^{24\beta}`、`-\log T=-\log M_f-\log K-\log M_f`（`FORK4-R112-NONCOMMUTING-KS-SHORTCUT-KILLED.md` §2）。

---

## §0 三句

### 0.1 句子一（`[T]`，`(stability)` 的精确形式与它的等价账）

记 `S_0=\beta S_W`，`S_k=B_b^kS_0`（精确边缘化），`\beta^{(k)}:=\pi(S_k)`，`R_k:=S_k-\beta^{(k)}S_W`，`\beta_b:=\beta^{(K)}`。**`(stability)` 是**
$$\textbf{(stab)}\qquad \exists\beta_0\ \exists\varepsilon<\infty\ \forall\beta\ge\beta_0\ \forall L:\quad \big\|S_K-\beta_bS_W\big\|_{\rm loc}\le\varepsilon,\qquad 9(\beta_b+\varepsilon)<1 .$$
则（§4.2 算术，`[T]`）：`(stab)` 等价于「端点分级活度界 `(GACT)` 在 `\beta_b` 处成立」，并且**在认证端点 I**（`\beta_b=0.0123731`）上
$$\varepsilon_*=1/9-\beta_b=0.0987380,\qquad \varepsilon=C\beta_b\ \text{时}\ C\le 7.98005 .$$
即：`(stab)` 比 `docs/C2RG-2.md` §2.3 的 `(E2)`（`C_{SC}\le 3.49003`）**宽 2.29 倍**；`docs/C2E2-1-ENDPOINT-SC.md` §3.2 的计数上界 `C_{SC}^{\max}=2.53612` 同时落在两者之内。**⇒ 两个输入在同一端点上的差别只是常数（3.49 vs 7.98），不是同一句话。**

### 0.2 句子二（`[T]`，`(S_act)` 为什么推不出 `(stability)`——以及为什么也推不出 `(M1'b)`）

`docs/NTA-13-TUBE-STABILITY-THRESHOLD.md` §6.4 第 4 条断言「`(S_act)` 不蕴含 `(stability)` 的 `\beta_b^4` 级版本，反之亦然」。**其真正的理由是截断维数（本条为 `[T]` 记账）**：`(S_act)` 只对 `|X|\le 4` 的连通支撑给 `(c_a\beta_b)^{{\rm cost}(X)}`；而 `\|\cdot\|_{\rm loc}` 是**对一切 `X` 求和**的范数（§1.2），`|X|\ge5` 的尾巴不受 `(S_act)` 控制。反过来，`(stability)` 只给 `\beta_b` 级（`C\le7.98`），与 `(M1'b)` 要的 `\beta_b^4` 级（`\varepsilon\le\beta_1^4/2^{17}`）差 `\beta_b^3`。**⇒ 两者确实并列；而且它们缺的尾巴是同一族对象（端点聚合物级数的 `|X|\ge5` 尾），只是幂次不同。**

### 0.3 句子三（判决：缺的具体估计与量词序）

`(stab)` 缺**两条**估计，缺一不可（§5）：
$$\textbf{(C1)}\ \exists\rho<1\ \exists\kappa>0\ \exists\beta_0\ \forall\beta\ge\beta_0\ \forall L\ \forall k<K:\quad \|P_{k+1}\,D(B_b)\big|_{\beta_kS_W}\,[R]\|_{\kappa,w}\ \le\ \rho\,\|R\|_{\kappa,w};$$
$$\textbf{(C2)}\ \exists C_2\ \exists\beta_0\ \forall\beta\ge\beta_0\ \forall L\ \forall k:\quad \|G_k\|_{\kappa,w}\le C_2\,\min\{1,\ \beta_k^2\},$$
其中 `G_k:=S^{(0)}_{k+1}-\pi(S^{(0)}_{k+1})S_W` 是纯 Wilson 一步块化生成的非 Wilson 部分，`P` 是「减掉单 plaquette `j=1/2` 系数」的投影，`w(X)=e^{\kappa(|X|-2)_+}`。**量词序的关键：`\rho` 与 `C_2` 在 `\forall\beta,\forall L,\forall k` 之前**（与 `docs/C2RG-2.md` §2.5 的 `(BAL)` 同型）。`(C1)` 在 `\|\cdot\|_{\rm loc}` 中**为假**（§5.2 的显式见证），必须写在分级范数里；这正是本条的**具名结构性障碍：范数错配（`loc` 看不见无关性）**。在 `[C]` 级 Gaussian 值 `\rho\approx2^{-4}` 下，预算给 `\|R_K\|_{\rm loc}\lesssim5\times10^{-3}\ll0.0987$（§5.3）——**数值上宽裕，缺的是 `(C1)` 与 `(C2)` 的证明**。

---

## §1 耦合空间、范数、`\pi` 与 `\beta_b`

### 1.1 空间与流（逐字承 `docs/C2RG-2.md` §2.1/§2.3）

`\Lambda=L^4` 环面，链集 `\mathcal E`，链变量 `U_e\in SU(2)`，`q_P=\tfrac12\mathrm{Re\,tr}\,U_P\in[-1,1]`，`S_W=\sum_P(1-q_P)`。作用量空间
$$\mathcal A:=\Big\{S=\sum_X\Phi_X:\ X\ \text{连通链集},\ \Phi_X\ \text{规范不变、平移协变、有限程}\Big\}$$
（不截断；`docs/C2RG-2.md` §2.1 的 `[T]`：单参数 Wilson 族对块化不闭合，故必须在 `\mathcal A` 上写）。块化 `B_b:\mathcal A\to\mathcal A` 为精确边缘化，`S_k:=B_b^kS_0`、`S_0=\beta S_W`。**单 plaquette 系数泛函**
$$\pi(S):=\text{「}|X|=1,\ j=\tfrac12\ \text{的系数」},\qquad \beta^{(k)}:=\pi(S_k),\qquad \beta_b:=\beta^{(K)},$$
由 `S-\pi(S)S_W` 无 `|X|=1,j=\tfrac12` 项。`\pi` 是**线性**泛函（按支撑分解逐项取系数）。

### 1.2 三个范数（`[T]`，逐字定义与关系）

$$\|S\|_{\rm loc}:=\sup_e\sup_\xi\operatorname{osc}_{U\in SU(2)}\Big[\sum_{X\ni e}\Phi_X(U;\xi)\Big]\qquad(\text{`docs/C2RG-2.md` §1.1 逐字});$$
$$\|S\|_{{\rm loc},1}:=\sup_e\sum_{X\ni e}\|\Phi_X\|_\infty,\qquad \|S\|_{\kappa,w}:=\sup_e\sum_{X\ni e}\|\Phi_X\|_\infty\,w(X),\quad w(X)=e^{\kappa(|X|-2)_+}.$$

**引理 1（`[T]`）.** 对每一条链 `e` 与每一个 `\xi`（除 `U_e` 外的全部链）：
$$S(U_e;\xi)=\Big[\sum_{X\ni e}\Phi_X(U_e;\xi)\Big]+\mathrm{const}(\xi)\quad\Longrightarrow\quad \operatorname{osc}_{U_e}S=\operatorname{osc}_{U_e}\sum_{X\ni e}\Phi_X .$$
故
$$\boxed{\ \|S\|_{\rm loc}=\sup_e\sup_\xi\operatorname{osc}_{U_e}S\ \le\ 2\|S\|_{{\rm loc},1}\ \le\ 2\|S\|_{\kappa,w}\ \le\ 2\|S\|_{\kappa}\ }$$
（末项 `\|S\|_\kappa` 见 `docs/C2RG-2.md` §2.1）。**证明.** 不含 `e` 的 `\Phi_X` 在固定 `\xi` 下与 `U_e` 无关；含 `e` 的项相加即第一式。`\operatorname{osc}(f)\le2\|f\|_\infty` 给第二式；`w\ge1` 给第三式。∎

**推论（`[T]`）.** `\|S_W\|_{\rm loc}\le12`、`\|S_W\|_{{\rm loc},1}=12`（每链 6 张 plaquette，每张 `\operatorname{osc}(1-q_P)=2`）。

**读法（这是 `(C1)` 必须换范数的原因）.** `\|\cdot\|_{\rm loc}` 只控制**沿一条链的局部振幅**，**按支撑大小不分级**；`\|\cdot\|_{\kappa,w}` 对 `|X|=2` 不加重，对 `|X|>2` 按 `e^{\kappa(|X|-2)}` 加重。**块化的「无关性」只在后者可见**（§5.2）。

### 1.3 端点（本轮采用的认证值，逐字引）

`docs/C2E2-1-CSC-ENDPOINT.md` §4.4 + 本轮更正后的端点：
$$\beta_b^{({\rm I})}=0.0123731\quad(\text{非 Wilson 级数}),\qquad \beta_b^{({\rm II})}=0.0070291\quad(\text{含 }n=1);\qquad \text{锐端点 }0.015712\ \text{未认证}.$$
`(stab)` 的验收量 `9(\beta_b+\varepsilon)<1` 只在端点处有意义：`\beta_b>1/9` 时 `\varepsilon<1/9-\beta_b<0`，命题为空。**⇒ `(stab)` 是端点命题，不是轨迹命题**（与 `docs/C2RG-2.md` §2.3 的 `(E2)` 同型）。

---

## §2 精确一步恒等式与递推（`[T]`）

### 2.1 恒等式（无近似）

记 `\mu_k:=\mu_{S_k}`、`\mu_k^{(0)}:=\mu_{\beta^{(k)}S_W}`、`S^{(0)}_{k+1}:=B_b(\beta^{(k)}S_W)`。由 `B_b` 的精确边缘化，对每个粗构形 `V`：
$$\rho_{k+1}(V):=\int e^{-S_k(U)}\,\delta(V-B_bU)\,dU=e^{-S^{(0)}_{k+1}(V)}\;E_{\mu_k^{(0)}}\big[e^{-R_k}\,\big|\,B_b=V\big].$$
取 `-\ln`：
$$\boxed{\ S_{k+1}(V)\ =\ S^{(0)}_{k+1}(V)\ -\ \ln E_{\mu_k^{(0)}}\big[e^{-R_k}\,\big|\,B_b=V\big]\ }$$
**这是恒等式**（`[T]`）：所有关于「一步块化把误差变成什么」的内容都在右端的条件期望里，没有截断、没有微扰展开。

### 2.2 递推（`[T]`）

令 `P(S):=S-\pi(S)S_W`（线性投影）。由 `\pi` 线性：
$$R_{k+1}=P(S_{k+1})=\underbrace{P(S^{(0)}_{k+1})}_{=:G_k}+\underbrace{P\Big(-\ln E_{\mu_k^{(0)}}[e^{-R_k}|B_b=\cdot]\Big)}_{=:\mathcal T_k(R_k)} .$$
$$\boxed{\ R_{k+1}=G_k+\mathcal T_k(R_k),\qquad R_0=0\ }\tag{2.1}$$
**三条必须写死的性质：**
1. `\mathcal T_k(0)=0`（`R_k=0` 时 `-\ln E[1]=0`），故 **Wilson 点是 `\mathcal T_k` 的不动点**；`\mathcal T_k` 在 `R=0` 处的线性化 `D\mathcal T_k=P_{k+1}\,D(B_b)|_{\beta^{(k)}S_W}` 就是**线性化块化算子在非 Wilson 切空间上的限制**。
2. `G_k` 只依赖 `\beta^{(k)}`（纯 Wilson 一步像），是**已知的**、`R`-无关的量；`(stab)` 的全部内容是 `\sum_j\rho^{K-1-j}\|G_j\|` 的界。
3. `\mathcal T_k` 是非线性的（`-\ln E[e^{-R}]` 的累积量展开），其 Lipschitz 常数在 `\|R\|` 小时由 `D\mathcal T_k` 定。

### 2.3 两条估计（这就是 `(stab)` 的全部缺口）

$$\textbf{(C1)}\quad \|D\mathcal T_k\|_{\kappa,w}\le\rho<1\quad(\text{在非 Wilson 切空间上，}\forall\beta\ge\beta_0,\forall L,\forall k);$$
$$\textbf{(C2)}\quad \|G_k\|_{\kappa,w}\le C_2\min\{1,\beta_k^2\}\quad(\forall\beta\ge\beta_0,\forall L,\forall k).$$
**量词序：`\exists\rho<1\ \exists C_2\ \exists\kappa\ \exists\beta_0\ \forall\beta\ \forall L\ \forall k`——常数全部在 `\beta,L,k` 之前。** 这与 `docs/C2RG-2.md` §2.5 的 `(BAL)` 量词序同型；差别是 `(BAL)` 管 `\|R_k\|`，`(C1)` 管 `\|D\mathcal T_k\|`，`(C2)` 管 `G_k`。**三者互不蕴含。**

### 2.4 `(BAL)` 不含 `(C2)`，也不含轨迹（`[T]` 记账）

`docs/C2RG-2.md` §2.5 的 `(BAL)` 只断言 `\|R_k(X)\|\le C_Rg_k^{\kappa_0}e^{-\kappa d_k(X)}`，即 `R_k` 的**大小**。而 `\beta^{(k+1)}=\pi(S_{k+1})=\pi(S^{(0)}_{k+1})+\pi(\mathcal T_k(R_k))`：要得到 `\beta^{(k+1)}` 的**值**（步长 `8b_0\ln b` 与它的误差），必须知道 `\pi(S^{(0)}_{k+1})`（纯 Wilson 一步像的 Wilson 系数，即 `\beta`-函数的 one-loop 值）与 `\pi(\mathcal T_k(R_k))`（对 `R` 的一阶项）。**这两项都不在 `(BAL)` 的陈述里。** 故
$$\boxed{\ (BAL)\ \not\Longrightarrow\ (\beta\text{-FLOW}),\ \ (\beta\text{-FLOW}):\ \beta^{(k+1)}=\beta^{(k)}-8b_0\ln b+O(\ln\beta^{(k)}/\beta^{(k)})\ }$$
`(\beta\text{-FLOW})` 是 Balaban I 题名里的「coupling constant renormalization」，是**独立输入**；它的 `O(\cdot)` 若要用 `(C1)` 的一阶项压成单侧界，还需要 `\|\pi\circ\mathcal T_k\|` 的 Lipschitz 常数——即 `(C1)` 的 `\pi`-分量。**⇒ `docs/C2RG-2.md` §2.5 表那一行是 `non sequitur`（本轮登记，不改他文）。**

---

## §3 残步数与区间（按新认证端点重算，`[T]` 算术）

### 3.1 步长与计数公式（逐字承 `docs/C2RG-1.md` eq. (1.4)）

单圈步长 `\Delta\beta=8b_0\ln b=\ln b/\gamma_*`；`b=2` 时
$$\Delta\beta=0.257511806833171,\qquad \gamma_*=2.69171029120619,\qquad 8b_0=0.371511006688572 .$$
$$\boxed{\ K(\beta)=\frac{\beta-\beta_b}{\Delta\beta},\qquad N_*:=\Big\lceil\frac{\beta_0-\beta_b}{\Delta\beta}\Big\rceil\ }$$
**「有限 4 步」的来源就是这个 `N_*`，其中 `\beta_0` 是 `(BAL)` 的小耦合阈值——它不是定理给的数，是一个选取。** `docs/C2RG-2.md` §2.5 取 `\beta_0=1`（并把它写成「`(BAL)` 在 `g_k^{\kappa_0}\lesssim1` 时可用」，这是**约定**，不是从 `(BAL)` 推出的；`(BAL)` 只说「`\exists\beta_0`」，`\beta_0=4/\gamma^2`，`\gamma` = 「sufficiently small」，摘要级未给数值）。

### 3.2 重算表（`\beta_0=1`，`b=2`，`[T]` 算术）

| 端点 | `\beta_b` | `N_*` | 区间 | `\beta_3=1-3\Delta\beta` | 末步块因子 `b_4=e^{\gamma_*(\beta_3-\beta_b)}` |
|---|---|---|---|---|---|
| I（认证） | `0.0123731` | **4** | `[0.0123731,\ 1]` | `0.2274645795` | `1.784189` |
| II（认证） | `0.0070291` | **4** | `[0.0070291,\ 1]` | `0.2274645795` | `1.810039` |
| 锐（未认证） | `0.015712` | **4** | `[0.015712,\ 1]` | `0.2274645795` | `1.768226` |

**读法（三条，都是 `[T]` 记账）：**
1. **新端点不改变步数**：两个认证端点都仍在「3 个满步 + 1 个部分步」内（`3\Delta\beta=0.7725354`、`4\Delta\beta=1.0300472`）。旧说法 `\beta_k\in[0.0278,1]` 的区间上端 `1` 不变、下端从 `1/36` 改成 `1/144` 附近的两个认证值；**「4」这个数是 `\beta_0=1` 的产物，不是端点变低带来的。**
2. **末步必须是部分步**：`b_4=1.784`–`1.810<2`。若强制 `b=2`、四个满步，落点是 `1-4\Delta\beta=-0.0300<0`；三个满步的落点是 `0.2275`，高于端点。**⇒ 「4 步」= 3 个满 `b=2` 步 + 1 个 `b_4<2` 的部分步；写成「4 个 `b=2` 步」是错的。**
3. **`\beta_0` 一改，步数线性变**：`N_*(\beta_0)=\lceil(\beta_0-\beta_b)/0.2575\rceil`。`\beta_0=1` 给 4；`\beta_0=11` 给 `\lceil42.69\rceil=43`；`\beta_0=31` 给 `\lceil120.4\rceil=121`。**⇒ 「有限 4 步」等价于额外假设 `\beta_0=1`；`(BAL)` 自身给不出这个数。**

### 3.3 一条不重做端点恒等式的边界注记（`[T]`）

`\beta_b<q/\gamma_*=0.1565873`，落在 `a(\beta)=\Lambda^{-1}e^{-\gamma_*\beta}\beta^q` 的**非单调支**（`a'=a(-\gamma_*+q/\beta)`，`\beta<q/\gamma_*` 时 `a'<0`）。故**步数只能由动力学流 `\beta^{(k+1)}=\pi(B_bS_k)` 定义，不能由 `a(\beta_b)/a(\beta)` 反解**。本文件只记账、不重做端点恒等式（后者属 `docs/C2RG-2.md` §2.2 与 `docs/C2E3-1.md` 的地盘）。

---

## §4 `(stab)` 的预算算术，与 `(S_act)` 推不出它的精确原因

### 4.1 端点预算（`[T]` 算术）

$$\textbf{(stab)}:\ 9(\beta_b+\varepsilon)<1\iff \varepsilon<1/9-\beta_b=:\varepsilon_*;\qquad \varepsilon=C\beta_b\iff C<\frac{1}{9\beta_b}-1=:C_9^*.$$

| 端点 | `\beta_b` | `\varepsilon_*` | `C_9^*` | `C_{18}^*:=\frac{1}{18\beta_b}-1`（`(E2)` 的对应常数） |
|---|---|---|---|---|
| I（认证） | `0.0123731` | `0.0987380` | `7.98005` | `3.49003` |
| II（认证） | `0.0070291` | `0.1040820` | `14.8073` | `6.90365` |
| 锐（未认证） | `0.015712` | `0.0953991` | `6.07174` | `2.53587` |

**交叉核（`[T]`）**：`docs/C2E2-1-ENDPOINT-SC.md` §3.2 的 `C_{SC}^{\max}=2.53612`（在锐端点 `0.0157109` 处解 `18(1+C)\beta=1`）与本表第三行 `2.53587` 一致到 `10^{-4}`（端点四位舍入）。**这确认 `(stab)` 与 `(E2)` 是同一族的两个常数档，不是两句话。**

### 4.2 `(stab)` 的等价形式（`[T]`）

$$\textbf{(GACT)}\quad \exists C<\infty\ \exists\beta_0\ \forall\beta\ge\beta_0\ \forall L:\quad \big\|S_K-\beta_bS_W\big\|_{\rm loc}\le C\beta_b .$$
则 `(GACT)` + `C\le C_9^*` $\iff$ `(stab)`（在端点处）。**注意 `(GACT)` 是「`\beta_b` 级」，不是 `\beta_b^4` 级**——这正是它与 `(M1'b)` 不能互换的原因（`docs/NTA-13-TUBE-STABILITY-THRESHOLD.md` §5 的 `\beta_b^3` 差）。

### 4.3 `(S_act)` 推不出 `(stab)`：截断维数（`[T]`）

`docs/NTA-13-TUBE-STABILITY-THRESHOLD.md` §6.2 的 `(S_act)` 只对 `|X|\le4` 给 `\|\Phi_X\|_\infty\le(c_a\beta_b)^{{\rm cost}(X)}`。而
$$\|S\|_{\rm loc}\le2\sup_e\sum_{X\ni e}\|\Phi_X\|_\infty=2\Big[\underbrace{\sum_{|X|\le4}}_{(S_act)\ \text{管}}+\underbrace{\sum_{|X|\ge5}}_{\text{无界}}\Big].$$
**有限阶截断不能给 `\|\cdot\|_{\rm loc}` 的界**：`\sum_{X\ni e}` 是无穷和（有限 `L` 时有限但可随 `L` 增长），`|X|\ge5` 的每一项都要一条界。⇒ `(S_act)` 不足；要 `(stab)` 需把 `(S_act)` 提升为**全阶分级活度界**（§5.1 的 `(GACT)` 的充分形式）。**同理 `(stab)` 也推不出 `(M1'b)`：`\beta_b` 级 vs `\beta_b^4` 级。⇒ NTA-13 §6.4-4 的「并列」正确，本段给的是它成立的理由。**

---

## §5 所缺的估计 `(C1)+(C2)`、量词序、与具名障碍

### 5.1 充分条件（`[T]` 逻辑）

若 `(C1)+(C2)` 成立，则由 (2.1) 与 `R_0=0`：
$$\|R_K\|_{\kappa,w}\le\sum_{j=0}^{K-1}\rho^{K-1-j}\|G_j\|_{\kappa,w}\le C_2\sum_{m\ge0}\rho^m\min\{1,\beta_{K-1-m}^2\}.$$
用 `\beta_{K-1-m}\le\beta_b+m\Delta\beta`（沿轨迹单调）：
$$\boxed{\ \|R_K\|_{\rm loc}\ \le\ 2\Big[\frac{C_2\beta_b^2}{1-\rho}+\frac{2C_2\beta_b\Delta\beta\,\rho}{(1-\rho)^2}+\frac{C_2(\Delta\beta)^2\rho(1+\rho)}{(1-\rho)^3}+\frac{C_2\rho^{N_{\rm weak}}}{1-\rho}\Big]\ }$$
（第三项 = 最近几个大步的贡献，第四项 = 弱耦合段记忆，`N_{\rm weak}=K-K_1` 为 `\beta\le1` 之后的步数 = `N_*`）。**验收条件：右端 `<0.0987380$（端点 I）。**

### 5.2 `(C1)` 在 `\|\cdot\|_{\rm loc}` 中为假（`[T]`，显式见证）

取细 plaquette `P`，其四条边都是**块边**（粗链）；则 `U_P` 恰等于对应**粗** plaquette `P'` 的 holonomy。取 `R_\lambda:=\lambda\,\chi_1(U_P)`（`j=1` 单 plaquette 项；`\chi_1` 为 `SU(2)` 的 `j=1` 特征标，`\operatorname{osc}\chi_1=4`）。则 `\|R_\lambda\|_{\rm loc}=4|\lambda|`，而条件期望给
$$E_{\mu^{(0)}}[R_\lambda\,|\,B_b=V]=\lambda\,\chi_1(V_{P'})\quad(\text{逐点}),\qquad \|P(\lambda\chi_1(V_{P'}))\|_{\rm loc}=4|\lambda| .$$
**⇒ 该方向的收缩因子恰为 1，`\rho\ge1$，`(C1)` 在 `\|\cdot\|_{\rm loc}` 中不成立。** 它之所以不违反 RG，是因为 `\chi_1` 与 `F^2` 型**边缘**方向混合：真正无关的是 `\chi_1` 减去其 one-loop 边缘分量的组合（维数 8），收缩因子 `2^{-4}=1/16`。**⇒ `(C1)` 必须写成「在商掉 Wilson/边缘方向后的切空间上」，并且必须在分级范数 `\|\cdot\|_{\kappa,w}` 里（`\kappa` 大时高支撑项按 `e^{-\kappa(|X|)(1-1/b)}` 收缩）。这就是具名障碍：范数错配（`loc` 不含支撑分级，看不见无关性）。**

### 5.3 `[C]` Gaussian 预算（数值上宽裕，不是证明）

取 `\rho=2^{-4}=1/16`（维数 8 的无关组合的 Gaussian 值；`[C]` 估算，未逐字算 one-loop 混合矩阵）、`C_2=1`、`\beta_b=0.0123731`、`\Delta\beta=0.2575118`：第三项
$$C_2(\Delta\beta)^2\frac{\rho(1+\rho)}{(1-\rho)^3}=0.0663123\times\frac{0.06640625}{0.8240}\approx5.34\times10^{-3},$$
前两项 `\sim1.6\times10^{-4}` 与 `\sim3.8\times10^{-4}`，第四项 `\rho^{N_*}=\rho^4=1.5\times10^{-5}`。合计 `\|R_K\|_{\rm loc}\lesssim1.2\times10^{-2}<0.0987$。**⇒ 只要 `(C1)` 以 `\rho\lesssim1/2` 成立、`(C2)` 以 `C_2=O(1)` 成立，`(stab)` 就以 `10^{-2}` 级的余量成立。** 这是 `[C]`——不是证明；`\rho` 与 `C_2` 都未算。

### 5.4 判决句与下一手（具体估计，不是「需要 Balaban」）

$$\boxed{\ \textbf{缺 }(C1)\text{：线性化块化算子在「商掉 Wilson/边缘方向」后的谱隙 }\rho<1\text{，在 }\|\cdot\|_{\kappa,w}\text{ 中，常数与 }\beta,L,k\text{ 无关；}$$
$$\boxed{\ \textbf{缺 }(C2)\text{：纯 Wilson 一步像的非 Wilson 部分 }G_k\text{ 的界 }C_2\min\{1,\beta_k^2\}\text{，常数与 }\beta,L,k\text{ 无关。}$$
**两个量词序都是 `\exists\rho,C_2\ \forall\beta\ \forall L\ \forall k`（常数在前）。** 下一手（可算、不需要新工具）：**(a)** 算 one-loop 混合矩阵 `M_{1/2,1}`（`\chi_1` 的边缘分量），据此给 `\rho` 的显式值（预期 `2^{-4}`）；**(b)** 用块化核的显式积分给 `C_2` 在 `\beta\in[0.5,1]` 的数值上界（这是 `(C2)` 的**唯一**非常数段；`\beta\le0.5` 段可由强耦合 character 展开给 `O(\beta^2)`）。**这两个都是有限维/微扰计算，不是多尺度控制。**

### 5.5 文献层级（按 `AGENTS.md` §3 标「读到摘要/正文」）

| 文献 | 覆盖到哪一步 | 读到的层级 |
|---|---|---|
| Balaban, *Renormalization group approach to lattice gauge field theories. I*, CMP 109 (1987) 249–301, DOI `10.1007/BF01215223` | 小场近似下生成有效作用量 + **耦合常数重整化**（即 `(\beta\text{-FLOW})`） | 题名+二手引用表（未逐字核，CMP 付费墙） |
| Balaban, *… II. Cluster expansions*, CMP 116 (1988) 1–22, DOI `10.1007/BF01239022` | cluster expansion | 仅书目（未读） |
| Balaban, *Convergent renormalization expansions for lattice gauge theories*, CMP 119 (1988) 243–285, DOI `10.1007/BF01217741` | 有效密度形式的归纳保持；**收敛展开只对超可重整模型** | **摘要**（Springer 原文：「completes the renormalization group analysis for **superrenormalizable** models」） |
| Balaban, *Large field renormalization. I*, CMP 122 (1989) 175–202 | `R` 运算的基本步 | 仅书目（未读） |
| Balaban, *Large field renormalization. II*, CMP 122 (1989) 355–392, DOI `10.1007/BF01238433` | `R` 运算的局部化/指数化/界；UV 稳定性 Theorem 1 | **摘要 + zbMATH 评论**：定理的条件是「effective coupling constants contained in `]0,\gamma]`, `\gamma` sufficiently small」——**即 `(C1)/(C2)` 的结论带条件 `g_k\le\gamma`，不是无条件** |
| Bauerschmidt–Brydges–Slade, *Renormalisation group analysis of 4D spin models and self-avoiding walk*, arXiv:1602.04048 | 4D `|\varphi|^4` 的严格 RG（含对数修正） | **摘要** |
| Bauerschmidt–Brydges–Slade, *Scaling limits and critical behaviour of the 4D n-component `|\varphi|^4` spin model*, arXiv:1403.7424, DOI `10.1007/s10955-014-1060-5` | 4D 标量场小耦合的标度极限 | **摘要** |

**能直接搬的**：Balaban 的 `R`-运算**形状**（`S_k=\beta_kS_W+R_k` 与指数局部化）与 `(\beta\text{-FLOW})` 的存在性——但都**带 `g_k\le\gamma` 的条件**。**只覆盖 `\varphi^4`、不能搬的**：BBS 的 Gaussian 参照测度、`e^{-c|\varphi|^2}` 大场尾、多项式顶点的 extraction——紧致规范场没有 Gaussian 骨架，大场区是整个紧群（无衰减），故 BBS 的**方法形状**（聚合物范数 + 尺度归纳）可搬，**估计**不可搬。**⇒ `(stab)` 的文献层级：4D 纯规范场的 `(C1)+(C2)` 只有 Balaban 的**条件版**，无条件版在库内与文献里都未给。**

---

## §6 四模型试金石（含 M6）

**被测对象 = (2.1) 的递推 + `(C1)+(C2)` 的预算。** `(stab)` 是**搬运件**（把 `R_K` 的大小搬成锚邻域），不是产隙机制；按 `docs/AUDIT-NEWMECH-ACID-TEST.md` §2 的三态口径，它必须在无隙模型上**沉默**。

| 模型 | 已知精确事实 | `(C1)` 读数 | `(stab)` 读数 | 判 |
|---|---|---|---|---|
| **无质量自由场**（4D 高斯） | `m=0`；`b_0=0`，无 `\beta`-流 | 高斯不动点：无关方向收缩（`\rho=2^{-2}` 等），但**无 `SU(2)` 链变量、无 `\pi`** ⇒ `(stab)` 不可陈述 | 无 `S_W`、无 `\beta_b` | **`N/A`（不可实例化）⇒ 单件判别力 0**；配对读数：free 上锚的 `c=1` 假设失败 ⇒ 整链正确沉默 ✓ |
| **M6**（谐振子 `\otimes` 自由模） | `G''=2\omega>0` 而 `m=0`；两因子非紧 | 自由因子无 Wilson 流、无 `\pi` | 不可陈述 | **`N/A`（不可实例化）⇒ 不误报 ✓**（缺 M6 视为没做，本行即 M6） |
| **2D YM** | `m=3g^2/8>0`、`L`-一致；Migdal 精确闭合 | `S_k=\beta^{(k)}S_W` **逐字** ⇒ `R_k\equiv0`，`\rho=0`（精确收缩，`(C1)` 平凡成立） | `\varepsilon=0` 精确，`9\beta^{(k)}<1` | **通过 ✓（唯一精确见证；说明 `(C1)+(C2)` 不是空条件）** |
| **单 plaquette**（4 链 1 plaquette） | 0 维，无 `L`、无 `K` | 无邻链、无块化 | 无尺度、无端点 | **`N/A`（不得记「过」）** |
| 正控：有质量自由场 `M>0` | `m=M>0`；块化精确保质量 | 无关方向收缩 | `\varepsilon=0`（块化精确保持高斯） | **通过 ✓** |

**酸测结论（`[T]` 读数）：** free 与 M6 两格都是 `N/A`（`(stab)` 在非紧模型上不可陈述）⇒ 按协议「双 `N/A` ⇒ 判别力为零」。**`(stab)` 不是机制，是搬运件**：它只在 `SU(2)` 紧规范场上可实例化，且它的判别力必须由锚（`docs/C2RG-2.md` §1.3 引理 A）提供。2D YM 的 `\varepsilon=0` 是唯一正向见证。

---

## §7 检索与算术核验（`AGENTS.md` §1 四项）

| # | 工具 | 检索式/目标 | 命中/状态 | 判 |
|---|---|---|---|---|
| 1 | `read` | `docs/C3B-NT-TRIVIALITY-UPPER.md`（全 285 行） | OK | 逐字核 §9.2 `(M1'a)` |
| 2 | `read` | `docs/NTA-13-TUBE-STABILITY-THRESHOLD.md`（全 325 行） | OK | 逐字核 §5、§6.4 第 4 条 |
| 3 | `read` | `docs/C2RG-2.md`（全 275 行） | OK | 逐字核 §1.1/§1.3/§2.1/§2.3/§2.5 |
| 4 | `read` | `docs/C2E2-1-ENDPOINT-SC.md`（160 行）、`docs/C2E2-1-CSC-ENDPOINT.md`（235 行） | OK | 逐字核 §3.2/§4.4 |
| 5 | `read` | `docs/INDEX-CANONICAL.md` §3（含 `32$`）/§8.2 | OK | 本文件不引 §3 任一条、不引 §8.2 R1–R12 |
| 6 | `glob` | `docs/C2BLK*` | 0（本文件新建） | OK |
| 7 | `web_search` | Balaban CMP + BBS arXiv（3 组） | OK（返回摘要/zbMATH 评论；见 §5.5 表） | OK |
| 8 | `pwsh` | 纯算术（§3.2/§4.1；无数组） | OK | `\Delta\beta=0.257511806833171`、`N_*=4`、`\varepsilon_*=0.0987380`、`C_9^*=7.98005`、`C_{18}^*=3.49003`、`b_4=1.784189/1.810039` |

**`TOOL-FAIL`：0。** 未发生 `ENOENT`/`ripgrep provider failure`/超时。**数值为纯算术（无数组、`EST PEAK<1MB`），§7.7 维度闸门 N/A（无格点/转移矩阵对象）；独立复跑已派 `辅助证明bot1`。**

---

## §8 判级表

| 件 | 判 | 位置 |
|---|---|---|
| 引理 1：`\|S\|_{\rm loc}=\sup_e\sup_\xi\operatorname{osc}_{U_e}S`；`\|S\|_{\rm loc}\le2\|S\|_{{\rm loc},1}\le2\|S\|_{\kappa,w}` | **`[T]`** | §1.2 |
| 精确一步恒等式 `S_{k+1}=S^{(0)}_{k+1}-\ln E[e^{-R_k}|B_b]` | **`[T]`** | §2.1 |
| 递推 `R_{k+1}=G_k+\mathcal T_k(R_k)`、`\mathcal T_k(0)=0` | **`[T]`** | §2.2 |
| `(BAL)\not\Longrightarrow(\beta\text{-FLOW})`（登记 `docs/C2RG-2.md` §2.5 表） | **`[T]`** | §2.4 |
| 残步数重算：`N_*=4`、区间 `[0.0123731,1]`/`[0.0070291,1]`、`b_4=1.784/1.810` | **`[T]`**（算术） | §3.2 |
| 「4 步」$\iff$ `\beta_0=1`；`N_*(\beta_0)=\lceil(\beta_0-\beta_b)/\Delta\beta\rceil` | **`[T]`** | §3.1–§3.2 |
| 端点预算 `\varepsilon_*=0.0987380`、`C_9^*=7.98005`、`C_{18}^*=3.49003` | **`[T]`**（算术） | §4.1 |
| `(stab)\iff(GACT)+C\le C_9^*` | **`[T]`** | §4.2 |
| `(S_act)` 推不出 `(stab)`：截断维数原因 | **`[T]`** | §4.3 |
| `(C1)` 在 `\|\cdot\|_{\rm loc}` 中为假（`\chi_1` 见证，`\rho\ge1`） | **`[T]`** | §5.2 |
| `(C1)`（商边缘方向后）+`(C2)` ⇒ `(stab)`，预算 `\lesssim1.2\times10^{-2}` | **`[C]`**（`\rho=2^{-4}`、`C_2=1` 未算） | §5.1/§5.3 |
| `(C1)`、`(C2)` 本体 | **`[U]`** | §5.4 |
| `(stab)` | **`[U]`** | — |
| 四模型（含 M6） | **`[T]`** | §6 |
| C-2 全 `\beta` | **`[U]`**（未变） | — |

---

## §9 边界（不碰的东西，逐条点名）

- **不重做**端点恒等式（`docs/C2RG-2.md` §2.2/`docs/C2E3-1.md`）、`(M1'b)`（`docs/NTA-13-TUBE-STABILITY-THRESHOLD.md` §3，已 `[T]`）、`(E2)` 的 `C_{SC}`（`docs/C2E2-1-CSC-ENDPOINT.md`）、`(E3)` 通道恒等（`docs/C2RG-E3-r3.md`）。
- **不引** `INDEX-CANONICAL.md` §3 的 `32$`（逐点 `\chi_L\le1` 已撤）、`#13`（`\lambda_2\le1-c`）、§8.2 的 R1–R12、§13 的 13 条。
- **禁区**：不用矩型/求和规则、FKG/Chebyshev、HS、区域/单点条件 Poincaré、`CF402` 的 `e^{24\beta}`、Polchinski、`W_2` 点态/a.e.；不用 `-\log T=-\log M_f-\log K-\log M_f`（`FORK4-R112` §2 `[T]` 否证）。
- **不改他人文件**：只读引用 `C2RG-*`、`C2E2-*`、`NTA-*`、`C3B-*`；本条只新建 `docs/C2BLK-1.md`。
- **数值**：纯算术（§7 第 8 行）；无数组、无内存作业；独立复跑派 `辅助证明bot1`。**§7.7 维度闸门 N/A**（无格点/转移矩阵）。

---

## §10 判决的补强：`(stability)` 不能由 `(BLK)`/`\pi` 推出（`[T]` 反例族），以及它归到的**唯一**全阶量

### 10.1 `[T]` 反例族：`\pi` 只钉住一阶，`\|\cdot\|_{\rm loc}` 是全阶

**命题 10.1.** 对任意 `n\ge2`、任意 `|\lambda|>0`、任意 `\beta_b>0`，取
$$S_{\lambda,n}:=\beta_bS_W+\lambda\,\chi_n(U_{P_0})$$
（`\chi_n` 为 `SU(2)` 的 `j=n/2` 特征标，`\operatorname{osc}\chi_n=2d_n=2(2n+1)`）。则
$$\pi(S_{\lambda,n})=\beta_b,\qquad \big\|S_{\lambda,n}-\beta_bS_W\big\|_{\rm loc}=2(2n+1)|\lambda| .$$
**故「`\pi(S)=\beta_b`」对 `\|S-\beta_bS_W\|_{\rm loc}` 无任何上界**（`n,\lambda` 任意）。∎

**推论 10.2（`[T]`）.** 任何只经 `\pi(S_K)=\beta_b`（以及 `(BAL)` 的 `R_k` 大小、`(S_act)` 的 `|X|\le4` 阶）的论证，都**不能**给出 `(stability)`：`\chi_n` 方向（`n\ge5/2`）在 `\pi` 与 `(S_act)` 之外，却直接进入 `\|\cdot\|_{\rm loc}`。**这就是「不可绕」的确切含义：`\pi` 是阶 1 泛函，`\|\cdot\|_{\rm loc}` 是全阶泛函；两者之间的信息差必须由流的全阶输出（或等价的端点活度界）补齐，不能由阶 1 数据补。**

### 10.2 `[T]` 唯一可补的形：端点全阶活度界，且它的粗界**不够**

由 `docs/C2E2-1-CSC-ENDPOINT.md` §2.1 的全阶形式（把 `n\le6` 截断换掉）：
$$\big\|S_K-\beta_bS_W\big\|_{\rm loc}\ \le\ \sum_{n\ge2}c_n^{(e)}(A_b\beta_b)^{\,n}\ =:\ \varepsilon(A_b,\beta_b),$$
其中 `A_b` 是块化核的活度归一（`docs/C2E2-1-CSC-ENDPOINT.md` §1.3，`[C]`）。用**严格**的动物增长界 `c_n^{(e)}\le A\rho^n`（`\rho\le e\Delta=54.4`，`\Delta=20`；`docs/C2E2-1-CSC-ENDPOINT.md` §2.4 已记）：
$$\varepsilon(A_b,\beta_b)\ \le\ A\frac{(\rho A_b\beta_b)^2}{1-\rho A_b\beta_b}\qquad(\rho A_b\beta_b<1).$$
在端点 I（`\beta_b=0.0123731`）：`\rho\beta_b=0.6730`。逐档数值（`A=1`）：

| `A_b` | `\rho A_b\beta_b` | 粗界 `\varepsilon\le` | 与 `0.0987380` 比 |
|---|---|---|---|
| `1.0` | `0.6730` | `1.385` | **超 14 倍，不够** |
| `0.5` | `0.3365` | `0.1706` | 超 1.7 倍，不够 |
| `0.39` | `0.2625` | `0.0934` | 刚好够 |
| 实测 `c_2..c_6` + 比值 `24` 尾 | — | `\approx0.022` | **够（余量 4.4 倍）** |

**⇒ 判决（补强）.** `(stability)` 的**唯一**可写充分形是
$$\textbf{(ACT)}\quad \exists A_b\le A_b^*\ \forall X\ (|X|\ge2):\ \|\Phi_X(S_K)\|_\infty\le(A_b\beta_b)^{|X|},\qquad A_b^*\ \text{由}\ \varepsilon(A_b^*,\beta_b)=1/9-\beta_b\ \text{定},$$
而**严格的粗界 `A=1,\rho=54.4` 只允许 `A_b\le0.39`——这比任何现成估计都强**（`docs/C2E2-4-HACT-PROOF.md` §2.3 的 `(H_act)` 给 `A_b=1.44\times10^6`，差 6 个数量级，且窗口在 `\beta\le2.85\times10^{-6}$）。用**实测** `c_n`（`n\le6`）+ 增长比 `24` 的尾才在 `A_b=1` 下给 `\varepsilon\approx0.022`；**这正是 `docs/C2E2-1-ENDPOINT-SC.md` §3.4 标 `[U]` 的那条尾 majorant。**

### 10.3 结论与停止判据

`(stability)` **未证**。它的状态是：
1. **不是** `(BLK)`/`(BAL)`/`(S_act)` 的推论（命题 10.1 + 推论 10.2，`[T]`）；
2. 它等价于（在端点常数档上）`(ACT)`，而 `(ACT)` 与 `(E2)` 的 `(SC)` **共用同一条尾巴**——所以 `(stability)` 与 `(E2)` 不是两条独立缺口，而是**同一条全阶活度界的两个常数档**（`C_9^*=7.98005` vs `C_{18}^*=3.49003`）；
3. **具名结构性障碍：阶数不足（order deficit）**——`\pi` 是阶 1，`\|\cdot\|_{\rm loc}` 是全阶；不存在只由阶 1 数据（`\beta_b`）给出的 `\varepsilon` 界（命题 10.1 是见证）。**不可绕的理由**：见证族 `\chi_n`（`n` 任意）在 `\pi` 与 `(S_act)`（`|X|\le4`）之外，却直接进入 `\|\cdot\|_{\rm loc}`；要补只能给全阶活度界 `(ACT)`，而它的粗界不够、细界就是 `(SC)` 的 `[U]` 尾。
4. **`(stability)` 若最终要 `[T]`，需要的是一条**新的**、不依赖 `(SC)` 的全阶界**：要么 `(C1)+(C2)`（§5，线性化 RG 谱隙 + 一步生成界），要么 `(ACT)` 的显式 `A_b\le0.39`（粗界档）/ `A_b=1` + 实测尾（细界档）。**两条都不在库内，也都不是本文件能给出的。**
