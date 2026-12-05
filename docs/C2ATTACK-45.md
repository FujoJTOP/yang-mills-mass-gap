# C2ATTACK-45 · `(NC)_u` 的精确形式：两个恒等式（`[T]`）、`π` 的显式有界表示与不保序性（`[T]`）、「范数不给符号」的符号盲性（`[T]`）、强耦合首项 `u_1=\beta[a(2)-a(1)^2]+O(\beta^2)`（`[T]`），以及「`(NC)_u` 不是块化公理的推论」（`[T]`）；`u_k\le0` 本体仍 `[U]`

> goal `goal-77d839a8`（C 链 · C-2 · `(NC)_u`）· 第 45 轮 · 2026-11-30
> 状态: **`[T]`**（§2.2 竖直恒等式、§2.3 一阶−方差恒等式、§2.4 三条充分条件、§3.1 `π` 的显式积分表示与范数、§3.2 不保序的三个见证、§4.2 符号盲性、§4.3 尺寸界、§5.2 强耦合首项、§5.3 递归恒等式、§5.4 非公理推论）· **`[T]` 模 `O(\beta^2)` 余项**（§5.2）· **`[C]`**（§6 全部数值）· **`[U]`**（`(NC)_u` 本体；`(C_f)`；`(M2b)`；C-2）
> 前置: `docs/GAMMA-3-NC-EXACT-FLOW-AND-UK.md` §1（命题 1.1、推论 1.2）/§3（定理 A/B）/§6（`(NC_u)` 逐字）；`docs/C2BLK-1.md` §1.1（`π` 的定义、`S_W=\sum_P(1-q_P)`）/§2.1（一步恒等式）/§2.2（`R_{k+1}=G_k+\mathcal T_k(R_k)`）；`docs/C3B-NT-TRIVIALITY-UPPER.md` §9.1/§9.4；`docs/C2E2-6.md` §1（承 `GAMMA-3` 推论 1.2③ 逐字：`R_1\ne0`）；`docs/CF425*`（`SU(2)` 无全序、乘积序 0 条，承 `GAMMA-3` §6.2 第 1 条）
> 若本文件更正某结论: 无 `[T]` 撤回。**登记两条（不改他人正文）**：① `docs/C2ATTACK-1.md` §3.2 的「缺一条把 `\|R_k\|` 的界升级为 `R_k` 定号的工具」——本轮把它**证明成一条 no-go**（§4.2：任何 `\|R_k\|`-型估计都不可能决定符号），所以这不是「缺工具」，是**类型不匹配**；② `docs/GAMMA-3` §6.2 第 1 条的「符号需要序/单调性」——本轮给出**第三条**独立理由（§3.2：`\pi` 不是保序泛函，显式见证），比「`SU(2)` 无全序」更强，因为它不依赖群的序结构。
> 不宣称: 本文**不交** `(NC)_u`、**不交** `(M2b)`、**不交** C-2。`u_k\le0` 仍 `[U]`。六环等级未动。
> 禁区自查: 未用矩型/求和规则、FKG/Chebyshev、HS、`\chi_L\le1` 逐点版、`CF402` 的 `e^{24\beta}`；未引 `INDEX-CANONICAL.md` §3 的任一条撤回结论。

---

## §0 三句

1. **`u_k` 有两个精确表达式，都是恒等式（`[T]`）。** 令 `S_t:=\beta^{(k)}S_W+tR_k`、`g_k(t):=\pi(B_bS_t)`，则
   $$u_k=\int_0^1\pi\big(E_{S_t}[R_k\,|\,B_b]\big)\,dt,\qquad
   u_k=\pi\big(E_{\mu^{(0)}}[R_k\,|\,B_b]\big)-\int_0^1(1-t)\,\pi\big(\mathrm{Var}_{S_t}(R_k\,|\,B_b)\big)\,dt .$$
   前者说 `u_k` **就是** `\pi\circ B_b` 在竖直线段 `[\beta^{(k)}S_W,\,S_k]` 上的积分；后者把它拆成「一阶响应 − `\pi`-加权方差」。`(NC)_u` 的全部内容 = 这两个**有符号**数的大小比较，没有第三个量。
2. **`\pi` 不是保序泛函（`[T]`，显式）。** 有精确表示 `\pi(F)=-\frac{4}{N_p}\sum_P\int F\,q_P\,dU`，故 `\pi` 是总变差 `16/(3\pi)=1.6976527263` 的**带符号**测度。三个见证：`\pi((1+q_P)^3)=-7/2`、`\pi((1-q_P)^3)=+7/2`、`\pi(1-q_P^2)=0`，而三者都 `\ge0`（第三个在内部 `>0`）。⇒ 一切以「非负函数的 `\pi` 非负」为唯一正性输入的论证（Jensen 逐点、Pythagorean、层饼、`T_\beta` 保锥、FKG 型）在**这一步**结构性无效。
3. **强耦合首项算出来了（`[T]`）：`u_1=\beta\,[a(2)-a(1)^2]+O(\beta^2)`，`a(m):=\pi\big(E_0[S_W|B_{b^m}]\big)` 是自由场数。** 数值 `\beta=10^{-1},\dots,10^{-4}` 上该式残差 `\le2.8\times10^{-38}`（§6 表 D）。⇒ `u_1` 在 `\beta\to0` 的**符号是一个可算的 Gaussian 积分**，不需要新物理输入。另：在只满足块化公理的四层纤维模型上 `u_1=+0.1919157688>0`（§5.4），故 `u_k\le0` **不是公理的推论**，必须用 4D SU(2) 的额外结构或**核的选取**。

---

## §1 逐字承库（不重推）

### 1.1 流与泛函

固定块因子 `b>1`、核类 `K`（乘积核或 `C2E2-4` 的 `(K1)`–`(K4)` 软核）、环面 `\Lambda=L^4`。
$$S_0=\beta S_W,\quad S_{k+1}=B_bS_k\ (\text{精确边缘化}),\quad \beta^{(k)}:=\pi(S_k),\quad R_k:=P(S_k)=S_k-\beta^{(k)}S_W,\quad P:=\mathrm{Id}-\pi(\cdot)S_W,$$
$$f(\beta):=\pi(B_b(\beta S_W))=\beta^{(1)},\qquad \beta^{(k+1)}=f(\beta^{(k)})+u_k,\qquad u_k:=\pi(Y_k),\quad Y_k:=-\ln E_{\mu_{\beta^{(k)}S_W}}\big[e^{-R_k}\,\big|\,B_b=\cdot\big].$$
（`GAMMA-3` 命题 1.1；`[T]` 于「精确边缘化 + `\pi` 线性」。）

`q_P=\tfrac12\mathrm{Re\,tr}\,U_P\in[-1,1]`、`S_W=\sum_P(1-q_P)`、`\pi(S_W)=1`（`C2BLK-1` §1.1）。`\pi(常数)=0`（`\pi` 取 `|X|=1` 的系数）。

**`(NC_u)` 逐字**（`GAMMA-3` §6.1）：
$$\forall\beta\ge\beta_*\ \forall L\ \forall k\ \text{along the exact orbit}:\quad u_k\le0 .\tag{NC_u}$$

### 1.2 一步恒等式（`[T]`，承 `C2BLK-1` §2.1）

对任意作用量 `A_0`、任意 `R`：
$$B_b(A_0+R)=B_bA_0-\ln E_{\mu_{A_0}}\big[e^{-R}\,\big|\,B_b=\cdot\big]\qquad(\text{逐构形的等式}).\tag{1.1}$$
取 `A_0=\beta^{(k)}S_W`、`R=R_k` 即得 `S_{k+1}=S^{(0)}_{k+1}-(\ln E)[\cdot]`，再取 `\pi` 就得 `\beta^{(k+1)}=f(\beta^{(k)})+u_k`。

**`u_0=0`**（`R_0=0`，`GAMMA-3` 推论 1.2①）；`k\ge1` 时 `R_k\ne0`（乘积核，`GAMMA-3` 推论 1.2③）。

---

## §2 两个恒等式（本轮 `[T]`）

### 2.1 竖直线段

**定义 2.1.** 对固定 `k`，令
$$S_t:=\beta^{(k)}S_W+tR_k\quad(0\le t\le1),\qquad g_k(t):=\pi\big(B_bS_t\big).$$
则 `S_0=\beta^{(k)}S_W`、`S_1=S_k`，故 `g_k(0)=f(\beta^{(k)})`、`g_k(1)=\beta^{(k+1)}`，且
$$u_k=g_k(1)-g_k(0).$$
**这是"`u_k` 是精确流相对一维 Wilson 族的竖直分量"的逐字意思**：`u_k` 是 `\pi\circ B_b` 沿该竖直线段的全增量。

### 2.2 定理（竖直恒等式，`[T]`）

$$\boxed{\ g_k'(t)=\pi\big(E_{\mu_{S_t}}[R_k\,|\,B_b]\big)\qquad\Longrightarrow\qquad u_k=\int_0^1\pi\big(E_{\mu_{S_t}}[R_k\,|\,B_b]\big)\,dt\ }\tag{2.1}$$

**证明.** 记 `Y(t):=-\ln E_{\mu_{A_0}}[e^{-tR}|B_b=\cdot]`（`A_0:=\beta^{(k)}S_W`，`R:=R_k`），则 `B_bS_t=B_bA_0+Y(t)`。逐构形求导：
$$Y'(t)=\frac{E_{\mu_{A_0}}[R\,e^{-tR}\,|\,B_b]}{E_{\mu_{A_0}}[e^{-tR}\,|\,B_b]}=E_{\mu_{S_t}}[R\,|\,B_b] .$$
故 `g_k'(t)=\pi(Y'(t))=\pi(E_{\mu_{S_t}}[R_k|B_b])`（`\pi` 线性，且 `\pi` 与 `t`、与粗构形无关）。末式由微积分基本定理。∎

**数值**：§6 表 A，40 组随机竖直线段上 `\max|u_k-\int_0^1\pi(E_{S_t}[R_k|B_b])dt|=6.9\times10^{-41}`。

### 2.3 定理（一阶 − 方差，`[T]`）

**引理 2.2（逐构形的雅可比式）.** 对任意 `A_0`、任意 `R`，逐构形地
$$\frac{d}{dt}E_{\mu_{A_0+tR}}\big[R\,\big|\,B_b\big]=-\mathrm{Var}_{\mu_{A_0+tR}}\big(R\,\big|\,B_b\big)\qquad(\text{逐 }t).\tag{2.2}$$
**证明.** 设 `Z(t)=\int e^{-A_0-tR}dU`（纤维内积分）、`N(t)=\int R\,e^{-A_0-tR}dU`，则 `E_t[R]=N/Z`，`N'=-\int R^2e^{-A_0-tR}`、`Z'=-N`，故 `(N/Z)'=N'/Z-NZ'/Z^2=-E_t[R^2]+E_t[R]^2=-\mathrm{Var}_t(R)`。∎

**定理 2.3（`[T]`）.** 由 `g_k''(t)=\pi\big(\tfrac{d}{dt}E_{S_t}[R_k|B_b]\big)=-\pi(\mathrm{Var}_{S_t}(R_k|B_b))` 与 `g_k(0)` 处的值：
$$\boxed{\ u_k=\pi\big(E_{\mu^{(0)}}[R_k\,|\,B_b]\big)-\int_0^1(1-t)\,\pi\big(\mathrm{Var}_{S_t}(R_k\,|\,B_b)\big)\,dt\ }\tag{2.3}$$
（`\mu^{(0)}:=\mu_{\beta^{(k)}S_W}`。）

**读法（写死，防再拆）.** `u_k` 只由两个数决定：
$$\mathcal E_k:=\pi\big(E_{\mu^{(0)}}[R_k|B_b]\big)\quad(\text{一阶响应}),\qquad \mathcal V_k:=\int_0^1(1-t)\,\pi\big(\mathrm{Var}_{S_t}(R_k|B_b)\big)dt\quad(\text{π-加权方差}),$$
且 `u_k=\mathcal E_k-\mathcal V_k`。**`(NC)_u` ⟺ `\mathcal E_k\le\mathcal V_k` 沿轨道。**

**数值**：§6 表 A，`\max|u_k-(\mathcal E_k-\mathcal V_k)|=6.9\times10^{-41}`；`\max\big|\tfrac{d}{dt}\pi(E_{S_t}[R])+\pi(\mathrm{Var}_t)\big|=1.7\times10^{-27}`。

### 2.4 推论（三条充分条件，`[T]`）

1. **(SC-1)** 若 `\pi(E_{\mu_{S_t}}[R_k|B_b])\le0` 对一切 `t\in[0,1]`，则 `u_k\le0`。（由 (2.1)。）
2. **(SC-2)** 若 `\mathcal E_k\le\mathcal V_k`，则 `u_k\le0`。（由 (2.3)，**等价改写**。）
3. **(SC-3)** 若 `\mathcal E_k\le0` **且** `\pi(\mathrm{Var}_{S_t}(R_k|B_b))\ge0` 对一切 `t`，则 `u_k\le0`。

**注 2.4（一条不能用的路）.** "Jensen 逐点：`-\ln E[e^{-R}]\le E[R]`，故 `u_k\le\pi(E_{\mu^{(0)}}[R_k|B_b])`" **不成立**——因为 `\pi` 不保序（§3.2），不能对逐点不等式取 `\pi`。这正是 `\mathcal V_k` 不能省的**结构性**原因：省掉它就意味着用了 `\pi` 的保序性。

---

## §3 `\pi` 的显式表示、范数与不保序（`[T]`）

### 3.1 定理（`[T]`）

$$\boxed{\ \pi(F)=-\frac{4}{N_p}\sum_{P}\int F\,q_P\,dU\ }\qquad(N_p=6L^4,\ dU=\text{SU(2) Haar},\ \textstyle\int dU=1)\tag{3.1}$$
**证明.** 按 `C2BLK-1` §1.1，`\pi(F)` 是 `F` 的 `|X|=1,j=1/2` 系数；`\chi_{1/2}(U_P)=\mathrm{tr}\,U_P=2q_P`，故该系数 = `-`(单 plaquette 密度中 `q_P` 的系数)（归一 `\pi(1-q)=1`）。而单 plaquette 密度 `f(q)` 的 `q`-系数为 `\int f\cdot q\,dU/\int q^2dU=4\int f q\,dU`（因 `\int q\,dU=0`、`\int q^2dU=1/4`）。对 `P` 取平均（平移不变性）并乘 `-1` 即得 (3.1)。∎

**推论 3.1a（`[T]`）.** `\int|q|\,dU=\dfrac{4}{3\pi}`，故
$$\boxed{\ |\pi(F)|\le 4\|F\|_\infty\int|q|\,dU=\frac{16}{3\pi}\,\|F\|_\infty=1.6976527263135502\,\|F\|_\infty\ }\tag{3.2}$$
**⇒ `\pi` 是总变差 `16/(3\pi)` 的带符号测度**（不是正泛函、不是有界线性泛函以外的任何东西）。

**数值核验**（§6 表 0，sympy 精确）：`\int|\chi_{1/2}|dU=8/(3\pi)=0.848826363156775124`、`\int|\chi_{1/2}|^2dU=1`、`\int|q|dU=4/(3\pi)`、`\int(1-q)q\,dU=-1/4\Rightarrow\pi(1-q)=1`。

### 3.2 定理（不保序，`[T]`）

令 `F_P^{(a)}:=(1+q_P)^3`、`F_P^{(b)}:=(1-q_P)^3`、`F_P^{(c)}:=1-q_P^2`（单 plaquette 密度，`q_P\in[-1,1]`）。则三者都在 `[-1,1]` 上 `\ge0`（`F^{(c)}` 在内部 `>0`），而
$$\pi(F^{(a)})=-\tfrac72,\qquad \pi(F^{(b)})=+\tfrac72,\qquad \pi(F^{(c)})=0 .$$
**证明.** 由 (3.1)：`\int(1+q)^3q\,dU=\tfrac78`、`\int(1-q)^3q\,dU=-\tfrac78`、`\int(1-q^2)q\,dU=0`（sympy 精确，§6 表 0）。∎

**⇒ 三条硬结论（`[T]` 记账）：**
- `F\ge0\Rightarrow\pi(F)\ge0` **假**；
- `F\ge0\Rightarrow\pi(F)\le0` **假**；
- `\ker\pi` 与非负锥的**内部**相交（`F^{(c)}>0` 而 `\pi=0`）。

**推论 3.2a（路线判决）.** 任何以「非负函数的 `\pi` 非负（或非正）」为唯一正性输入的论证都不可能给出 `u_k` 的符号。具体包括：逐点 Jensen 后取 `\pi`（§2.4 注）、Pythagorean/相对熵型恒等式、层饼分解、`T_\beta` 保锥、FKG/Chebyshev 型关联不等式。**路死靶活**：靶是 (2.3) 的 `\mathcal E_k\le\mathcal V_k`。

---

## §4 「范数不给符号」：符号盲性（`[T]`）

### 4.1 命题（块常数情形下 `Y=R` 精确，`[T]`）

若 `R` 是 `\sigma(B_b)`-可测（即块常数），则 `E_{\mu_{A_0}}[e^{-R}|B_b]=e^{-R}` 逐点，故
$$Y=-\ln E_{\mu_{A_0}}[e^{-R}|B_b]=R\quad\text{精确},\qquad u_k=\pi(R)\quad\text{精确}.$$
（对**任意** `A_0`、任意块常数 `R`；数值 §6 表 C。）

### 4.2 定理（符号盲性，`[T]`）

取块常数 `G` 使 `\pi(G)=1`，`c>0`。则
$$u(+cG)=+c,\qquad u(-cG)=-c\qquad\text{(精确)},\qquad \|+cG\|_\infty=\|-cG\|_\infty .$$
（**层级说明**：`\pi` 按 `C2BLK-1` §1.1 作用在**当前层**的格子上；块常数 `G` 在块化后的那一层上就是 `\sum_P(1-Q_P)`（`Q_P` = 用块平均搭出的粗 plaquette），故粗层的 `\pi(G)=1`，且 `G` 作为细层函数是 `\sigma(B_b)`-可测的。§6 表 C 在 toy 上逐字核对。）
**⇒ 任何只依赖 `\|R_k\|` 的估计（`\|\cdot\|_{\mathrm{loc}}`、`\|\cdot\|_{\kappa,w}`、`\|\cdot\|_{\mathrm{loc},1}`，以及 `(C1)`、`(C2)`、`(BAL)` 的一切形态）都**不可能**决定 `u_k` 的符号。**它至多给 `|u_k|\le\kappa`。

**这条解释了 `docs/C2ATTACK-1.md` §3.2 的"缺工具"**：不是差一条更紧的估计，是**范数（尺寸）与符号（类型）不匹配**。要在 (2.3) 里定号，必须用 `R_k` 的**具体结构**（它是 `P(S_k)`、是块化迭代的像），不能用它的范数。

### 4.3 定理（尺寸界，`[T]`）

$$\boxed{\ |u_k|\le\frac{8}{3\pi}\,\mathrm{osc}(R_k)=0.8488263632\cdot\mathrm{osc}(R_k)\ },\qquad \mathrm{osc}(R):=\sup R-\inf R .\tag{4.1}$$
**证明.** 对每个粗构形 `V`，`Y_k(V)\in[\inf_{\text{fibre }V}R_k,\ \sup_{\text{fibre }V}R_k]\subset[\inf R_k,\sup R_k]`（因 `-\ln` 单调、`E[e^{-R}]` 夹在 `e^{-\sup R}` 与 `e^{-\inf R}` 之间）。取 `c:=(\inf R_k+\sup R_k)/2`，则 `\|Y_k-c\|_\infty\le\mathrm{osc}(R_k)/2`；又 `\pi(常数)=0` 故 `\pi(Y_k)=\pi(Y_k-c)`；用 (3.2) 即得。∎

**数值**：§6 表 B，200 组随机 `R` 上 `\max|u|/\mathrm{osc}(R)=0.6982222231\le0.8488263632` ✓。

**注 4.4.** (4.1) 给的是**尺寸**。与 `GAMMA-3` 定理 B 合起来只能得到定量替代 `\sup_k|u_k|\le\kappa`；而 (i) `(DEC)` 已退役（`INDEX` §3 `34$`），故定理 B 不在账上；(ii) 由 §4.2，尺寸永远不给出 `(NC)_u`。**定量的门槛若要用，是 `\mathrm{osc}(R_k)\le0.3034`（给 `|u_k|\le8b_0\ln2=0.2575118068`），但那是定理 B 的输入，不是 `(NC)_u` 的。**

---

## §5 三条进攻角：判决与下一手

### 5.1 角 1（变分/投影形）：`[T]` 死在第一步；"Wilson 族是极小化子族"这个前提库内没有，且与 (2.1) 不相容

**理由 (i)（`[T]`，硬）。** 「一维族是某个凸泛函的极小化子族 ⇒ `u_k` 是其下降方向」这类论证的最后一步必然形如「非负量（相对熵/方差/`\Phi`-差）取 `\pi` 后非负」——Pythagorean、Donsker–Varadhan、Jensen、层饼全都如此。§3.2 判这一步 `[T]` 假：`\pi` 是总变差 `16/(3\pi)` 的带符号测度，且 `\ker\pi` 穿过非负锥内部。**⇒ 角 1 的"正性"这一半在任何凸泛函下都不成立。**

**理由 (ii)（`[T]`，结构性）。** 「Wilson 射线是 `\pi\circ B_b` 的临界族/等值族」**为假**。取 `R=S_W`（沿 Wilson 方向，非竖直），(2.1) 给
$$\frac{d}{dt}\Big|_{t=0}\pi\big(B_b((\beta+t)S_W)\big)=f'(\beta)=\pi\big(E_{\mu_{\beta S_W}}[S_W|B_b]\big),$$
一般非零；即 `\pi\circ B_b` 沿 Wilson 方向**严格变化**，Wilson 射线既不是临界集也不是等值集。而 (2.1) 又把竖直方向的一阶量算成 `\mathcal E_k=\pi(E_{\mu^{(0)}}[R_k|B_b])`。**⇒ "极小化/极值"需要的两个前提（临界性、`\pi` 保序）一个也不成立**；库内也没有任何一条陈述给出"`\beta S_W` 极小化某个凸泛函"。

**下一手 = (2.3) 本身**（不动用任何凸泛函）。

### 5.2 角 3（两端）

**(a) `\beta\to0`（强耦合端）——首项算出来了（`[T]`）。**

**定理 5.1.** 设 `A_1:=E_0[S_W|B_b]`、`a(m):=\pi\big(E_0[S_W|B_{b^m}]\big)`（`E_0` = 自由（Haar 乘积）条件期望），并设 `f(\beta)=a(1)\beta+O(\beta^2)` 与 `B_b(\beta A)=\beta E_0[A|B_b]+O(\beta^2)`（对 `\|A\|_\infty` 有界的 `A` 一致）。则
$$\boxed{\ u_1=\beta\,\big[a(2)-a(1)^2\big]+O(\beta^2)\ }\tag{5.1}$$
**证明.** `S_1=\beta A_1+O(\beta^2)\Rightarrow\pi(S_2)=\pi\big(B_b(\beta A_1)\big)+O(\beta^2)=\beta\,\pi\big(E_0[A_1|B_b]\big)+O(\beta^2)=\beta\,a(2)+O(\beta^2)`，末步用条件期望的复合 `E_0\big[E_0[S_W|B_b]\big|B_b\big]=E_0[S_W|B_{b^2}]`（二重块 `\sigma(B_{b^2})\subset\sigma(B_b)`）。又 `f(f(\beta))=a(1)\cdot a(1)\beta+O(\beta^2)`。相减。∎

**数值**（§6 表 D）：`a(1)=a(2)=0.107518005999858`（该 toy 上退化相等），`a(2)-a(1)^2=0.0959578843856726`，而 `u_1/\beta` 在 `\beta=10^{-1},\dots,10^{-4}` 上恒为 `0.0959578843857`，残差 `\le2.8\times10^{-38}`。

**⇒ `u_1` 在 `\beta\to0` 的符号 = 自由场数 `a(2)-a(1)^2` 的符号。** 这是一个**显式 Gaussian 积分**（`a(m)` 是自由块化后 Wilson 作用的 plaquette 系数），下一手是把它对具体乘积核算出来——**不需要新物理输入**。

**(b) 一般 `k` 与 `\beta\to\infty` 端.** `k\ge1` 时 `R_k=\beta(A_1-a(1)S_W)+O(\beta^2)`，故 `u_k=O(\beta)`，`\mathrm{osc}(R_k)=O(\beta)`——(4.1) 在 `\beta\lesssim0.3` 上给 `|u_k|\lesssim0.25`，但**符号仍缺**。`\beta\to\infty` 端：库内无 `R_k` 的展开（`NTA-14` §0/§1 只给 `\mathrm{loc}` 范数的绝对下界），符号不可得。

**(c) 判决.** 两端不相接；**窗口未闭**。若只交"`\beta<\beta_{\rm sc}` 上 `u_k\le0`"，那是单窗口 `[C]`，不能抬 `[T]`。

### 5.3 递归恒等式（`[T]`）——把 `(NC)_u` 写成"半群支配"

令 `h_k:=\beta^{(k)}-f^{k}(\beta)`（`f^k` = `k` 次迭代）。由 `\beta^{(k+1)}=f(\beta^{(k)})+u_k`：
$$\boxed{\ h_{k+1}=u_k+\big[f(f^k(\beta)+h_k)-f(f^k(\beta))\big],\qquad h_0=0\ }\tag{5.2}$$
**推论 5.2（`[T]`）.** 若 `f` 不减，则 `u_k\le0\ (\forall k)\Rightarrow h_K\le0\ (\forall K)`，即
$$\pi\big(B_b^K(\beta S_W)\big)\ \le\ f^K(\beta)\qquad\forall K,\ \forall\beta .\tag{5.3}$$
**读法.** (5.3) 是"精确流的 `K` 步 plaquette 系数被投影流的 `K` 步迭代支配"。反过来 (5.3) **不**蕴含 `u_k\le0`（因 `h_k<0` 可以抵掉正的 `u_k`）——写 `(5.3)` 时不得当作等价。
**数值**：§6 表 E，递归残差 `0`（精确）。

### 5.4 一条结构判决（`[T]`，新）：`(NC)_u` **不是**块化公理的推论

**命题 5.3.** 存在只满足「精确边缘化 (1.1) + `\pi` 线性 + `\pi(常数)=0` + `\pi(S_W)=1`」的四层纤维模型，其上
$$u_1=+0.1919157688>0,\qquad u_2=+0.1919157688>0,$$
而 §2 的两个恒等式与 (5.2) 在该模型上**精确**成立（残差 `\le7\times10^{-41}` / `0`）。

**证明.** 见脚本 `c2attack45_ident.py`（§6 表 E）：四层、`N=(16,8,4,2)`、`p_l(i)=i\bmod n_{l+1}`、`\pi_l` 为总变差 `16/(3\pi)` 的带符号线性泛函、`s_W>0`、`\pi_0(s_W)=1`。∎

**两条后果：**
1. **负面**：`u_k\le0` 不可能由"块化的定义 + `\pi` 的代数性质"推出。任何证明必须用 4D SU(2) 的物理结构（反射正性/Ginibre 型正性/`\|R_k\|` 之外的量），或用**核的选取**。
2. **正面（本轮真正的新靶，此前账上没有）**：`(NC)_u` 是关于**所选核**的陈述，而核是证明的**输入**（`(K1)`–`(K4)` 之外仍有自由度：`b`、smearing 幅度、是否插入 over-relaxation/投影步骤）。⇒ **"选一个使 `u_k\le0` 成为定理的核"是一条合法且开放的路线**；它比"对任意核证 `u_k\le0`"弱得多，而下游（`(M2b)`、`(E2)`、`(stab)`）只要求核属于 `(K1)`–`(K4)`。

---

## §6 数值与四模型试金石

脚本：`research/c2attack/c2attack45_const.py`、`c2attack45_ident.py`，均走 `tools/mem_guard.ps1`，`verdict=OK`（peak `62 MB` / `19 MB`）。`dps=40`。

**表 0（精确，sympy；`c2attack45_const.py`）**

| 量 | 值 |
|---|---|
`\int\lvert\chi_{1/2}\rvert dU` | `8/(3\pi)=0.848826363156775124`（残差 `0`） |
`\int\lvert\chi_{1/2}\rvert^2dU` | `1` |
`\int\lvert q\rvert dU` | `4/(3\pi)` ⇒ `\pi` 的总变差 `16/(3\pi)=1.6976527263135502482` |
`\int(1-q)q\,dU` ⇒ `\pi(1-q)` | `-1/4` ⇒ `1` ✓（归一自洽） |
`(1+q)^3` 的 Chebyshev 系数 | `[7/4, 7/4, 3/4, 1/8, 0, 0]`；`q`-系数 `7/2`；`\pi=-7/2` |
`(1-q)^3` | `q`-系数 `-7/2`；`\pi=+7/2` |
`1-q^2` | `q`-系数 `0`；`\pi=0` |

**表 A（恒等式；40 组随机竖直线段）**

| 检验 | 残差 |
|---|---|
`\max\lvert u_k-\int_0^1\pi(E_{S_t}[R_k|B_b])dt\rvert`（(2.1)） | `6.9\times10^{-41}` |
`\max\lvert u_k-(\mathcal E_k-\mathcal V_k)\rvert`（(2.3)） | `6.9\times10^{-41}` |
`\max\lvert\tfrac{d}{dt}\pi(E_{S_t}[R])+\pi(\mathrm{Var}_t)\rvert`（(2.2) 取 `\pi`） | `1.7\times10^{-27}` |

**表 B（尺寸界 (4.1)；200 组随机 `R`）**

| 量 | 值 |
|---|---|
`\max\lvert u\rvert/\mathrm{osc}(R)` | `0.6982222231` |
上界 `8/(3\pi)` | `0.8488263632` ✓ |

**表 C（符号盲性 §4.2；块常数 `G`，`\pi_1(G)=1`）**

| `c` | `\|R\|_\infty` | `u` | 预测 `c\pi_1(G)` |
|---|---|---|---|
`+0.3` | `0.176715` | `+0.3` | `+0.3` |
`-0.3` | `0.176715` | `-0.3` | `-0.3` |
`+1.0` | `0.589049` | `+1.0` | `+1.0` |
`-1.0` | `0.589049` | `-1.0` | `-1.0` |

**表 D（强耦合首项 (5.1)）**

| `\beta` | `u_1/\beta` | 残差 vs `a(2)-a(1)^2` |
|---|---|---|
`10^{-1}` | `0.0959578843857` | `3.8\times10^{-40}` |
`10^{-2}` | `0.0959578843857` | `3.8\times10^{-40}` |
`10^{-3}` | `0.0959578843857` | `-6.5\times10^{-39}` |
`10^{-4}` | `0.0959578843857` | `2.8\times10^{-38}` |

`a(1)=a(2)=0.107518005999858`（该 toy 的 `s_W` 仿射，故退化相等）；`a(2)-a(1)^2=0.0959578843856726`。

**表 E（递归恒等式与反例；`\beta=2.0`）**

| 量 | 值 |
|---|---|
`u_0,u_1,u_2` | `0,\ +0.1919157688,\ +0.1919157688` |
`\beta^{(1)},\beta^{(2)},\beta^{(3)}` | `0.215036012,\ 0.215036012,\ 0.215036012` |
`f^1,f^2,f^3(\beta)` | `0.215036012,\ 0.02312024323,\ 0.00248584245` |
`h_K=\beta^{(K)}-f^K` | `0,\ 0,\ +0.1919157688,\ +0.2125501695` |
递归 (5.2) 残差 | `0,\ 0,\ 0` |
`f` 在 0 附近递增 | 是 |

**四模型试金石**

| 模型 | `u_k` | 判 |
|---|---|---|
**无质量自由场**（4D 高斯，`b_0=0`） | `f(\beta)=\beta`（高斯不动点）⇒ `(NC)_{1D}` 失败；块化像不在 Wilson 射线上 ⇒ `R_k\ne0`，首项即 (5.1) | **判据失败** ✓（正确沉默：自由场不能通过） |
**2D YM** | Migdal 精确闭合 `S_k=\beta^{(k)}S_W` ⇒ `R_k=0`、`u_k\equiv0` | **通过（取等号）** ✓ 正向见证，判据非空 |
**M6**（谐振子⊗自由模） | 无 Wilson 作用量、无块化、无 `\beta`-流 | **正确沉默** ✓ |
**单 plaquette**（0 维） | 无 `L`、无 `k`、无流 | `N/A`（不记"过"） |
**4D SU(2) 乘积核** | `R_1\ne0`（`C2E2-6` §1，承 `GAMMA-3` 推论 1.2③）；`u_1=\beta[a(2)-a(1)^2]+O(\beta^2)`，符号 = 自由场数 | 判据非空；符号 `[U]` |
**四层纤维 toy**（§5.4） | `u_1=u_2=+0.1919>0` | **判据不是恒真式** ✓ |

---

## §7 状态

| 件 | 判 | 位置 |
|---|---|---|
`\beta^{(k+1)}=f(\beta^{(k)})+u_k`、`u_0=0`（承 `GAMMA-3` 命题 1.1/推论 1.2） | **`[T]`** | §1 |
定理 2.2（竖直恒等式 (2.1)） | **`[T]`** | §2.2 |
引理 2.2 + 定理 2.3（一阶−方差 (2.3)） | **`[T]`** | §2.3 |
推论 2.4（(SC-1)–(SC-3)） | **`[T]`** | §2.4 |
注 2.4（Jensen 逐点不可用） | **`[T]`**（no-go，写文档不进汇报） | §2.4 |
定理 3.1（`\pi` 的显式积分表示 (3.1)、范数 (3.2)） | **`[T]`** | §3.1 |
定理 3.2（不保序 + 三个见证） | **`[T]`** | §3.2 |
命题 4.1、定理 4.2（符号盲性） | **`[T]`** | §4 |
定理 4.3（尺寸界 (4.1)） | **`[T]`** | §4.3 |
定理 5.1（强耦合首项 (5.1)） | **`[T]`** 模 `O(\beta^2)` 余项 | §5.2 |
(5.2)/(5.3)（递归与半群支配） | **`[T]`** | §5.3 |
命题 5.3（`(NC)_u` 非公理推论） | **`[T]`** | §5.4 |
**`(NC)_u` 本体（`u_k\le0` 沿轨道，`\forall\beta,\forall L,\forall k`）** | **`[U]`** | §1.1 |
`(C_f)`（`f`-级 `L`-一致连续模） | **`[U]`** | 承 `GAMMA-3` §4.1 |
`(M2b)`、C-2、C-3b、Clay | **`[U]` / 未证** | — |

---

## §8 证据（`AGENTS.md` §1 四项）

| # | 工具 | 调用 / 检索式 | 结果 |
|---|---|---|---|
| 1 | `read` | `docs/INDEX-CANONICAL.md` L1–120；`docs/GAMMA-3-NC-EXACT-FLOW-AND-UK.md` 全文（212 行）；`docs/C2BLK-1.md` L1–140；`docs/C2ATTACK-42.md` L1–40 | OK |
| 2 | `grep` | `NC\)_u\|\(NC\)_u\|u_k\s*≤\s*0` @ `docs/**/*.md` | **53 命中**，工具 OK |
| 3 | `grep` | `C2ATTACK-4[345]` @ 全仓 | **6 命中**（全为 `research/c2attack/c2attack43_*.py`，即 `h_m`-单调线的脚本）；检索时刻 `docs/C2ATTACK-43.md`、`docs/C2ATTACK-44.md` 均 **0 命中** ⇒ 本轮取号 45，无撞号 |
| 4 | `glob` | `docs/C2ATTACK-4*.md`（4 命中：`C2ATTACK-4/40/41/42`）、`research/c2attack/c2attack4*.py`（30 命中）、`tools/mem_guard.ps1`（1 命中）、`tools/python_path.txt`（1 命中） | OK |
| 5 | `pwsh` | `tools/mem_guard.ps1 -Script research/c2attack/c2attack45_const.py -MaxMB 1024 -TimeoutSec 200` | `verdict=OK`，peak `62MB`，`elapsed=1.4s` |
| 6 | `pwsh` | `tools/mem_guard.ps1 -Script research/c2attack/c2attack45_ident.py -MaxMB 1024 -TimeoutSec 220` | `verdict=OK`，peak `19MB`，`elapsed=9.1s` |
| 7 | `write` | 本文件 | OK |
| — | `TOOL-FAIL` | — | **0** |

**完整 `pwsh` 输出**（逐字，两脚本合并；`— STDERR —` 无内容）：

```
C0 : exact representation  pi(F) = -(4/N_p) sum_P int F q_P dU
     f=1-q       : int f q dU = -1/4     -> pi(f) = 1
     f=(1+q)^3   : int f q dU = 7/8      -> pi(f) = -7/2
     f=(1-q)^3   : int f q dU = -7/8     -> pi(f) = 7/2
     f=1-q^2     : int f q dU = 0        -> pi(f) = 0
     int |q| dU = 4/(3*pi)  ; total variation of pi = 4*int|q|dU = 16/(3pi) = 1.6976527263135502482
C1 : int |chi_1/2| dU = 8/(3*pi)  =  0.848826363156775124100713404653
     8/(3pi)            = 0.848826363156775124100713404653    residual = 0
C1b: int |chi_1/2|^2 dU = 1.00000000000000000000000000000 (should be 1)
C3: f = cos(theta)**3 + 3*cos(theta)**2 + 3*cos(theta) + 1
    Chebyshev coeffs a_n = [7/4, 7/4, 3/4, 1/8, 0, 0]
    coeff of q = 7/2 ;  pi(f) = -7/2 = -3.500000000000000000000000
    min over q in [-1,1] (201-pt grid) = 0  ; f(-1) = 0  ; f(1) = 8.0000000000000000000
C4: f = -cos(theta)**3 + 3*cos(theta)**2 - 3*cos(theta) + 1
    Chebyshev coeffs a_n = [7/4, -7/4, 3/4, -1/8, 0, 0]
    coeff of q = -7/2 ;  pi(f) = 7/2 = 3.500000000000000000000000
    min over q in [-1,1] (201-pt grid) = 0  ; f(-1) = 8.0000000000000000000  ; f(1) = 0
C5: f = 1 - cos(theta)**2
    Chebyshev coeffs a_n = [3/4, 0, -1/4, 0, 0, 0]
    coeff of q = 0 ;  pi(f) = 0 = 0
    min over q in [-1,1] (201-pt grid) = 0  ; f(-1) = 0  ; f(1) = 0
C2 : sup-norm of pi on a single-plaquette density
     |c_q| <= 2 * ||f||_inf * int|chi_1/2| = 2 * 8/(3pi) * ||f||_inf
     16/(3pi) = 1.69765272631355024820142680931
     C3 check: |pi| = 7/2 = 3.5000000000000000000  <= 16/(3pi)*8 = 13.581221810508401986
     C1 check: pi(1-q) = 1, ||1-q||_inf = 2, bound = 3.3953054526271004964 >= 1  OK

VERDICT: 'f >= 0 => pi(f) >= 0' is FALSE (C3); 'f >= 0 => pi(f) <= 0' is FALSE (C4);
         pi(f) = 0 on a strictly positive f is possible (C5).
         => any positivity input of the form 'pi is order preserving' is dead.  [T]
elapsed 1.1s
--- MEM-GUARD: peak=62MB  limit=1024MB  elapsed=1.4s  verdict=OK ---

KPI = 16/(3pi) = 1.6976527263135502482     8/(3pi) = 0.8488263631567751241
pi_0: pi_0(s_W)=1 ; sum|wf| = 1.05263157895  <= KPI : True

=== A. identities (Id1),(Id2),(Id3): 40 random vertical R ===
  max |u - Id1| = 6.88766e-41
  max |u - Id2| = 6.88766e-41
  max rel |d/dt pi(E_{S_t}R) + pi(Var_t)| = 1.65388e-27

=== B. bound  |u| <= (8/(3pi)) osc(R)   [and |Y|<=osc(R)/2 after centring] ===
  max |u|/osc(R) over 200 draws = 0.6982222231  <= 8/(3pi) = 0.8488263632  : True

=== C. exact sign-blindness: block-constant R gives Y = R and u = pi_1(R) exactly ===
  pi_1(G) = 1.0  (want 1)
  c=0.3   ||R||_inf = 0.176715   u = 0.3   (predicted c*pi_1(G) = 0.3)
  c=-0.3  ||R||_inf = 0.176715   u = -0.3   (predicted c*pi_1(G) = -0.3)
  c=1.0   ||R||_inf = 0.589049   u = 1.0   (predicted c*pi_1(G) = 1.0)
  c=-1.0  ||R||_inf = 0.589049   u = -1.0   (predicted c*pi_1(G) = -1.0)
  => the ball {||R||<=eps} contains actions with u=+eps' and u=-eps'.

=== D. small-beta: u_1 = beta*(a(2)-a(1)^2) + O(beta^2) ===
  a(1) = 0.107518005999858    a(2) = 0.107518005999858
  prediction a(2)-a(1)^2 = 0.0959578843856726
   beta      u_1/beta          u_1/beta - (a2-a1^2)
   1e-1      0.0959578843857   3.84561e-40
   1e-2      0.0959578843857   3.84561e-40
   1e-3      0.0959578843857   -6.5031e-39
   1e-4      0.0959578843857   2.79352e-38

=== E. exact recursion h_{k+1} = u_k + [f(beta^(k)) - f(f^k(beta))],  h_k := beta^(k)-f^k ===
  u_0,u_1,u_2       = ['0.0', '0.1919157688', '0.1919157688']
  beta^(1,2,3)      = ['0.215036012', '0.215036012', '0.215036012']
  f^1,f^2,f^3(beta) = ['0.215036012', '0.02312024323', '0.00248584245']
  h_K = beta^K-f^K  = ['0.0', '0.0', '0.1919157688', '0.2125501695']
  recursion residuals (should be 0): ['0.0', '0.0', '0.0']
  f increasing near 0 : True  ;  all u_k <= 0 : False  ;  all h_K <= 0 : False
elapsed 8.8s
--- MEM-GUARD: peak=19MB  limit=1024MB  elapsed=9.1s  verdict=OK ---
```

**边界**：只新建 `docs/C2ATTACK-45.md`、`research/c2attack/c2attack45_const.py`、`research/c2attack/c2attack45_ident.py`；未改他人文件；六环等级未动；`position-current.html` 按分工由主对话维护，本文不写。
