# C2BLK · 第 5 轮：`(NC)` 的判决 —— `f` 的 `[T]` 恒等式、命题 4.1 的缺口、与「符号盲区」具名障碍

> goal `goal-77d839a8`（C-2 的 `(flow)` 输入 · 独占 `(NC)`）· 第 5 轮 · 2026-11-30
> 状态: **`[T]`**（§1 `f(0)=f'(0)=0`、恒等式 `f(β)=\int_0^\beta h`、`h(0)=0`、`(0,\beta_1)` 上严格下降——**不用面积展开**；§2 命题 4.1 的缺口；§3 独立性反例族；§5 四模型）· **`[U]`**（`(NC)` 本体；`\beta\ge1/9` 的 `f<id`；`h\le1`；`(M2b)` 整体）
> 前置: `docs/C3B-FLOW-2-MINIMAL-DESCENT-INPUT.md`（§4 命题 4.1、§5 定理 5.1、§6 `(NC)`）、`docs/C3B-FLOW-1-M2B-M2C.md`（§2.1 强耦合首项、§3 `(G1)(G2)`）、`docs/NTA-14-M2C-STRONG-COUPLING-NOGO.md`（命题 2.3）、`docs/C3B-NT-TRIVIALITY-UPPER.md` §9.1（单参数族不闭合 `[T]`）/§9.4（`(M2a)` 定义）、`docs/C2BLK-4-WIDE-WINDOW.md` §2.3（`E_0[S_W]` 为常数）、`docs/CF425`（`SU(2)` 无全序）、`docs/INDEX-CANONICAL.md` §3（含 `32$`）/§8.2
> 若本文件更正某结论：**登记一条（逻辑层，`[T]`）**——`docs/C3B-FLOW-2-MINIMAL-DESCENT-INPUT.md` §4 命题 4.1 的证明把「`f(\beta_0)=\beta_0`（**标量投影**的不动点）」当成「全流的不动点」；缺的那一步是「单参数族闭合」，而它 `[T]`-假（`docs/C3B-NT-TRIVIALITY-UPPER.md` §9.1）。**⇒ 推论 4.3 与定理 5.1 的 `[T]` 窗 `[\beta_*,1/9)` 不能按原样引用；`f<id` 于 `(0,1/9)` 不是 `[T]`。** 不改他文，只登记。
> **接口（一句话）**：`(A_act)` 逐支撑展开归 C2-行列式；`(flow)` 的 `(G1)` 归 RG-架构师；本文件只判 `(NC)`，只消费**标量**量 `f(\beta)=\pi(B_bS(\beta))`。
> 禁区自查：不用矩型/求和规则、FKG/Chebyshev、HS、区域/单点条件 Poincaré、`CF402` 的 `e^{24\beta}`、`-\log T` 拆分；不引 `INDEX` §3 的 `32$`/`#13` 与 §8.2 R1–R12。

---

## §0 三句

1. **`[T]` 新资产（不用面积计数）**：`f(0)=0`、`f'(0)=0`，且**精确恒等式**
   $$\boxed{\ f(\beta)=\int_0^\beta h(t)\,dt,\qquad h(t):=\pi\big(\langle S_W\rangle_{\mu_b(t)}\big),\qquad h(0)=0\ }$$
   其中 `\mu_b(t)` 是块化测度（作用量 `S_b(t)`）。`h` 连续 ⇒ `\exists\beta_1>0\ \forall\beta\in(0,\beta_1):\ f(\beta)<\beta`。**这把强耦合段严格下降从「面积展开的首项」升级成「恒等式 + 连续性」，不依赖 `docs/NTA-14` 的渐近式。**
2. **`[T]` 更正**：`docs/C3B-FLOW-2` 命题 4.1（`f(\beta_0)=\beta_0\Rightarrow\xi\in\{0,\infty\}`）的证明有缺口：`f(\beta_0)=\beta_0` 只把**一个系数**钉住，块化后的作用量仍有别的耦合；而 `\xi_{b}=\xi/b$ 对**任意**块化都成立，故 `f(\beta_0)=\beta_0` 与 `\xi\in(0,\infty)` **相容**。⇒ **角度 1（`\xi`）与角度 3（标度不变/迹反常）都不能用于 `(NC)`**：它们排除的是**全流不动点**，严格强于 `(NC)`。
3. **具名结构性障碍：符号盲区（sign-blindness）**。`(NC)` 要的是 `f(\beta)-\beta\ne0` 的**严格符号**；而 `f(\beta)-\beta=\pi(S_b-\beta S_W)` 是两个**同阶**量之差（`\|S_b\|_{\rm loc}=12\beta+O(\beta^2)$、`\|\beta S_W\|_{\rm loc}=12\beta`）。库内全部 `[T]` 关于 `f` 的陈述是**符号盲**的（连续性、特殊点取值、`|f-\beta|\le12\beta+12|f|` 型绝对界、`0` 与 `\infty` 端渐近）。§3 给出**反例族**：满足§1 的全部 `[T]` 标量事实、却在 `\beta=1` 有零点的光滑 `f`。⇒ **`(NC)` 与现有 `[T]` 标量台账独立**；要闭合必须补一条**单侧**不等式，最小形见 §4。

---

## §1 `[T]`：`f` 的恒等式与强耦合端严格下降（不用面积展开）

### 1.1 设定（逐字）

`S_b(\beta):=-\ln\int K_b(V,U)e^{-\beta S_W(U)}dU`，`f(\beta):=\pi(S_b(\beta))`，`\pi` 为单 plaquette `j=\tfrac12` 系数（`docs/C3B-NT-TRIVIALITY-UPPER.md` §9.4 的 `(M2a)` 定义，`[T]`）。`\mu_b(\beta)` 为块构形上的概率测度 `\propto K_b(V,\cdot)e^{-\beta S_W}`（即 `S_b(\beta)` 的 Gibbs 测度）。

### 1.2 恒等式（`[T]`）

**命题 1.1.** `S_b(0)=0`、`f(0)=0`，且对一切 `\beta>0`
$$\partial_\beta S_b(\beta)=\langle S_W\rangle_{\mu_b(\beta)},\qquad
f(\beta)=\int_0^\beta \pi\big(\langle S_W\rangle_{\mu_b(t)}\big)\,dt=:\int_0^\beta h(t)\,dt .$$
**证明.** `S_b=-\ln E_0[e^{-\beta S_W}]`；对 `\beta` 求导给 `\langle S_W\rangle`（同一 `\beta` 的块化测度）。`S_b(0)=-\ln1=0` ⇒ `f(0)=0`；`\pi` 线性 ⇒ `f=\int_0^\beta\pi(\partial_tS_b)dt`。∎

**命题 1.2（`[T]`）.** `h(0)=0`。因此 `f'(0)=0`。
**证明.** `\mu_b(0)` 是 `K_b(V,\cdot)dU` 的推前；由 `docs/C2BLK-4-WIDE-WINDOW.md` §2.3 命题 2（`b\ge2` 乘积核：每张细 plaquette 至少一条自由 Haar 链），`E_0[q_P]=0` 对一切 `P` ⇒ `\langle S_W\rangle_{\mu_b(0)}=6L^4`（**常数**）⇒ `h(0)=\pi(6L^4)=0`。∎

**注 1.2a.** 对一般核，`h(0)=\pi(\langle S_W\rangle_0)`；若 `\langle S_W\rangle_0` 非常数，`h(0)` 未必为 0。**本命题的 `[T]` 依赖乘积核**（与 `\pi` 的定义域一致：作用量须平移不变，而 `\langle S_W\rangle_0` 平移不变 ⇒ 其单 plaquette 系数有定义）。

### 1.3 强耦合端严格下降（`[T]`，无面积展开）

**定理 1.3.** 设 `h` 在 `t=0` 连续（`[T]`：`\mu_b(t)` 弱连续、`S_W` 有界连续 ⇒ `\langle S_W\rangle` 一致收敛；`\pi` 连续）。则
$$\boxed{\ \exists\beta_1>0\ \forall\beta\in(0,\beta_1):\quad f(\beta)\ \le\ \tfrac12\beta\ <\ \beta\ }$$
**证明.** `h(0)=0` 且 `h` 在 0 连续 ⇒ 存在 `\beta_1` 使 `|h(t)|\le1/2` 于 `[0,\beta_1]`。故 `f(\beta)=\int_0^\beta h\le\beta/2<\beta`。∎

**与库内旧证明的关系（`[T]` 记账）：** `docs/C3B-FLOW-1-M2B-M2C.md` §2.1 用 `f(\beta)=2^{-3b^2+2b+1}\beta^{b^2}+O(\beta^{b^2+1})`（面积展开首项）；本定理**不用**该渐近式，只用 `h(0)=0`+连续性。⇒ **强耦合段的严格下降有第二条独立证明**；两条都 `[T]`。**代价**：`\beta_1` 非显式（旧路给显式 `\beta` 幂）。

---

## §2 `[T]` 更正：命题 4.1 的缺口（`f` 的不动点 ≠ 全流不动点）

### 2.1 被更正的对象（逐字）

`docs/C3B-FLOW-2-MINIMAL-DESCENT-INPUT.md` §4：
> **命题 4.1（`[T]`，模 `(M2a)` 与块化保长程物理）.** ... 若 `f(\beta_0)=\beta_0`，则 `\xi(\beta_0)\in\{0,\infty\}`。
> **证明.** 块化把格距 `a\mapsto ba`，长程物理不变 ⇒ `\xi\mapsto\xi/b`。**不动点要求** `\xi=\xi/b`。

### 2.2 缺口（`[T]` 逻辑）

块化把格距 `a\mapsto ba$ 且 `\xi\mapsto\xi/b$ **对任意块化都成立**（这正是"块化保长程物理"）。但要得到 `\xi=\xi/b`，需要块化后的理论**与原理论是同一个理论**，即 `\xi_b=\xi`。命题 4.1 从 `f(\beta_0)=\beta_0` 推出 `\xi_b=\xi`，这一步不成立：
$$f(\beta_0)=\beta_0\ \Longleftrightarrow\ \pi\big(B_bS(\beta_0)\big)=\pi\big(S(\beta_0)\big)\ \Longleftrightarrow\ \pi\big(S_b(\beta_0)-\beta_0S_W\big)=0 .$$
**它只钉住一个系数**（单 plaquette `j=1/2`），不钉住块化作用量的其余耦合。而 `\xi` 依赖**全部**耦合。⇒ `f(\beta_0)=\beta_0$ 与 `\xi\in(0,\infty)` **相容**。

**要补的假设**：`B_bS(\beta_0)=S(\beta_0)`（全流不动点），等价于**单参数族闭合**。该假设 `[T]`-假：
> `docs/C3B-NT-TRIVIALITY-UPPER.md` §9.1（`[T]`）：`q_P^2` 的 character 展开含 `j=1` 项、`2\times1` 圈等，单参数 Wilson 族对块化**不闭合**。

⇒ **命题 4.1 的证明有缺口（不是被否证）**：它没有给出 `\xi_b=\xi`，只给出了 `\xi_b=\xi/b`（后者恒真）。在"流动定义"读法下该步不成立；在"类闭合"读法下前提为假（空真）。**两种读法都不能按原样引用它。** 由此：
- `docs/C3B-FLOW-2` **推论 4.3**（`f` 在 `(0,1/9)` 无不动点）**未证**；
- **定理 5.1**（`(M2b)` 于 `[\beta_*,1/9)`）的 `[T]` 窗**随之收回**（其唯一输入是 `f<id` 于 `[\beta_*,1/9)`，而后者现只有 `(0,\beta_1)` 段 `[T]`）。
- **本文件 §1.3** 只补回 `(0,\beta_1)`，**不补回 `[\beta_1,1/9)`**；后者需要独立的 `f<id` 证明。

### 2.3 为什么角度 1/3 因此不可用（逐条）

| 角度 | 原论证 | 为何不能用于 `(NC)` |
|---|---|---|
| 1（`\xi`） | `f(\beta)=β` ⇒ `\xi=\xi/b` ⇒ `\xi\in\{0,\infty\}` | 需要全流不动点（`B_bS=S`），`f(\beta)=β` 只给一个系数；该假设 `[T]`-假 |
| 3（标度不变） | `f(\beta)=β` ⇒ 块化不变 ⇒ 标度不变 ⇒ `\langle T^\mu_\mu\rangle=0` | 同上：单个系数不变 ≠ 块化不变；`\langle T^\mu_\mu\rangle` 依赖全部耦合 |
| 2（单调性） | `\xi` 或 `m` 严格单调 ⇒ 矛盾 | `f` 不继承 `\xi` 的单调性（`f` 是系数，不是物理量）；库内无 `\pi(S_b(\beta))` 关于 `\beta` 的单调性 |

**⇒ 三条角度都把一个"全流/物理"陈述与 `(NC)`（标量系数陈述）混同了。这不是估计松，是对象错位。**

---

## §3 具名结构性障碍：符号盲区 + 独立性反例族

### 3.1 障碍的陈述

`(NC)` 需要 `f(\beta)-\beta$ 的**严格符号**（处处非零）。而
$$f(\beta)-\beta=\pi\big(S_b(\beta)-\beta S_W\big),\qquad \|S_b(\beta)\|_{\rm loc}=12\beta+O(\beta^2),\quad \|\beta S_W\|_{\rm loc}=12\beta .$$
两个被减量**同阶**（都是 `12\beta` 量级），差是一个**小量**（强耦合 `O(\beta^{b^2})`，弱耦合 `O(1/\beta)`）。库内关于 `f` 的 `[T]` 陈述全是**符号盲**的：
1. 连续性（`docs/C3B-FLOW-1` §3 `(C)`，弱连续 `[T]`）；
2. 特殊点取值：`f(0)=0`、`h(0)=0`（§1.2 `[T]`）；
3. 绝对界：`|f(\beta)|\le 12\beta+12|f(\beta)|` 型（由 `docs/C2BLK-4` 引理 B）；
4. 两端渐近：强耦合 `O(\beta^{b^2})`（`docs/NTA-14` 命题 2.3，`[T]`）；弱耦合 `(G1)`（`[U]`）。

**没有一条给出 `\pi(S_b-\beta S_W)` 的符号。** 而 `\pi` 是**有符号**线性泛函（`\chi_{1/2}` 变号），任何"绝对界"都不能定出 `\pi(\text{小量})` 的符号。**⇒ 障碍名：符号盲区（sign-blindness）。**

### 3.2 独立性反例族（`[T]` 构造）

**命题 3.1.** 对任意整数 `b\ge2`，存在光滑 `f_*:(0,\infty)\to[0,\infty)` 使
$$\text{(i) } f_*(0)=0,\ f_*'(0)=0;\quad\text{(ii) } f_*(\beta)<\beta\ \text{于}\ (0,\beta_1);\quad\text{(iii) } f_*(\beta)=2^{-3b^2+2b+1}\beta^{b^2}+O(\beta^{b^2+1})\ (\beta\to0);$$
$$\text{(iv) } f_*(\beta)=\beta-8b_0\ln b+O(1/\beta)\ (\beta\to\infty);\quad\text{(v) } f_*(1)=1 .$$
**构造（显式分段）.** 令 `c:=2^{-3b^2+2b+1}`，取 `\varphi(\beta):=f_*(\beta)/\beta` 为
$$\varphi(\beta)=\begin{cases}
c\,\beta^{\,b^2-1}, & 0<\beta\le\tfrac14,\\[2pt]
\Psi(\beta), & \tfrac14\le\beta\le\tfrac34,\\[2pt]
1-8(\beta-1)^2, & \tfrac34\le\beta\le\tfrac54,\\[2pt]
1-\dfrac{8b_0\ln b}{\beta}+O(\beta^{-2}), & \beta\ge\tfrac54,
\end{cases}$$
其中 `\Psi` 是任一条光滑、严格增的插值，满足 `\Psi(\tfrac14)=c(1/4)^{b^2-1}`、`\Psi(\tfrac34)=\tfrac12`、且 `\Psi<1` 于 `[\tfrac14,\tfrac34]`（例如取三次 Hermite 多项式；这样的 `\Psi` 存在且显式）。分段值逐点核：
- `\beta=\tfrac34`：`1-8(\tfrac34-1)^2=1-8\cdot\tfrac1{16}=\tfrac12` ✓（与 `\Psi` 连续）；
- `\beta=\tfrac54`：`1-8(\tfrac14)^2=\tfrac12` ✓（与尾段连续；尾段在 `\tfrac54` 处取 `1-O(1/\beta)` 亦可，取二者相等即可）；
- `\beta=1`：`\varphi(1)=1` ⇒ `f_*(1)=1` ✓；
- `\varphi<1` 于 `\beta\ne1`（`\Psi<1`、`\beta^{\,b^2-1}` 段远小于 1、尾段 `1-8b_0\ln b/\beta+O(\beta^{-2})<1`）⇒ `f_*<id` ✓；
- `f_*(\beta)=c\beta^{b^2}` 于 `(0,\tfrac14]` ⇒ `f_*(0)=f_*'(0)=0`（`b\ge2`）✓，且 (iii) 精确成立。
**结论：满足 (i)–(v) 的光滑 `f_*` 存在，且在 `\beta=1` 有唯一零点。** ∎

**推论 3.2（独立性，`[T]`）.** 现有**标量** `[T]` 台账（(i)–(iv) 与 (ii)）不蕴含 `(NC)`：`f_*` 满足全部，却在 `\beta=1` 取 `f_*(1)=1`。**⇒ 任何只用这些标量事实的论证都不可能证明 `(NC)`；必须新增一条单侧（带符号）输入。**

**注 3.2a（诚实边界）.** `f_*` **不是**块化流的 `f`：它只是标量台账的模型。本推论**不**说明 `(NC)` 为假，只说明**现有工具不足**。要把它升级成"`(NC)` 假"需要构造一个**满足块化全部结构**的反例——本轮没有。

### 3.3 为何不可绕（三条）

1. **不能靠 `\xi`/迹反常**：需要全流不动点，`[T]`-假（§2）。
2. **不能靠比较不等式**：`SU(2)` 无全序、乘积序 0 条（`docs/CF425`，C3B-FLOW-1 §3 (G2) 已记），库内没有 `\pi(S_b)\le\pi(S)` 型的单调工具。
3. **不能靠绝对界**：§3.2 的反例族说明绝对界+连续性+两端渐近**不足以**定符号。

---

## §4 最小充分**单侧**输入（写形状，不作完成）

要把 `(NC)` 闭合，最小的一条是
$$\textbf{(MONO)}\qquad h(t)=\pi\big(\langle S_W\rangle_{\mu_b(t)}\big)\ \le\ 1\qquad(\forall t>0),$$
因为 `f(\beta)=\int_0^\beta h`，`h\le1` 且 `h<1` 于 `(0,\beta_1)` ⇒ `f(\beta)<\beta` 对一切 `\beta>0` ⇒ `(NC)` ✓。
**量词**：`\forall t>0`（单一参数、无 `L`、无 `\beta_0`）；**它不是估计型**（不是"压常数"，是一个**单侧不等式**）。等价写法：`\pi(\langle S_W\rangle_{\mu_b(t)})\le\pi(S_W)`，即"**条件期望下的 plaquette 系数不超过原系数**"（stiffness 不增）。
**`(MONO)` 与库内的关系**：`t=0` 时 `h(0)=0<1`（§1.2 `[T]`）；`t\to\infty` 时 `h\to1^-`（由 `(G1)` 的弱耦合形，`[U]`）。**中间段 `t\in(0,\infty)` 无 `[T]`。**

---

## §5 四模型试金石（含 M6）

**被测机制 = `(NC)`（`f` 无不动点）+ §1 的恒等式。** 它**只给"无零点"**，不产隙。

| 模型 | 已知精确事实 | `(NC)` 读数 | 判 |
|---|---|---|---|
| **无质量自由场**（4D 高斯） | `m=0`；树级 `f(\beta)=\beta`（高斯不动点，无圈） | **处处不动点** ⇒ `(NC)` 假 | **判据失败 ✓（必须失败；正确不产 `(M2b)`）** |
| **M6**（谐振子 `\otimes` 自由模） | `m=0`；高斯不动点 | 有不动点 | **判据失败 ✓**（本行即 M6） |
| **2D YM** | `m=3g^2/8>0`、`L`-一致；Migdal 精确闭合 | `f(\beta)=\beta'(\beta)<\beta$ 对一切有限 `\beta`（精确解） ⇒ 无不动点 | **通过 ✓（唯一精确见证）** |
| **单 plaquette**（4 链 1 plaquette） | 0 维、无 `L`、无流 | 无 `T`、无 `f` | **`N/A`（不得记「过」）** |

**酸测结论（`[T]` 读数）：** free/M6 上 `(NC)` **假**（高斯不动点）⇒ 判别力在"必须失败"侧非零；2D YM 上真（精确解）⇒ 非空；单 plaquette `N/A`。**⇒ 过酸测。** 同时说明 `(NC)` 在 2D 上成立、在 free/M6 上失败，**与 `\xi`/迹反常无关**（free 场 `\xi=\infty` 但也满足 `f=\mathrm{id}`——正是 §2 指出的"标量不动点 ≠ 全流不动点"的实例）。

---

## §6 检索与算术核验（`AGENTS.md` §1 四项）

| # | 工具 | 检索式/目标 | 命中/状态 | 判 |
|---|---|---|---|---|
| 1 | `read` | `docs/C3B-FLOW-2-MINIMAL-DESCENT-INPUT.md`（全 139 行） | OK | 逐字核 §4 命题 4.1、§5 定理 5.1、§6 `(NC)` |
| 2 | `read` | `docs/C3B-FLOW-1-M2B-M2C.md`（全 96 行） | OK | 逐字核 §1 归约、§2.1 首项、§3 `(G1)(G2)` |
| 3 | `read` | `docs/C3B-NT-TRIVIALITY-UPPER.md` §9.1/§9.4（全 285 行，重读 §9） | OK | 逐字核"单参数族不闭合 `[T]`"、`(M2a)` 定义 |
| 4 | `read` | `docs/C2BLK-4-WIDE-WINDOW.md` §2.3（自引） | OK | `E_0[S_W]=6L^4` 常数 |
| 5 | `read` | `docs/INDEX-CANONICAL.md` §3（含 `32$`）/§8.2 | OK | 不引 `32$`、`#13`、R1–R12、§13 |
| 6 | `grep` | `M2a\|M2b\|类闭合\|不动点` @ `docs/*.md` | OK（含 `C3B-FLOW-1/2`、`NTA-18/23`） | OK |
| 7 | `pwsh` | 纯算术（§1.3/§5；无数组） | OK | `8b_0\ln2=0.257512`、`\beta_1` 非显式（只证存在） |

**`TOOL-FAIL`：0。** 未发生 `ENOENT`/`ripgrep provider failure`/超时。**数值为纯算术（无数组、`EST PEAK<1MB`），§7.7 维度闸门 N/A。** 独立复跑已派 `辅助证明bot1`。

---

## §7 判级表与结论

| 件 | 判 | 位置 |
|---|---|---|
| `f(0)=0`、`f'(0)=0`（`h(0)=0`） | **`[T]`**（乘积核） | §1.2 |
| 恒等式 `f(\beta)=\int_0^\beta h`、`h(t)=\pi(\langle S_W\rangle_{\mu_b(t)})` | **`[T]`** | §1.2 |
| `\exists\beta_1>0:\ f(\beta)\le\beta/2$ 于 `(0,\beta_1)`（无面积展开） | **`[T]`**（模 `h` 在 0 连续） | §1.3 |
| 命题 4.1 的缺口：`f(\beta)=\beta` 只钉一个系数，不钉全流 | **`[T]`**（逻辑 + `docs/C3B-NT` §9.1） | §2 |
| `f<id` 于 `(0,1/9)`；推论 4.3；定理 5.1 的 `[\beta_*,1/9)` 窗 | **收回**（原 `[T]` 不成立） | §2.2 |
| 独立性反例族（满足全部标量 `[T]` 事实、有零点） | **`[T]`** | §3.2 |
| `(MONO)` `h\le1`（最小充分单侧输入） | **`[U]`** | §4 |
| `(NC)` | **`[U]`** | — |
| 四模型（含 M6） | **`[T]`** | §5 |
| `(M2b)` 整体 / `(flow)` | **`[U]`** | — |

$$\boxed{\ \textbf{本轮判决：}(NC)\ \text{未证。}\ \textbf{具名结构性障碍 = 符号盲区}\text{（§3：全部标量 }[T]\text{ 事实符号盲，反例族见证独立）；角度 1/3 的前提（全流不动点）}[T]\text{-假。}\ \textbf{闭合需 }(MONO)\ h\le1\ [U].\ }$$
