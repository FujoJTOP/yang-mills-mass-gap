# C2ATTACK-15 · 大 `β` 端的“实现性”：松弛极值构型的精确形式、2D 面模型的精确解、4D 纤维的 Bianchi 障碍

> goal `goal-77d839a8`（C 链 · C-2 · `(C_deriv)` 的大 `β` 端）· 第 1 轮 · 2026-11-30
> 状态: **`[T]`**（§2 链模型的精确极小与极值构型；§3 面模型下界与 `b=2,3` 的达到性数值；§4 立方体/Bianchi 障碍与 `S_∞>Φ_b`；§5 台账级更正）· **`[U]`**（§4.2 精确 `S_∞`；§5 `π(S_∞)` 与松弛值的比较；§6 `β_0`；C-2）
> 前置: `docs/C2ATTACK-13.md` §1/§3（`(G)`、`π`、`φ_b` 闭式）、`docs/C2BLK-1.md` §1.1（乘积块化）、`docs/NTA-14-M2C-STRONG-COUPLING-NOGO.md` §1.1/§2.1（`V_x=U_x⋯U_{x+b-1}`、`b×b` 平铺）、`docs/C2BLK-5.md` §3（`π` 非保序）、`docs/C2ATTACK-14.md` §7.4（位置文件处置先例）
> 若本文件更正某结论：**更正** `docs/C2ATTACK-13.md` §3.2 的两处证明步骤（“`b²` 张细 plaquette 之积 `=V_P`”的朴素矩阵积读法；`1-\cos` 在 `[0,\pi]` 上“凸”的断语），结论 `min≥Φ_b` **不变**；台账 `docs/INDEX-CANONICAL.md` §3 `38$`。
> 数值: `research/c2attack/c2attack15_face.py`（`mem_guard` `peak=84MB/2048MB`、`verdict=OK`、`98s`）、`c2attack15b_interior.py`（`peak=75MB`、`verdict=OK`、`14s`）、`c2attack15c_corner.py`（`peak=75MB`、`verdict=OK`、`31s`）；`EST PEAK` 与时间守卫已打印；`TOOL-FAIL: 0`。
> **不宣称**：本文件**不交** `C-2=[T]`，不交 `(G)`，不给大 `β` 端的无条件结论；C-2 仍 `[U]`。

---

## §0 三句

1. **松弛极值构型的逐字形式被更正了。** 它**不是**“块面内 `b²` 张细 plaquette 全等于 `V_P^{1/b²}`”。正确的极值构型是**规范输运后的均匀构型**：每张细 plaquette 等于 `U_P` 的共轭 `γ_{ij}U_Pγ_{ij}^{-1}`（`γ_{ij}` = 从基准点到该 plaquette 角点的面内输运；`U_P` = `V_P` 的主 `b²`-次根，类角 `θ_P/b²`），且这些共轭在面全纯中乘出 `V_P`。朴素“全等于 `U_P`”的构型一般**不存在**（数值残差 `O(0.4)`–`O(1)`），但它并不是下界取等所必需的。
2. **2D 面模型可以精确求解（数值 `b=2,3`，解析下界 `[T]`）。** 给定四条粗链、只固定每条边的细链乘积，对**任意**边界细链，面内极小值恒为
   $$\Phi_{b,P}:=\min_{\text{面内}}\sum_{i,j=1}^{b}\bigl(1-\cos\varepsilon_{ij}\bigr)=b^2\bigl(1-\cos(\theta_P/b^2)\bigr)=\varphi_b(\theta_P).$$
   数值（`b=2`，8 个随机边界样本；`b=3`，5 个样本）逐位达到 `φ_b`（gap `≤3×10^{-10}`）。**⇒ 边界细链不是障碍；“实现性”的障碍只在 4D 的立方体约束。**
3. **4D 纤维的强实现性为假（`[T]`）。** 每个粗格点立方体的 6 个面中，3 个“下”面恰是三张面极值构型的**角 plaquette**，3 个“上”面是块内 plaquette。立方体恒等式强制
   $$Q_1Q_2Q_3=(\Pi_1\Pi_2\Pi_3)^{-1}.$$
   **若极小元在每张面上都取到 `\varphi_b`（这是 `S_\infty=\Phi_b` 的必要条件）**，则块内三张 plaquette 的作用量至少 `3(1-\cos(\alpha_c/3))`，`\alpha_c=\theta(\Pi_1\Pi_2\Pi_3)`，故
   $$\boxed{\ S_\infty(V)\ \ge\ \Phi_b(V)\ +\ \sum_{\text{粗格点立方体 }c}3\bigl(1-\cos(\alpha_c/3)\bigr)\ \ge\ \Phi_b(V).}$$
   并且存在**显式粗构形**（某 `x` 处 `P_{12}(x)=P_{13}(x)=1`、`P_{23}(x)=VW^{-1}\ne1`，`V\ne W`）使 `S_\infty(V)>\Phi_b(V)` 严格（推论 4.2）。**⇒“均匀铺开”在 4D 纤维里逐点不可实现；`S_\infty\ne\Phi_b`。** 精确 `S_\infty` 无闭式（§4.2）。

---

## §1 设定、逐字定义与四个锚点

### 1.1 乘积块化与纤维（承 `NTA-14` §1.1、`C2BLK-1` §1.1）

细格 `Λ=L^4`，细链 `U_e∈SU(2)`，`q_P=½tr U_P`、`S_W=\sum_P(1-q_P)`。乘积块化核
$$K_b(V,U)=\prod_{x,\mu}\delta\Bigl(V_{x,\mu},\ \prod_{j=0}^{b-1}U_{x+je_\mu,\mu}\Bigr),\qquad x\in b\mathbb Z^4,$$
`δ` 为归一 Haar `δ`（`∫δ(V-\prod u)du=1`）。粗构形空间 `\mathcal V`，纤维
$$\mathcal F(V):=\{U:\ B_bU=V\}.$$
块化作用量 `S_b(V;\beta)=-\ln\int K_b(V,U)e^{-\beta S_W(U)}dU`，`f(\beta)=\pi(S_b)`，
$$f'(\beta)=\pi\bigl(F_\beta\bigr),\qquad F_\beta(V):=E_{\mu_\beta}[S_W\,|\,B_b=V]\ \ge0,$$
`π(F)=-2\int F(V)\chi_{1/2}(V_{P_0})dV=-\frac8\pi\int_0^\pi F\circ\theta\,\cos\theta\sin^2\theta\,d\theta`。约束极小
$$S_\infty(V):=\min\{S_W(U):\ U\in\mathcal F(V)\}.$$
**大 `β` 端**：`F_\beta(V)\to S_\infty(V)` 逐点（`C2ATTACK-13` §3.1，Laplace 集中）。**松弛函数**
$$\Phi_b(V):=\sum_{P}b^2\bigl(1-\cos(\theta_P/b^2)\bigr)=\sum_P\varphi_b(\theta_P),\qquad \pi(\Phi_b)=\frac{16}{\pi}\frac{\sin(\pi/b^2)}{(1-b^{-4})(9-b^{-4})},$$
`b=2,3,4`：`0.4298013556 / 0.1962322873 / 0.1108795993`（闭式=求积到 `10^{-16}`，本文件 §7 复算）。**这是松弛值，不是 `π(S_\infty)`。**

### 1.2 粗格点立方体与角 plaquette（逐字几何）

粗格点 `x`、方向三元组 `\{\mu\nu\rho\}`。以 `x` 为下角的立方体的 6 个面：
- **下面 3 张**：`\Pi_{\mu\nu}(x)`、`\Pi_{\mu\rho}(x)`、`\Pi_{\nu\rho}(x)` —— 各自是相应粗 plaquette 的**角 plaquette**（面内 `b×b` 平铺的 `(1,1)` 位置；它落在 3 个面各自的“角 square”里，且是该 square 的第一张）；
- **上面 3 张**：`\Pi_{\mu\nu}(x+e_\rho)`、`\Pi_{\mu\rho}(x+e_\nu)`、`\Pi_{\nu\rho}(x+e_\mu)` —— 横坐标偏置 `1`，**不属于任何粗 plaquette 的角 square**（它们是块内 plaquette）。

立方体恒等式（对任意细构形成立）：
$$\Pi_{\mu\nu}(x)\,\Pi_{\mu\rho}(x)\,\Pi_{\nu\rho}(x)\,\Pi_{\mu\nu}(x+e_\rho)\,\Pi_{\mu\rho}(x+e_\nu)\,\Pi_{\nu\rho}(x+e_\mu)=1$$
（顺序/取向按立方体的边界；类角与顺序无关，见 §4.1）。

### 1.3 四个锚点（全部对上）

| 锚 | 值 | 依据 |
|---|---|---|
| `β=0` | `f'(0)=π(F_0)=0` | `C2ATTACK-13` §2.1（词闭合，`[T]`） |
| `b=1` | `f'=π(S_W)=1`（等号） | `C2ATTACK-13` §2.2 |
| 自由场 | `f'\equiv1`（边界） | `C2ATTACK-13` §2.4（模型） |
| 2D/Wilson-闭合 | `f'` 两端 `0,1/b^2`，中间上冲但 `<1` | `C2ATTACK-13` §2.3（模型） |
| `β≤0.0424410` | `f'\lesssim2.4\times10^{-6}`（`b=2`） | `NTA-14` §2.3 首项（`[T]` 模尾项） |
| 大 `β`（M6） | `f'(\infty)=π(\varphi_b)` | `C2ATTACK-13` §3.4（模型） |

本文件只处理**大 `β` 端**：`π(S_\infty)` 是否 `≤1`。

---

## §2 链模型：精确极小与极值构型（`[T]`）

### 2.1 命题（链模型）

**命题 2.1（`[T]`）.** 设 `V∈SU(2)`，类角 `θ∈[0,\pi]`。对 `n≥1` 与 `U_1,\dots,U_n∈SU(2)`，`U_1\cdots U_n=V`，记 `\varepsilon_i=\theta(U_i)`。则
$$\sum_{i=1}^n\bigl(1-\cos\varepsilon_i\bigr)\ \ge\ n\bigl(1-\cos(\theta/n)\bigr),$$
等号当且仅当 `\varepsilon_1=\cdots=\varepsilon_n=\theta/n` 且各 `U_i` 落在同一条过单位元的测地线上（即 `U_1=\cdots=U_n=U_P`，`U_P^n=V` 且 `\theta(U_P)=\theta/n`）。

**证明.**
1. `\theta(AB)\le\theta(A)+\theta(B)`：`SU(2)\cong S^3` 上 `\theta(U)=d(I,U)`（`\frac12\mathrm{tr}\,U=\cos\theta`），三角不等式 + 左不变性。
2. 故 `\theta\le\sum\varepsilon_i`。令 `S=\sum\varepsilon_i`，则 `S\ge\theta`。
3. **平滑引理**：对 `\varepsilon,\varepsilon'\in[0,\pi]`、`T=\varepsilon+\varepsilon'\le\pi`，
   $$\bigl(1-\cos\varepsilon\bigr)+\bigl(1-\cos\varepsilon'\bigr)=2-2\cos(T/2)\cos(\varepsilon-T/2)\ \ge\ 2\bigl(1-\cos(T/2)\bigr),$$
   等号 `\iff\varepsilon=\varepsilon'=T/2`。（`\cos(T/2)\ge0`、`\cos(\varepsilon-T/2)\le1`。）
4. 对 `\varepsilon_i` 反复用 3（和 `S\le\pi` 时任意一对之和 `\le\pi`）得 `\sum(1-\cos\varepsilon_i)\ge n(1-\cos(S/n))\ge n(1-\cos(\theta/n))`（末步用 `1-\cos` 在 `[0,\pi]` 上递增、`S/n\ge\theta/n`）。
5. 等号条件：`S=\theta` 且所有 `\varepsilon_i` 相等；三角不等式等号要求各 `U_i` 在同一条测地线上且同向，即全相等。∎

**注 2.2（极值构型的逐字形式）.** 等号构型是：**所有 `n` 个元素等于同一个 `U_P`**，`U_P` = `V` 的主 `n`-次根（类角 `θ(V)/n`）。此处 `n=b²` 给松弛函数 `φ_b(θ)=b²(1-\cos(θ/b²))`。**但这是在“朴素乘积约束 `U_1⋯U_n=V`”下的陈述**；4D 面 / 纤维的真实约束是**面全纯**，见 §3。

---

## §3 2D 面模型：下界（`[T]`）与达到性（数值 `[T]` 模显式方程）

### 3.1 面全纯（tiling）是“共轭乘积”，不是朴素乘积

`b×b` 面由 `b²` 张细 plaquette 铺成（`b×b` 卷积，`NTA-14` §2.1）。**朴素矩阵积 `\Pi_{11}\Pi_{12}\cdots` 不等于 `V_P`**：各 plaquette 基点在各自角点，需先用面内细链把它们输运到同一基点。精确陈述：

**引理 3.1（`[T]`；面全纯）.** 存在面内细链的乘积 `\gamma_{ij}`（从基准点到 `(i,j)` 角点的路径）使
$$V_P=\prod_{i,j}\bigl(\gamma_{ij}\Pi_{ij}\gamma_{ij}^{-1}\bigr)\qquad(\text{按平铺顺序}).$$
特别地 `\theta_P=\theta(V_P)\le\sum_{i,j}\theta(\Pi_{ij})`（共轭不改变类角 + 三角不等式）。

**数值核对（§7 脚本）.** `b=2`、随机粗链：面极值构型给出四张 plaquette 的类角**全部等于** `θ_P/4`（`\sum\varepsilon=\theta_P`），但朴素积的类角 `\neθ_P`（例：`θ_P=2.4043`，朴素积类角 `1.7750`）。⇒ §3.2 的更正必要。

### 3.2 面模型下界（更正 `C2ATTACK-13` §3.2 的证明步骤）

**命题 3.2（`[T]`；面下界）.** 固定粗 plaquette `P`（粗链 `V_1,\dots,V_4`），面内细链只受四条边的乘积约束。则面内作用量
$$\sum_{i,j}\bigl(1-\cos\varepsilon_{ij}\bigr)\ \ge\ \varphi_b(\theta_P)=b^2\bigl(1-\cos(\theta_P/b^2)\bigr).$$

**证明.** 引理 3.1 + 命题 2.1（取 `n=b²`、`V=V_P`、`U_i=\gamma_{ij}\Pi_{ij}\gamma_{ij}^{-1}`，注意 `\sum(1-\cos\varepsilon_{ij})` 对共轭不变）。∎

> **台账更正（`38$`）.** `C2ATTACK-13` §3.2 原文两处需要改：
> (i) “块面内 `b²` 张细 plaquette 之积 `=V_P`”——作为**朴素矩阵积**为假；正确是引理 3.1 的**共轭乘积**。下界结论不变（共轭不改变类角）。
> (ii) “`1-\cos` 在 `[0,\pi]` 上凸 ⇒ Jensen”——`1-\cos` 在 `[0,\pi/2]` 凸、在 `[\pi/2,\pi]` 凹，不能直接用 Jensen；正确工具是命题 2.1 的**成对平滑不等式**。结论不变。

### 3.3 面模型的达到性（数值）

**事实 3.3（数值 `[T]` 模显式方程；`b=2,3`）.** 对**任意**随机边界细链（四条边乘积取随机 `SU(2)` 值），面内自由链的极小值等于 `\varphi_b(\theta_P)`：
- `b=2`：8 个随机样本，`interior_min-\varphi_b` 最大 `+2.7\times10^{-11}`；
- `b=3`：5 个随机样本，最大 `+2.7\times10^{-10}`。

**读法.** 面内极值构型**不要求边界细链特殊**：给定任何边界，面内都能调到 `φ_b`。⇒ “边界链共享”**不是** 4D 障碍；障碍只在块内（立方体）约束。

**限定（必须写死）.** `b≥4` 与一般 `b` 的解析达到性**未证**，登记为显式方程可解性问题 `(F-solv)`：给定边界链，求面内链使所有 `\gamma_{ij}\Pi_{ij}\gamma_{ij}^{-1}` 共线（同一测地线）。`b=2,3` 的数值强支持，但**不标 `[T]`**；本文其余结论（§4 障碍、§5 比较）不依赖 `(F-solv)`。

### 3.4 反例：指定角 plaquette 的轴向不是自由的

**事实 3.4（数值）.** 若额外指定角 plaquette `\Pi_{11}=U_0`（`\theta(U_0)=\theta_P/b²`，但**轴向随机**、与粗链无关），面内极小值**严格大于** `φ_b`：
`b=2`、6 个样本，gap `+0.053` 到 `+0.366`（全部 `>10^{-6}`）。

**读法.** 面极值构型的角 plaquette 轴向由粗链决定，不能任意指定。⇒ 4D 立方体约束不能靠“自由选角 plaquette 轴向”来满足；这直接导致 §4 的障碍。**这条也说明 `(F-solv)` 的等号构型是受约束的，不是“任意对齐”。**

---

## §4 4D 纤维：Bianchi 障碍（`[T]`）与精确 `S_\infty`（`[U]`）

### 4.1 立方体缺陷

**定理 4.1（`[T]`；立方体缺陷下界）.** 设 `U∈\mathcal F(V)`。对每个粗格点立方体 `c=(x;\mu\nu\rho)`，记三张下面 `\Pi_1,\Pi_2,\Pi_3`（角 plaquette）、三张上面 `Q_1,Q_2,Q_3`（块内 plaquette）。则
$$Q_1Q_2Q_3=W_c^{-1},\qquad W_c:=\Pi_1\Pi_2\Pi_3\ \ (\text{按立方体边界顺序}),$$
且
$$\sum_{i=1}^3\bigl(1-\cos\theta(Q_i)\bigr)\ \ge\ 3\bigl(1-\cos(\alpha_c/3)\bigr),\qquad \alpha_c:=\theta(W_c).$$

**证明.** 立方体恒等式（每条棱出现两次、取向相消）给 `Q_1Q_2Q_3=(\Pi_1\Pi_2\Pi_3)^{-1}`。对 `Q_1,Q_2,Q_3` 用命题 2.1（`n=3`、`V=W_c^{-1}`、`\theta(V)=\theta(W_c)=\alpha_c`）。∎

**推论 4.2（`[T]`；`S_\infty>\Phi_b` 的显式见证与逐立方体下界）.**

(a) 恒有 `S_\infty(V)\ge\Phi_b(V)`。

(b) **显式见证**：取粗构形使某粗格点 `x` 处
$$V_{x,2}=V,\quad V_{x,3}=W,\quad V_{x+e_2,1}=V^{-1},\quad V_{x+e_3,1}=W^{-1},\qquad\text{其余粗链}=1,$$
`V\ne W` 为任意非平凡元。则 `P_{12}(x)=P_{13}(x)=1`、`P_{23}(x)=VW^{-1}\ne1`，且无论面极值构型如何选，该角立方体的三张下面为 `1,1,U`（`U` = `P_{23}` 的面主根的共轭，`\theta(U)=\theta(P_{23})/b^2>0`），故 `W_c=U\ne1`，从而
$$S_\infty(V)\ >\ \Phi_b(V).$$

(c) 若 `S_\infty` 的极小元在**每张面**上都取到 `\varphi_b`（`=S_\infty=\Phi_b` 的必要条件），则对**每个**粗格点立方体 `c`，
$$S_\infty(V)\ \ge\ \Phi_b(V)\ +\ 3\bigl(1-\cos(\alpha_c/3)\bigr),\qquad \alpha_c=\theta(W_c),$$
求和给 §0 的方框；特别的，单非平凡角 plaquette 的见证给 `\alpha_c=\theta(P_{23})/b²` 与
$S_\infty(V)\ \ge\ \Phi_b(V)+3\bigl(1-\cos(\theta(P_{23})/(3b^2))\bigr).$

**证明.** (a)：任取 `U\in\mathcal F(V)`，逐面用命题 3.2。(b)：`P_{12}(x)=1·1·V·V^{-1}=1`、`P_{13}(x)=1·1·(W^{-1})^{-1}·W^{-1}=1`、`P_{23}(x)=V·1·1·W^{-1}=VW^{-1}`；面 `V_P=1` 的极值构型所有 plaquette `=1`（类角 `0`），面 `V_P=VW^{-1}` 的极值构型所有 plaquette 类角 `=\theta(VW^{-1})/b²>0`，故角 plaquette `U\ne1`，立方体恒等式强制上面三张的总作用量 `\ge3(1-\cos(\theta(U)/3))>0`；若某面不取 `\varphi_b`，面作用量已 `>\Phi_b`。两种情形都给出 `S_\infty>\Phi_b`。(c)：同 (b) 的第二种情形，逐立方体用定理 4.1。∎

**注 4.3（缺陷的量级）.** 随机粗链、`b=2`、以主根近似算 `\alpha_c`：200 个样本，`\alpha_c` 均值 `0.2965`、中位 `0.2915`、最大 `0.7418`；`3(1-\cos(\alpha_c/3))` 均值 `0.0178`、中位 `0.0141`。**缺陷典型值小，但恒正。**（主根近似只作量级；真实 `\alpha_c` 依赖面极值构型的选取。）

### 4.2 精确 `S_\infty` 的结构（`[U]`）

**现状.** `S_\infty(V)=\Phi_b(V)+E(V)`，`E\ge0`，且 `E>0` 有**显式粗构形见证**（推论 4.2(b)）。`E` 是**全局**量：立方体缺陷的“上面”是块内 plaquette，它们又是相邻立方体的“下面”；缺陷逐层传播到块边界，与邻块的面极值构型耦合。**因此 `E` 没有已知闭式；`S_\infty` 的精确值未解。**

**可写下的显式 sandwich（逐字）：**
$$\Phi_b(V)\ \le\ S_\infty(V)\ \le\ \Phi_b(V)+\bigl(\text{一个显式块内构形的作用量}\bigr),$$
上界可取：把每个角立方体的缺陷 `W_c^{-1}` 平均分到三张上面（`3(1-\cos(\alpha_c/3))`），块内其余 plaquette 取 `1`；但这只保证**第一层**立方体恒等式，更深层不保证——上界需再补传播项，本文不展开。**⇒ “精确 `S_\infty`”登记为 `[U]`。**

### 4.3 与 `C2ATTACK-13` §3.4 的关系

`C2ATTACK-13` §3.4 把大 `β` 端的内容写成 `π(\min)\le1` 并把 `min` 记为 `\Phi_b`（松弛值），同时把“实现性”登记为 `[U]`。**本文件判定：实现性（`S_\infty=\Phi_b`）为假（`[T]`，推论 4.2）**；`C2ATTACK-13` §3.4 的 `f'(\infty)=0.4298` 是**模型读数（M6）**，对 4D 乘积块化**不成立**，只有在 `E` 的 `π`-投影为零时才成立。**等级不动（该节本来就写 `[U]`），但“实现性”从 `[U]` 升级为 `[T]` 假。**

---

## §5 `π(S_\infty)` 与松弛值的逐字比较（`[U]`）

### 5.1 为什么逐点障碍不能直接过 `π`

`π` 是**带符号**线性泛函（`C2BLK-5` §3.1、`C2ATTACK-13` §4）：`f\le g` 逐点 **不** 给 `π(f)\le\pi(g)`。本文件 §4 给的是逐点下界 `S_\infty\ge\Phi_b+E`，`E\ge0`；它**不能**推出 `π(S_\infty)\geπ(\Phi_b)` 或 `\le`。

**逐字：**
$$\pi(S_\infty)=\pi(\Phi_b)+\pi(E),\qquad \pi(E)=-\frac8\pi\int_0^\pi E(\theta)\cos\theta\sin^2\theta\,d\theta,$$
`E` 的 `θ`-投影未知；`π(E)` 的符号**未定**。

### 5.2 三种可能，逐条

1. **`π(E)=0`（如 `E` 与 `θ_{P_0}` 无关）** ⇒ `π(S_\infty)=0.4298<1`，大 `β` 端成立（加 §6 的量词）。**这是 `C2ATTACK-13` §3.4 假设的情形；本文件证明它不能由逐点 `S_\infty=\Phi_b` 得到，但并未排除 `π(E)=0` 的其它机制（如缺陷的 `θ`-投影恰好抵消）。**
2. **`π(E)<0`** ⇒ 更有利；`(G)` 大 `β` 端仍成立。
3. **`π(E)>0` 且大到 `π(S_\infty)>1`** ⇒ 大 `β` 端失败、`(C_deriv)` 假。**未排除，也未构造出。**

**判：`[U]`。“相等？更小？”两个问题目前都无答案；能写下的只有 `π(\Phi_b)=0.4298/0.1962/0.1109`（`b=2,3,4`）这个**下界候选**，以及 §4 的逐点严格不等式。**

### 5.3 一条可能的出路（登记，不证）

若能证明 `E` 的 `θ`-投影“在 `\sin^2\theta\cos\theta` 权重下为零或负”（例如 `E` 只依赖粗链的**轴向**、与 `θ_P` 的符号无关；或 `E` 在 `\theta_P\to\pi-\theta_P` 下不变），则 `π(E)\le0`，大 `β` 端成立。**这是一个具体的、可攻的有限维问题**（`E` 的定义在粗格点上局部），登记为下一手 `(E-θ)`。

**必须写死的量级警告.** 立方体缺陷 `\alpha_c\le(\theta_{\mu\nu}+\theta_{\mu\rho}+\theta_{\nu\rho})/b^2` 里的**另外两张**粗 plaquette 在 Haar 下是 `O(1)`，不是小量；故 `3(1-\cos(\alpha_c/3))` **不自动小**（`b=2`、`\theta_{P_0}\approx\pi` 时单立方体可到 `0.28` 量级，`\theta_{P_0}` 参与的角立方体有 `8` 个）。因此“`\pi(E)` 一定小”**不是**可省的一步；必须真正算 `(E-θ)`。

---

## §6 `β_0`：本文给不出（`[U]`），给出精确的“缺什么”

### 6.1 为什么给不出

要 `f'(\beta)\le1` 从大 `β` 极限 `π(S_\infty)\le1` 外推，需要**一致于 `V,L`** 的定量集中：
$$\sup_V\bigl|F_\beta(V)-S_\infty(V)\bigr|\ \le\ \eta(\beta),\qquad \eta(\beta)\to0.$$
现有唯一“逐点”上界来自 §4 的面下界与立方体下界（都是**下界**），没有 `F_\beta` 的**上界**；也没有 `L`-一致的 `η`。用 Gibbs 试探态可以给
$$F_\beta(V)\ \le\ S_W(U_0(V))+\Lambda\varepsilon+\frac{\ln(1/\mathrm{Vol}\,B_\varepsilon)}{\beta},$$
但右端含 `\ln(1/\mathrm{Vol}\,B_\varepsilon)=O(L^4)`，**不是 `L`-一致**；且 `π` 非保序，不能把它转成 `π(F_\beta)` 的上界（§5.1）。**⇒ 无 `β_0`。**

### 6.2 条件形（若 `(E-θ)` 成立）

若 `π(S_\infty)\le1-\delta`（`\delta>0`）且 §6.1 的 `η` 存在，则
$$|\pi(F_\beta)-\pi(S_\infty)|\ \le\ \tfrac{16}{3\pi}\,\eta(\beta)\quad\Longrightarrow\quad f'(\beta)\le1\ \text{当}\ \eta(\beta)\le\tfrac{3\pi}{16}\delta.$$
取 `\eta(\beta)=C_0/\beta`（若可证 `L`-一致）给 **`\beta_0=16C_0/(3\pi\delta)`**。以 `b=2`、`\pi(S_\infty)=0.4298`、`\delta=0.5702`：`\beta_0=2.978C_0`。**`C_0` 的 `L`-一致界是缺失的具名输入 `(U-η)`。**

### 6.3 量词（必须写死）

`(G)` 要求 `\forall\beta>0\,\forall b\,\forall L`。上述条件形即使成立，也只给 `\beta\ge\beta_0` 的**轨迹形**；`\forall L` 需 `C_0` 与 `L` 无关（局域性），本文未证。**不得把条件形写成无条件大 `β` 端。**

---

## §7 第 5 条：`f'` 在 `[0.0424,\infty)` 能否超过 1

**判：未排除（`[U]`）。** 逐条：
1. **不能靠单调性**：`C2ATTACK-13` §2.3 的 2D/Wilson-闭合模型 `f'` 在中间 `β` 上冲（`b=2`：`0.360>1/4`），故“sup 在 `β=\infty`”为假；4D 无单调性定理。
2. **不能靠逐点上界**：`C2ATTACK-13` §4 的反例 `π((1-\cos)^2)=2>1` 封死一切“`F_\beta\le cS_W+C`”型论证。
3. **能写的上界**：若 `(E-θ)` 成立（§5.3），则 `π(S_\infty)=π(\Phi_b)\le0.4298<1`，且 `f'(\beta)\le0.4298+\frac{16}{3\pi}\eta(\beta)`；只要 `\eta\le0.57` 就 `f'<1`。**`\eta` 的 `L`-一致界缺失。**
4. **反例搜索**：本文数值（M6、2D、自由场、面模型）**未找到** `f'>1` 的见证；但 `S_\infty` 的 4D 精确值未知 ⇒ **不能排除**。

---

## §8 更正台账与判级表

### 8.1 更正（`docs/INDEX-CANONICAL.md` §3 `38$`）

| 项 | 内容 |
|---|---|
| 更正对象 | `docs/C2ATTACK-13.md` §3.2：(i) “块面内 `b²` 张细 plaquette 之积 `=V_P`”的朴素矩阵积读法；(ii) “`1-\cos` 在 `[0,\pi]` 上凸 ⇒ Jensen” |
| 正确 | (i) 面全纯是**共轭乘积** `V_P=\prod(\gamma_{ij}\Pi_{ij}\gamma_{ij}^{-1})`（引理 3.1）；(ii) 正确工具是**成对平滑不等式**（命题 2.1 证明第 3 步） |
| 影响 | `min\ge\Phi_b` 的**结论不变**；§3.2 的“显式上界构造”与“极值构型=全等于 `U_P`”的读法**作废**（极值构型是规范输运后的均匀构型，§2.2/§3.1） |
| 不动 | `(G)` 的陈述、四锚点、`π(\varphi_b)` 闭式、C-2 判级、六环等级 |

### 8.2 判级表

| 件 | 判 | 位置 |
|---|---|---|
| 链模型精确极小 `\sum(1-\cos)\ge n(1-\cos(\theta/n))` 与等号构型 | **`[T]`** | §2 |
| 面下界 `\min\ge\varphi_b(\theta_P)`（经共轭乘积 + 平滑） | **`[T]`** | §3.2 |
| 面达到性：任意边界细链下 `\min=\varphi_b`（`b=2,3` 数值） | **`[T]` 模 `(F-solv)`；`b≥4` `[U]`** | §3.3 |
| 指定角 plaquette 轴向 → 面极小严格上升（`b=2` 数值） | **数值 `[T]`** | §3.4 |
| 立方体缺陷：`Q_1Q_2Q_3=W_c^{-1}`、`\sum(1-\cos)\ge3(1-\cos(\alpha_c/3))` | **`[T]`** | §4.1 |
| `S_\infty>\Phi_b`（generic `V`）；单非平凡角 plaquette 的显式见证 | **`[T]`** | 推论 4.2 |
| 精确 `S_\infty`（`E` 的闭式） | **`[U]`** | §4.2 |
| `π(S_\infty)` vs `π(\Phi_b)=0.4298` | **`[U]`** | §5 |
| `β_0`（无条件） | **`[U]`**（条件形见 §6.2） | §6 |
| `f'>1` 于 `[0.0424,\infty)` | **`[U]`（未排除）** | §7 |
| C-2 本体 | **`[U]`（未变）** | — |

---

## §9 检索与证据（`AGENTS.md` §1 四项）

| # | 工具 | 检索式 / 目标 | 命中 / 状态 | 判 |
|---|---|---|---|---|
| 1 | `read` | `docs/C2ATTACK-13.md`（268 行）、`docs/C2ATTACK-14.md`（396 行）、`docs/C2ATTACK-10.md`（123 行）、`docs/C2BLK-1.md` L35–84、`docs/NTA-14-M2C-STRONG-COUPLING-NOGO.md` L1–120 | 全文/节 | OK |
| 2 | `pwsh`/`Select-String` | `C2ATTACK*` 列目录；`B_b\|B_bU\|乘积.*块化.*定义` @ `docs/*.md` | 13 个 C2ATTACK 文件；块化定义 5 处 | OK |
| 3 | `pwsh` | `Get-Content tools/python_path.txt`、`Test-Path tools/mem_guard.ps1` | 解释器与 guard 均存在 | OK |
| 4 | `pwsh` | `mem_guard.ps1 -Script research/c2attack/c2attack15_face.py -MaxMB 2048 -TimeoutSec 280` | `peak=84MB`、`verdict=OK`、`98s`；`π(φ_b)` 闭式=求积 `≤1.4e-16`；面 `b=2` gap `≤3.3e-16`、`b=3` gap `≤2.7e-15`；立方体 `α` 均值 `0.2965` | OK |
| 5 | `pwsh` | `mem_guard.ps1 -Script research/c2attack/c2attack15b_interior.py -MaxMB 1024 -TimeoutSec 200` | `peak=75MB`、`verdict=OK`、`14s`；任意边界下 `interior_min-\varphi_b≤2.7e-10` | OK |
| 6 | `pwsh` | `mem_guard.ps1 -Script research/c2attack/c2attack15c_corner.py -MaxMB 1024 -TimeoutSec 200` | `peak=75MB`、`verdict=OK`、`31s`；指定角 plaquette 后 gap `+0.053…+0.366` | OK |
| 7 | `pwsh` | `Select-String INDEX-CANONICAL.md -Pattern "37\$|§3"` | 台账格式逐字核 | OK |

**`TOOL-FAIL`：0。** 无 `ENOENT` / `ripgrep provider failure` / 超时被 kill。未改他人文件（`C2ATTACK-13` 只在本文登记更正，不原位改）。

---

## §10 下一手（按优先级，逐个具名）

1. **`(E-θ)`**：证 `π(E)\le0`，即 `E` 的 `θ`-投影在 `-\cos\theta\sin^2\theta` 权重下非正。这是大 `β` 端唯一剩余的具体问题；`E` 的定义局部在粗格点上（§4.1），是有限维的。
2. **`(F-solv)`**：把 §3.3 的 `b=2,3` 数值达到性升级为解析（显式方程组的可解性），决定面模型能否对一切 `b` 精确求解。
3. **`(U-η)`**：`L`-一致集中 `\eta(\beta)`。即使 `(E-θ)` 成立，没有它也只有条件形 `β_0`。
4. **精确 `S_\infty`**：只在 `(E-θ)` 走不通时才需要；它是一个全局变分问题（缺陷逐层传播），不是本文能闭合的。

---

$$\boxed{\ \textbf{本轮净增：}\text{(1) 松弛极值构型更正为“规范输运后的均匀构型”（朴素“全等于 }U_P\text{”不存在）；(2) 2D 面模型精确解 }\min=\varphi_b(\theta_P)\text{（下界 }[T]\text{，达到性 }b=2,3\text{ 数值）；(3) 4D 纤维强实现性 }[T]\text{ 假：}S_\infty\ge\Phi_b+\sum_c3(1-\cos(\alpha_c/3))>\Phi_b\text{；(4) }\pi(S_\infty)\text{ 与松弛值的比较、}\beta_0\text{、}f'>1\text{ 均 }[U]\text{——精确障碍是 }\pi(E)\text{ 的符号。}\quad\textbf{C-2 仍 }[U].\ }$$
