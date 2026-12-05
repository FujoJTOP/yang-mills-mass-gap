# 🔒 C2CLOSE-1：闭合子扇区的分类与**第一个不闭合项**

> goal `goal-77d839a8` · C2CLOSE 第 1 轮 · 2026-11-29
> 状态: **`[T]`**（§1 SD 恒等式、§2 分类、§3 第一不闭合项与范数界、§5 四模型）· **`[C]`**（§2.5 Zarembo 约束代数：**只读到摘要**，arXiv:hep-th/9401107；§3.4 的 `\beta` 阶）· **`[NG]`**（4D 有限 `N` 的**有限值闭合**；与 `FORK4-R96` 的 Q2 记录一致，本文件把它精确到算符与项）· **`[C]`**（§3.5 截断系统的误差界）
> 前置: `CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1/§2（`T=M_fKM_f`、`Q_c`、求和规则）、`CF426-TOTAL-ACCOUNT.md`、`docs/NEWMECH-12-SD-CONTRACTION.md`（SD 的**不等式**用法，与本文的**方程**用法不同）、`docs/FORK4-R96-SMATRIX-BOOTSTRAP-NEW-CLASS.md`（Q2：有限 `N` MM 留 `O(1/N^2)` 连通双圈项）、`docs/yang-mills-frontier.md` 第 291 行、`docs/REFS-FOURINPUT.md` §1.3/§4（Zarembo、Li–Zhou、Driver–Hall–Kemp、Makeenko 的文献级判）、`docs/AUDIT-NEWMECH-ACID-TEST.md` §2（四模型协议）
> 若本文件推翻了某结论：无。**不**主张 Makeenko–Migdal 能关 GAP-2（`INDEX-CANONICAL.md` §3 #11 已撤回该断言）；本文件只做闭合性判定。

---

## §0 三句结论

1. **最大闭子扇区（要分两级说）**：**代数级**——Zarembo 的 **约束代数**（`arXiv:hep-th/9401107`，摘要级 `[C]`：loop equations 写成对 Wilson 环生成泛函的 Virasoro 型约束，约束**对易成闭代数**、结构常数与耦合无关）；**值级**——4D 有限 `N` 的 SU(2) **没有**非平凡的有限值闭合（SD 把环长 `L\mapsto L+2`；`[NG]`，与 `FORK4-R96` 的 Q2 一致，§2）。⇒ **"闭合"是真的，但它闭在约束代数上，不闭在有限个期望值上**。
2. **第一个不闭合项（精确）**：在 `q_{P_0}=\frac12\mathrm{tr}\,U_{P_0}` 的 SD 方程
   $$\mathbb E\big[X^a_l q_{P_0}\big]=-\beta\,\mathbb E\big[q_{P_0}X^a_lq_{P_0}\big]-\beta\sum_{P\ni l,\ P\ne P_0}\mathbb E\big[q_{P_0}X^a_lq_P\big]\tag{SD}$$
   中，第一项是**自能/周长项**（由单 plaquette 恒等式定），**第二项就是第一个不闭合项**：`q_{P_0}` 与"共享一个链的邻 plaquette 的 staple"的关联 `\mathbb E[q_{P_0}X^a_lq_P]`。对同平面邻块它是**长度 6 的"手指"环**；对其它平面邻块它带**其它取向**。每个 `l` 有 5 个邻块 ⇒ 每条 plaquette 共 **20** 个邻项。
3. **范数界**：若把邻项按同一时间片的零动量求和，其同平面部分被求和规则限制为 `\le\beta\,\chi_L\le\beta`（`CF430` 引理 2.1）；全取向合计 `\le6\beta`。4D 有限 `N` 下**不能用**大 `N` 分解（留 `1/N^2=1/4`，不是小量）、不能用 2D Migdal（维数不同）、不能用 free/M6 的 Wick（那里才可消）。⇒ **这一项就是下一轮的入口，它的界是 `6\beta`（零动量、`L`-一致）。**

---

## §1 设置与精确 SD 恒等式

**`[T]` 设置。** 空间链变量 `U_l\in SU(2)`、`q_P=\frac12\mathrm{tr}\,U_P`、Wilson 作用量 `S=-\beta\sum_Pq_P`、`\mu\propto e^{-S}`。左不变向量场 `X^a_l`（`a=1,2,3` 为颜色，`\tau^a=\sigma^a/2`）：
$$X^a_lf(U)= \frac{d}{dt}f\big(e^{t\tau^a}U_l\big)\Big|_{t=0},\qquad X^a_lq_P=\frac12\mathrm{tr}\big(\tau^aU_lS_l(P)\big),$$
其中 `S_l(P)` 是 `P` 去掉 `l` 后 3 条链的有向乘积。

**`[T]` 引理 1.1（Haar–SD 恒等式，逐字）。** 对任意光滑 `f`：
$$\boxed{\ \mathbb E\big[X^a_lf\big]\ =\ -\beta\sum_{P\ni l}\mathbb E\big[f\,X^a_lq_P\big]\ }\tag{1.1}$$
**证明.** `0=\int X^a_l[fe^{-S}]`；`X^a_le^{-S}=\beta\sum_{P\ni l}(X^a_lq_P)e^{-S}`（因 `S=-\beta\sum q`）。∎

**`[T]` 推论 1.2（本文的方程）.** 取 `f=q_{P_0}`，即得 (SD)。**这是恒等式，对每个 `\beta`、每个有限 `L` 精确成立；它不含任何近似。**

**`[T]` 注 1.3（与 `NEWMECH-12` 的区别）.** `docs/NEWMECH-12-SD-CONTRACTION.md` 把 (1.1) 用作**不等式**（Gibbs/转移矩阵 Dirichlet 型）；本文是把 (SD) 当作**方程**去问闭合。两者不重复：一个要"界"，一个要"解"。

---

## §2 `[T]` 最大闭子扇区：分类

**定义 2.1.** 路径代数 `\mathfrak P` = 由所有 Wilson 线 `W(\gamma)=\frac12\mathrm{tr}\prod_{l\in\gamma}U_l`（**开或闭**路径 `\gamma`）生成的代数；环代数 `\mathfrak W\subset\mathfrak P` = 由**闭环**生成的子代数。记 (1.1) 右端的**原始**映射为 `\mathcal S_{\rm raw}`（作用后含 staple，落在 `\mathfrak P`）；把 `\mathcal S_{\rm raw}(q_{P_0})` 再与 `\frac12\mathrm{tr}(\tau^aS_l(P_0))` 收缩、对 `a` 与 `l\in P_0` 求和所得的**收缩 loop 映射**记为 `\mathcal S_{\rm loop}`（落在 `\mathfrak W`）。

**`[T]` 命题 2.2（两级不变性）.** (a) `\mathfrak P` 在 `\mathcal S_{\rm raw}` 下不变：每个 `q_{P_0}X^a_lq_P` 是 Wilson 线（plaquette × staple）的乘积；(b) `\mathfrak W` 在 `\mathcal S_{\rm loop}` 下不变：`\mathcal S_{\rm raw}(q_{P_0})` 的**自项** `q_{P_0}X^a_lq_{P_0}` 在收缩后由单 plaquette 的 Fierz/character 恒等式约化为 `c\,q_{P_0}`（"周长/自能"项）；**邻项** `q_{P_0}X^a_lq_P`（`P\ni l`，`P\ne P_0`）在颜色收缩后是 `P_0\cup P` 的**边界闭环**（长度 6，或两条闭环的乘积）。∎

**`[T]` 命题 2.3（长度分层）.** `\mathcal S_{\rm raw}` 与 `\mathcal S_{\rm loop}` 都把长度 `\Lambda` 的 Wilson 线送到长度 `\Lambda+2` 的项与 `\le\Lambda` 的项之和；`\Lambda+2` 项（"手指"）的系数不为零（它来自 `\beta` 乘以共享链的单链积分，见 §3.2）。⇒ 若 `\mathfrak A\subseteq\mathfrak W` 非零且 `\mathcal S_{\rm loop}`-不变，则 `\mathfrak A` 含任意长的环；**`\mathfrak A` 不是有限生成的**。∎

$$\boxed{\ \textbf{[T]}\ \text{长度分层（每步 }+2\text{）；}\ \textbf{[NG]}\ \text{4D 有限 }N\text{ 无有限值闭合（}\mathfrak W\text{ 无限生成）}\ }$$

**`[T]` 推论 2.4（任务书列出的候选全部不过）.** ① 单取向 `(12)` 块：`l` 属于 6 个 plaquette（3 个平面 × 2 个位置），(SD) 的邻项含**其它取向** ⇒ 不闭。② 零动量投影：`(SD)` 是逐点的，投影只把邻项按位置求和，不消去它 ⇒ 不闭。③ "局域 plaquette + 其 SD 伴"：`\mathcal S_{\rm raw}` 反复作用把伴越拉越长（命题 2.3；收缩后同样）⇒ 不闭。④ 只有 `\beta=0`（Haar，全部独立）与 **0 维单 plaquette 模型**（无邻块）是真闭的；后者不是 4D 理论的子扇区。

### 2.5 `[C]` 代数级闭合：Zarembo 的约束代数（**不**等于有限值闭合）

**文献级**（`docs/REFS-FOURINPUT.md` §1.3；`arXiv:hep-th/9401107`，**只读摘要**、正文未逐字核）：`U(N)` 格点规范的 loop equations 可写成对 Wilson 环生成泛函 `Z[\{W\}]` 的约束；这些约束**对易成闭代数**（Virasoro 型），结构常数**与耦合无关**。⇒ 这就是 4D 有限 `N` 下真实存在的"闭合"——**但它是约束代数级的**，不是"有限个期望值方程"。

**`[T]` 与本文的关系.** 本文的 `\mathcal S_{\rm raw}`（式 1.1 的右端映射）是这些约束在**期望值**上的实现。代数闭合说："把 `\mathcal S_{\rm raw}` 作用在约束上得到的仍是约束的线性组合"；它**不**说："`\langle q_{P_0}\rangle` 的方程只含有限个期望值"。后者才是 §2 命题 2.3 否定的。⇒ 两级不矛盾：
$$\text{约束代数闭合（Zarembo，}[C]\text{）}\ \ne\ \text{有限值闭合（4D 有限 }N\text{，}[NG]\text{）}.$$
**要得到数/隙，还需"截断 + 正性"（§3.5）**；截断给的是两侧界，不是精确值——这正是 `Li–Zhou, arXiv:2404.17071` 的形态（**`[C]`，摘要级**：loop equations + positivity 的 bootstrap 给两侧界；2D U(1) `L_{max}=60` 时 plaquette 精度 ~`10^{-8}`；**不是闭合**）。**本文件不把 bootstrap 的两侧界当闭合引用。**

---

## §3 `[T]` 第一个不闭合项：算符、项、系数、范数

### 3.1 算符与方程位置

(SD) 的第二项是
$$\mathcal N^a_l:=\sum_{P\ni l,\ P\ne P_0}\mathbb E\big[q_{P_0}\,X^a_lq_P\big].\tag{3.1}$$
每个 `P\ni l` 贡献一个 `X^a_lq_P=\frac12\mathrm{tr}(\tau^aU_lS_l(P))`。**`\mathcal N^a_l` 不是 `\mathbb E[q_{P_0}]` 的函数**：它依赖 `q_{P_0}` 与邻块 `P` 的**联合**分布。这就是"第一个不闭合项"的精确定义。

**`[T]` 计数。** 4D 中一条链 `l` 属于 6 个 plaquette（`(\mu\nu)` 平面 3 个 × 2 个位置）；去掉 `P_0` 后每条链 5 个邻块；`P_0` 有 4 条链 ⇒ **20 个邻项**（互不重合，因两个不同 plaquette 至多共享一条链）。其中 4 个与 `P_0` 同平面（"手指"）；16 个在其它取向（每条链另有 2 个平面 × 2 个位置）。

### 3.2 同平面邻项 = 长度 6 的闭环

对同平面邻块 `P'`（`P_0\cup P'` 共享 `l`），`\frac12\mathrm{tr}(\tau^aS_l(P_0))` 与 `\frac12\mathrm{tr}(\tau^aU_lS_l(P'))` 的 `a`-收缩（SU(2) Fierz：`\sum_a\mathrm{tr}(\tau^aA)\mathrm{tr}(\tau^aB)=\frac12\mathrm{tr}(AB)-\frac14\mathrm{tr}A\,\mathrm{tr}B`）给出 `\mathrm{tr}(S_l(P_0)S_l(P'))` 型项；乘上 `U_l` 的两侧后即 `P_0\cup P'` 边界的长度 6 闭环 `W(C_6)`（减去 `\mathrm{tr}S_l(P_0)\mathrm{tr}S_l(P')` 的可约项）。**`W(C_6)` 是新的独立观测量**：它不由 `q_{P_0}` 与 `q_{P'}` 的乘积决定（`\langle W(C_6)\rangle\ne\langle q_{P_0}\rangle\langle q_{P'}\rangle` 一般成立），这正是 Makeenko–Migdal 方程中"双圈/手指"项的来源。

### 3.3 范数界

**`[T]` 界 3.1（逐项）.** `|q_P|\le1`、`|X^a_lq_P|=\frac12|\mathrm{tr}(\tau^aU_lS_l(P))|\le\frac12` ⇒
$$|\mathcal N^a_l|\ \le\ 20\beta\cdot\tfrac12\ =\ 10\beta.\tag{3.2}$$

**`[T]` 界 3.2（零动量、同平面，**收缩后**）.** 取 `Q_c=\sum_{\vec x}q_{P_{12}(\vec x)}`（同一时间片、零动量）。同平面邻项**在颜色收缩后**、再作位置求和，等于
$$\beta\sum_{\vec x}\mathbb E\big[q_{P_0}(\vec 0)\,q_{P'}(\vec x)\big]_{\rm c}\ =\ \beta\,\chi_{12}\ \le\ \beta,$$
最后一步是 `CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 引理 2.1/推论 2.2 的**单取向块求和规则** `\chi_L\le1`（`[T]`）。**全 6 取向合计 `\le6\beta`。** 这是**一个数**：`6\beta`，且与 `L` 无关。

> **`[C]` 注 3.3（`\beta` 阶）.** 在 `\beta=0`，`\mathbb E_0[q_{P_0}X^a_lq_P]=0`（剩余的是长度 6 的非平凡闭环，Haar 平均为 0）；故邻项从 `O(\beta)` 起。**它和 `\mathbb E[q_{P_0}]=O(\beta)` 同阶**——所以**不能**把邻项当微扰丢掉。精确的一阶系数是有限的 character 展开和（可交 `辅助证明bot1` 用 `research/cf` 的 character 机器核）；本文件只锁"同阶"这一条。

### 3.4 为什么它不可被"另一个闭合关系"消去

| 候选消去 | 在 4D 有限 `N` 的判定 |
|---|---|
| **Wick / 高斯** | 只在**自由场**（及 M6 的自由因子）成立。那里邻项因子化成传播子乘积，方程闭合——但**无隙**（`t_1=0`）。用在这里就是把 YM 换成自由场。✗ |
| **大 `N` 分解** | 领头阶 `\langle qq\rangle=\langle q\rangle\langle q\rangle`，连通余项 `O(1/N^2)`。SU(2) 的 `1/N^2=1/4`，**不是小量**；`FORK4-R96` 的 Q2 记录正是这一条（`[NG]`）。✗ |
| **2D Migdal** | 2D 里"手指"由面积扫过恒等式化到原环（曲面无熵）；4D 有曲面熵，恒等式不成立。✗ |
| **RP / 反射正性** | 只给 `\mathbb E[\Theta FF]\ge0`（C-1），是**不等式**，不给出 `W(C_6)` 的值。✗ |
| **IBP / `\mathrm{Hess}V` 分解** | `CF395`/`CF396`/`CF421` 给的是 `\beta`-方向响应或涨落界（`NEWMECH-12` §1 的"物种符号"），不是 `t`-方向方程；且都是不等式。✗ |
| **求和规则** | 只给 §3.3 的**界** `\chi\le1`，不给 `W(C_6)`；且 `CF430` 定理 4.2 已封死用这类量推出 C-2。✗ |

$$\boxed{\ \textbf{[T]/[NG]}\ \text{4D 有限 }N\text{：无已知闭合关系能消去 }\mathcal N^a_l;\ \text{它是下一轮唯一入口}\ }$$

### 3.5 `[C]` 截断闭系统 + 截断误差（任务书允许的第二种形态）

**定义.** `\mathfrak W_{\le L_0}` = 长度 `\le L_0` 的闭环生成的子空间；**截断 SD 系统** = 把 (SD) 中长度 `>L_0` 的项置零、只保留 `\le L_0` 的方程。对 plaquette 通道（`L_0=4`）唯一保留的方程就是 `<q_{P_0}>` 的方程，被置零的项正是 `\mathcal N^a_l`；因此**截断系统 = 0 维单 plaquette 模型**（`\langle q\rangle=I_2(\beta)/I_1(\beta)`，§4.1），误差 = `\mathcal N^a_l`。

**显式误差界.** 由 §3.3：
$$|\text{truncation error}|\ \le\ \begin{cases}10\beta&\text{(逐点 / 局部)}\\ 6\beta&\text{(零动量、同时间片、}L\text{-一致)}\end{cases}$$

**`[C]` 判定（为什么它不能当闭合用）.** 这个界**不能认证**截断：
1. **小 `\beta`**：保留项 `\langle q\rangle=O(\beta)`、丢掉项 `\mathcal N=O(\beta)`（注 3.3）⇒ **相对误差 `O(1)`**；
2. **大 `\beta`**：界 `6\beta` 随 `\beta` 增长（真实邻项可能更小，但**界本身**不能认证小误差）；
3. 提高 `L_0` 只是把"手指"推到 `L_0+2` 的环，误差仍由下一个 20 项邻结构给出，**界不改善**。
$$\boxed{\ \Rightarrow\ \text{不存在 }\beta\text{-一致的 }L_0\text{ 使截断误差小};\quad\text{截断系统是近似，不是闭合}\ }$$
**若要用截断：必须另加一条比 `6\beta` 强的邻项上界（下一轮入口，§7）。**

---

## §4 `[T]` 精确可解的闭子扇区与大 `N` 先例（供对照）

1. **0 维单 plaquette（含 plaquette 的最大有限闭扇区）**：`S=-\beta q`、`q=\cos\varphi`、Haar `\propto\sin^2\varphi\,d\varphi` ⇒ 精确测度
   $$d\nu_{0}(\varphi)\ \propto\ e^{\beta\cos\varphi}\sin^2\varphi\,d\varphi,\qquad \langle q\rangle=\frac{I_2(\beta)}{I_1(\beta)} .$$
   谱：`\cos\varphi\in[-1,1]` 的连续谱；**无标度 ⇒ gap N/A**（不是"有隙"）。这是任务书"解出谱"的那一格的正确回答：`\beta` 显式、`L` 不存在。
2. **2D YM**：loop 方程由 Migdal 扫过恒等式闭合，精确 gap `t_1=3g^2/8=3/(2\beta)`（`\beta=4/g^2`；见 `docs/ASSEMBLY-SIX-RING.md` 第 94 行与 `docs/AUDIT-NEWMECH-ACID-TEST.md` 的 2D 条目）。2D MM 方程的**定理级**证明见 `Driver–Hall–Kemp, arXiv:1601.06283`（摘要级 `[C]`）；格点→连续的收敛见 `Shen–Smith–Zhu, arXiv:2412.15422`（摘要级 `[C]`）。**它闭合、有隙，但维数不是 4。**
3. **4D 大 `N` 领头阶**：MM 方程**闭合**（`FORK4-R96` 的 Q2；历史先例 `Makeenko, hep-th/9208045` 的 Kazakov–Migdal 型闭两方程系统，摘要级 `[C]`），但 4D 纯 YM 的 MM 方程**没有精确解**（只有 2D 有），且 `1/N^2` 项不可丢。⇒ **"闭合"不等于"可解"**；这不是任务书要的"解出谱"。

---

## §5 `[T]` 四模型酸测（按 `docs/AUDIT-NEWMECH-ACID-TEST.md` §2 的三态口径）

| 模型 | loop 方程闭合？ | 隙 | 判定（本文件的"闭合 ⇒ 隙"读法） |
|---|---|---|---|
| **无质量自由场** | **是**（Wick；邻项可消） | `t_1=0` | **必须失败 ✓**：闭合成立却无隙 ⇒ **闭合不是隙的来源**（判别力在"必须失败"侧非零） |
| **M6**（谐振子⊗自由模） | **是**（自由因子 Wick 闭合；振子因子 0 维、无邻项） | `t_1=0`（自由模连续谱到 0） | **必须失败 ✓**：同上；`G''=2\omega>0` 而 `m=0` 是标准反例 |
| **2D YM** | **是**（Migdal 扫过，精确） | `t_1=3g^2/8>0` | **通过 ✓**（4D 标度错配按协议记 `N/A`，不计分；闭合格记"通过"） |
| **单 plaquette** | **是**（0 维，精确） | 无标度 | **`N/A`**（按协议不得记"过"；任务书的"通过"只指**闭合并可解**，§4.1 已给显式解） |

**正控（有质量自由场）**：闭合（Wick）、`t_1=m_0>0` ⇒ **通过**。**⇒ 闭合不是充分条件；本文件的判定在 free/M6 上正确失败，在 2D/正控上正确通过。**

---

## §6 与既有记录的关系

| 既有 | 关系 |
|---|---|
| `docs/FORK4-R96-SMATRIX-BOOTSTRAP-NEW-CLASS.md` / `docs/yang-mills-frontier.md` 第 291 行（Q2 `[NG]`） | 本文件把 Q2 的"`O(1/N^2)` 连通双圈项"**锁到算符与方程位置**：`\mathcal N^a_l`（式 3.1），并给范数界 `6\beta` |
| `docs/REFS-FOURINPUT.md` §1.3（Zarembo, `arXiv:hep-th/9401107`，摘要级 `[C]`） | **代数级**闭合的唯一精确形态（约束代数、Virasoro 型、结构常数与耦合无关）；本文件 §2.5 明说它 $\ne$ 有限值闭合 |
| `docs/REFS-FOURINPUT.md` §1.3（Li–Zhou, `arXiv:2404.17071`，摘要级 `[C]`） | loop equations + positivity 的**两侧界**（有限截断）；**不是**闭合。本文件不把它当闭合引用，只在 §3.5 的"截断"语境作对照 |
| `docs/REFS-FOURINPUT.md` §1.3（Driver–Hall–Kemp, `arXiv:1601.06283`；Shen–Smith–Zhu, `arXiv:2412.15422`） | 2D MM 的定理级证明与格点→连续收敛；本文件 §4.2 引用（`[C]`，摘要级） |
| `docs/REFS-FOURINPUT.md` §1.3（Makeenko, `hep-th/9208045`） | large-N 闭两方程（Kazakov–Migdal 型）先例；本文件 §4.3 引用（`[C]`，摘要级） |
| `docs/NEWMECH-12-SD-CONTRACTION.md` | 它用 SD 作**不等式**；本文件用 SD 作**方程**。两者互补，不重复 |
| `CF430` 定理 4.2 / `CF65` | 本文件不引矩型输入；§3.3 的 `\chi\le1` 只作**邻项的界**，不作隙的来源 |
| `INDEX-CANONICAL.md` §3 #11 | **不**主张 MK 能关 GAP-2（该断言已撤回）；本文件只判闭合 |
| `docs/AUDIT-NEWMECH-ACID-TEST.md` §2 | 四模型口径逐条照用（含单 plaquette `N/A`） |

---

## §7 状态与下一轮入口

| 件 | 判 |
|---|---|
| SD 恒等式 (1.1) / 方程 (SD) | **`[T]`**（§1） |
| SD 长度分层（每步 `+2`，新项是更长的**单个**环） | **`[T]`**（§2 命题 2.3） |
| 4D 有限 `N` 无有限值闭合（`\mathfrak W` 无限生成） | **`[NG]`**（§2；与 Q2 一致） |
| 代数级闭合（Zarembo 约束代数） | **`[C]`**（§2.5；摘要级，正文未逐字核） |
| 第一不闭合项 `\mathcal N^a_l`（20 邻项、6 取向、手指 = 长度 6 环） | **`[T]`**（§3.1–3.2） |
| 范数界 `10\beta`（局部）/ `6\beta`（零动量、`L`-一致） | **`[T]`**（§3.3） |
| 截断系统 + 误差界 `6\beta`（不能认证闭合） | **`[C]`**（§3.5） |
| "不可由已知闭合关系消去" | **`[T]/[NG]`**（§3.4；与 Q2 一致） |
| 4D 有限 `N` 的**有限值闭合** | **`[NG]`**（§2） |
| C-2 全 `\beta` | **`[U]`**（未变） |

**下一轮入口（两条，都合法）**：
1. **值级**：把 `\mathcal N^a_l` 的零动量范数 `6\beta` 压到 `o(\beta)`——等价于对**同平面连通双圈和** `\chi_{12}` 给出比求和规则更强的上界（一个数/可估量），这是 C-2 的一个**新**充分输入候选；
2. **代数级**：沿 Zarembo 的约束代数 + 正性做**截断两侧界**（Li–Zhou 形态）——它给的是**两侧界**，不是闭合，也不是 C-2 的证明；引用时必须写明这一点。

---

## §8 证据

- 本文件；无新数值作业（§4 的 Bessel 公式是标准精确式；§3.3 的 `\chi\le1` 引 `CF430` 的 `[T]`）。未调 `辅助证明bot1`。
- 引用逐一核过 `INDEX-CANONICAL.md` §3（#11 撤回 MK 关 GAP-2）、§8.2（未引 R1–R12）、§13；未引任何已撤回结论。
- 未改他人文件；`TOOL-FAIL` 0。
