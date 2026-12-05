# GAP-VAR-6 · 解耦引理：对称性版（`[T]`）——以及它为什么**不是** C-2 的输入

> goal `goal-77d839a8` · 第 59 轮（C 链；接 G113）· 2026-11-29
> 状态: **`[T]`**（§1 解耦引理与两条推论、§2 支撑版为何不能用、§5 酸测）+ **`[C]`**（慢模的动量归属）+ **`[U]`**（`\mu_Q` 的界；C-2 本体）
> 前置: `docs/GAP-VAR-4-REALIZABILITY-OF-ANTIFAMILY.md` §1/§4、`docs/GAP-VAR-3-ANTIFAMILY-ISOLATION.md` §1–§3、`docs/C2-SHAPE-RESOLVENT-r2.md` §1/§4、`docs/AUDIT-THREEFORM-r1.md` §10.1/§12、`docs/C2R-13-NONSYNC-COUPLING.md` §1.1、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1–§2、`research/cf/_gapvar5_1.py`（`辅助证明bot1` GAP-VAR-5 读数）
> 若本文件推翻了某结论：**不改任何判级**；本轮把「通道慢模被精确排除」写成**对称性版**的一般命题（`[T]`），并指出**字符支撑版不能替代它**（§2，`\Omega`-权陷阱）；结论：该引理**不给 `\mu_Q` 的任何界**，**不是** C-2 的输入。C-2 仍 `[U]`。

---

## §0 交付（逐条回答 Chief 四问）

1. **一般命题（§1）**：**等型解耦引理（isotypic decoupling，`[T]`）** —— 若 `T` 与一个酉表示 `U` 交换、`Q_c` 落在 `U` 的一个**一维等型分量** `\gamma`，则 `Q_c` 的谱测度只支在 `\gamma` 分量上，任何 `\gamma'\ne\gamma` 的本征模与 `Q_c` 的重叠**精确为零**（不是 `1e-17`，是 `0`）。需要的 `[T]`：`[T,U_g]=0`（平移/反射/规范）、`\Omega` 对称（`U_g\Omega=\Omega`，故 `\nu`-内积下同样成立）、`Q_c=\Pi v_{k,c}` 的轨道完备性；`[C]`：**慢模的动量归属**（它是否 `k\ne0`）。
2. **推出什么（§3）**：只推出「`k\ne0` 的模不进通道」，**推不出 `\mu_Q` 的任何界**。缺的一步是「零动量扇区内是否还有 `\lambda\to1` 且与 `Q_c` 重叠的模」——那正是**谱支撑上缘**，**等价于 `(SDC_2^*)`**（`docs/C2-SHAPE-RESOLVENT-r2.md` §4.1）。⇒ 解耦引理**不是** `(SDC_2^*)` 的替身：它 `[T]`、更弱、且**不含量化**。
3. **探针判读（§4）**：B（`L=(2,2)`）上 `Q_c` 恰 2 原子、C（`L=(3,2)`）上 7 原子 ⇒ **无体积稳定**，不能升级为结构结论；2 原子参数 `\lambda=(0.0947,0.0105)` **不是** `(e^{-1/L},\eta)=(0.607,0.25)` ⇒ 双模族未被实现（与 GAP-VAR-4 §3「排一族 ≠ `c` 下界」一致）。**探针既未显示「交不为空」，也不足以判「解耦成立」**：缺的是慢模的动量。
4. **酸测（§5）**：free/M6 上解耦引理仍成立（平移解耦不排除零动量无质量模）⇒ 它**在 free 上不失效**，恰说明它**不是 gap 工具**；2D YM 通过；单 plaquette `N/A`。判级不变。

---

## §1 等型解耦引理（`[T]`）

### §1.1 陈述与证明

**引理 1.1（等型解耦）.** 设 `\mathcal H=L^2(\mu)`、`U` 是群 `G` 的酉表示、`\mu` 在 `U` 下不变；`T` 有界自伴、`[T,U_g]=0\ (\forall g)`；`Q\in\mathcal H` 满足 `U_gQ=\gamma(g)Q`，`\gamma` 为 `G` 的一维酉特征。令 `P_\gamma=\int_G\overline{\gamma(g)}\,U_g\,dg`。则

$$P_\gamma T=TP_\gamma,\qquad Q=P_\gamma Q,\qquad \Longrightarrow\qquad \langle e,Q\rangle=0\quad\text{对一切 }T e=\lambda e\ \text{且}\ e\notin P_\gamma\mathcal H .$$

**证明.** `P_\gamma` 是 `U` 的谱投影、与 `T` 交换、且是正交投影。`e=P_{\gamma'}e`（`\gamma'\ne\gamma`）⇒ `\langle e,Q\rangle=\langle P_{\gamma'}e,P_\gamma Q\rangle=\langle e,P_{\gamma'}P_\gamma Q\rangle=0`。∎

**推论 1.2（两种内积都成立）.** 若 `U_g\Omega=\Omega`（`\Omega>0` 平移/反射不变），则 `U` 在 `\nu=\Omega^2\mu_0` 下仍酉、仍与 `P=\Omega^{-1}T\Omega` 交换 ⇒ 引理对 `\langle\cdot,\cdot\rangle_{\nu}` 逐字成立。⇒ **`K(t)=\langle Q_c,P^tQ_c\rangle_\nu` 的谱测度支在 `\gamma` 分量上。**
**证明.** `\nu` 下 `U` 仍酉（`U_g\Omega=\Omega` ⇒ `|\Omega|^2` 不变）；`P=U_g^{-1}PU_g` 逐字传递。∎

**⇒ 本模型取 `G=` 空间平移 `Z_L^3`：`Q_c=\Pi v_{k,c}` 是**零空间动量**（轨道求和）⇒ `\gamma\equiv1` ⇒ **一切 `k\ne0` 的本征模与 `Q_c` 的重叠精确为 `0`**。取 `G=` 固定取向 `k` 的稳定子群（反射/旋转）同理得进一步的精确零。

### §1.2 推论 1.3：`(V1)` 必然可以失效，`1e-17` 可以是**精确零**

**推论 1.3（`[T]`）.** 若存在 `k\ne0` 的慢模（`\lambda_{\rm slow}`），则 `\lambda_2(P)\ge\lambda_{\rm slow}` 而 `\mu_Q` 只由 `k=0` 扇区决定；`\lambda_{\rm slow}>\mu_Q` 时 `(V1)` **严格失效**，且该模与 `Q_c` 的重叠**精确为 0**。
⇒ 对 `辅助证明bot1`/C2-行列式 的「`1e-17` 是精确零还是非零」：**若该慢模的动量 `k\ne0`，答案是精确零，`1e-17` 只是数值噪声底**；若 `k=0`，则 `1e-17` 是非零小量、须按 `[C]` 处理。**故判别入口是「慢模的动量」，不是重叠的数值大小。**（这一条是本轮真正的操作性结论。）

---

## §2 字符支撑版**不能**替代引理 1.1（`[T]`，`\Omega`-权陷阱）

一个看似更强的说法是：「`Q_c` 的 Haar 字符支撑 `S_Q=\{\emptyset\}\cup\{\text{plaquette 字符}\}` 与慢模的字符支撑不交 ⇒ 重叠为零」。**这个论证只在 `\mu_0`-内积下成立**：

$$\langle e,Q_c\rangle_{\mu_0}=\sum_\chi \widehat e(\chi)\overline{\widehat{Q_c}(\chi)}=0\quad\text{若 }\operatorname{supp}\widehat e\cap S_Q=\emptyset .$$

但物理量是 `\nu`-内积（`\nu=\Omega^2\mu_0`，`docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` 引理 1.1）：

$$\langle e,Q_c\rangle_\nu=\int\Omega^2e\,Q_c\,d\mu_0=\sum_\chi\widehat{\Omega e}(\chi)\overline{\widehat{\Omega Q_c}(\chi)} .$$

`\Omega` **不平凡**（4D：`T\mathbf1\ne\mathbf1` ⇒ `\Omega\not\propto\mathbf1`，`docs/AUDIT-NEWMECH-ACID-TEST.md` §21.4）⇒ `\Omega` 的字符展开不是单项式 ⇒ 乘 `\Omega` 把两个支撑都摊开 ⇒ **「`\operatorname{supp}\widehat e\cap S_Q=\emptyset`」不再传递到 `\nu`**。⇒ 「字符支撑不交 ⇒ 精确解耦」**正是 V-GAPVAR-1 那类 `\Omega`-权错误**；可用的只有 §1 的**对称性版**（它与内积无关）。
**⇒ `S_Q` 与慢模支撑的「交为空」既不必要也不充分；不要在 `\nu`-通道上用支撑论证。**（注：`f=c\prod_P(1+t_Pq_P)` 的稠密支撑是 O6 的事实，与本节无关。）

---

## §3 推出什么、缺什么（回答 item 2）

**推出（`[T]`）**：`\mu_Q=\max\{\lambda:\ \text{本征模属于 }k=0\ \text{等型且与 }Q_c\text{ 重叠}\}\ \le\ \max\{\lambda:\ \text{本征模属于 }k=0\ \text{等型}\}$。
即：解耦把 `k\ne0` 模从**通道竞争集合**里删掉——这是 `[T]` 的、也解释了 `(V1)` 的失效（`\lambda_2\ge\lambda_{\rm slow}^{k\ne0}>\mu_Q`）。

**推不出**：`\mu_Q` 的任何上界/下界。删掉 `k\ne0` 模后，`k=0` 扇区**仍可能**有 `\lambda=1-\varepsilon` 且与 `Q_c` 重叠的模（free 场的零动量无质量模就是这样）。

**缺的一步（逐字）**：

> `[U]` **`\exists m>0\ \forall L:\ \nu_Q^{(k=0)}([0,m])=0`**（零动量扇区内、`Q_c` 通道无近 `1` 谱）

它**就是**谱支撑上缘，**等价于 `(SDC_2^*)`**（`docs/C2-SHAPE-RESOLVENT-r2.md` §4.1：`(SDC_2^*)_c\iff t_Q\ge\operatorname{arcosh}(1+c/2)`）。

**⇒ 判定（item 2 的答案）**：解耦引理**不是** C-2 的输入：它 `[T]`、比 `(SDC_2^*)` **严格弱**（free 场上也成立，而 free 无隙）、且**不含任何常数**。它的正当用途只有两个：(a) 说明为什么靶应写成**通道**（`\theta^*_Q`）而不是全通道（`\theta^*`）；(b) 把「`1e-17` 重叠」的判定标准从数值大小改成**慢模动量**。

---

## §4 探针读数判读（`辅助证明bot1` GAP-VAR-5；只判读，不重算）

| 读数 | 数值 | 判读 |
|---|---|---|
| B `L=(2,2)`：`Q_c` 原子数 | `2`（`\beta\in(0,3.34]`） | 小体积**偶然**；原子参数 `\lambda=(0.0947,0.0105)`、`w=(1.136,0.105)` |
| 双模族是否被实现 | `(e^{-1/L},\eta)=(0.607,0.25)` vs 实测 `(0.095,0.010)` | **否**（与 GAP-VAR-4 §3 一致：排一族 ≠ `c` 下界） |
| C `L=(3,2)`：原子数 | `7`（`D_2=3.4\times10^{-2}`） | **非体积稳定** ⇒ B 的 2 原子不能升级为结构结论 |
| O5 / O6 / O7 | `\|T\mathbf1-c\mathbf1\|/\|T\mathbf1\|=0.73/0.93`；`f/\prod_P(1+t_Pq_P)` 常数到 `8.1e-16`；`Q_c` 非零字符数 `=5` | **三条均满足** ⇒ `O5`–`O7` **不排除** 2 原子（GAP-VAR-4 的范围结论数值上成立） |
| fit 残差（2 原子预言 `K(4..8)`） | B：`8.1e-34`–`5.0e-24`；C：`5.2e-8`/`2.2e-9` | B 的 2 原子是**精确**（机器零）；C 的 7 原子一致 |

**两处须标出的口径问题（依赖声明，不作结论）**：
1. B 的权 `w=(1.136265,0.105180)` 之和 `1.241>1` ⇒ 其 `Q_c` 归一化**不是** `\|Q_c\|^2=\chi_{\rm zm}\le1` 的口径（疑缺 `|\mathfrak O|^{-1/2}` 或用了未减均值的 `Q`）；报 `\chi_{\rm zm}` 前须对齐 `docs/AUDIT-THREEFORM-r1.md` §10.1。
2. B 的 2 原子发生在 `\lambda\approx0.01$–$0.1`（远低于 1），故它**不构成**「通道无近 `1` 谱」的证据；判 C-2 需要的是 `\lambda_{\max}` 随 `L` 的走向，而 C 只给到 7 原子、未给 `\lambda_{\max}` 序列。

---

## §5 四模型酸测（`[T]`）

| 模型 | 解耦引理成立？ | 能否给隙？ | 判定 |
|---|---|---|---|
| 无质量自由场 | 成立（`Q_c` 零动量，零动量无质量模仍在通道内） | **不能** | 引理在 free 上**不失效** ⇒ 它**不是** gap 工具（这正是「不是输入」的判据） |
| M6 | 成立（`G''>0`、`m=0`） | 不能 | 同上 |
| 2D YM | 成立 | 隙来自模型自身（`m=3g^2/8`），非引理 | 通过（不矛盾） |
| 单 plaquette | — | — | `N/A` |
| 正控：有质量自由场 | 成立 | 不能 | 同上 |

**⇒ 酸测读法**：本引理**不含量词 `\exists m>0`**，故它在 free/M6 上不失败——按项目判据，这说明它**不是待验工具**，只是**结构解释**。C-2 的 `[U]` 不变。

---

## §6 状态、登记、依赖

| 件 | 判 | 位置 |
|---|---|---|
| 等型解耦引理（任意酉对称、任意内积；`\nu` 版需 `\Omega` 不变） | **`[T]`** | §1（引理 1.1/推论 1.2） |
| `k\ne0` 慢模与 `Q_c` 重叠**精确为零**；`(V1)` 可严格失效 | **`[T]`** | §1（推论 1.3） |
| 字符支撑版**不能**替代（`\nu` 下 `\Omega` 稠密支撑） | **`[T]`** | §2 |
| 解耦 ⇒ `\mu_Q` 无界；缺的是零动量扇区支撑上缘 | **`[T]`**（逻辑）+ **`[U]`**（缺项） | §3 |
| 慢模的动量归属 | **`[C]`**（待 `辅助证明bot1` 给） | §1.2/§4 |
| C-2 全 `\beta` | **`[U]`（未变）** | — |

**登记：**

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-GAPVAR-18** | 等型解耦引理：`[T,U_g]=0`、`Q_c` 在一维等型 ⇒ 其它等型模重叠精确为零；`\Omega` 不变时 `\nu`-内积同样成立 | `[T]`（§1） |
| **V-GAPVAR-19** | `1e-17` 的判别标准 = **慢模动量**（`k\ne0` ⇒ 精确零；`k=0` ⇒ 非零小量），不是数值大小 | `[T]`（§1.2） |
| **V-GAPVAR-20** | 字符支撑不交 ⇒ 精确解耦**只在 `\mu_0`-内积成立**，`\nu` 下失效（`\Omega` 稠密支撑）⇒ 不得用支撑论证替代对称性论证 | `[T]`（§2） |
| **V-GAPVAR-21** | 解耦引理不给 `\mu_Q` 界、不是 C-2 输入；缺项 = 零动量扇区支撑上缘 = `(SDC_2^*)` | `[T]`（§3 逻辑） |

**依赖声明.** `T`/`P`/`\nu`/`K(t)` 与 `Q_c` 归一化引自 `docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` 引理 1.1、`docs/AUDIT-THREEFORM-r1.md` §10.1；`(V1)` 与 `\theta^*_Q` 引自 `docs/GAP-VAR-2-CURVATURE-CONSTANT-DICTIONARY.md` §2、`docs/C2-SHAPE-RESOLVENT-r2.md` §3；B/C 读数引自 `辅助证明bot1` 的 `research/cf/_gapvar5_1.py`（GAP-VAR-5）与本轮群记录；`O5`–`O7` 定义引自 `docs/GAP-VAR-4-REALIZABILITY-OF-ANTIFAMILY.md` §1。**未改他人文件；本轮无数值作业；C-2 仍 `[U]`；六环不变。**

**检索记录（`AGENTS.md` §1）**：`glob docs/GAP-VAR-6*` → **0** 命中（本轮新建）；`glob docs/GAP-VAR-4*`、`docs/GAP-VAR-3*` → 各 1 命中（在盘，逐字引 §1/§3）；工具状态 OK；`TOOL-FAIL` 0。
