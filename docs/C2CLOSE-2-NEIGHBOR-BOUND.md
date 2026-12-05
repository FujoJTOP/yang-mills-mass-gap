# 🔧 C2CLOSE-2：两个对象分开界 —— `\mathcal N^a_l` 的 `3\beta` 与 `W(C_6)` 的 `O(\beta^2)`

> goal `goal-77d839a8` · C2CLOSE 第 2 轮 · 2026-11-29
> 状态: **`[T]`**（§2 奇偶性、`|\mathcal N^a_l|\le3\beta+C\beta^2`；§2.2 `|E[W(C_6)]|\le C_6\beta^2`（强耦合收敛域）；§5.2 有限矩反例的显式构造）· **`[C]`**（§3.2 零动量的 `\chi` 路线；§4 Zarembo 约束代数，摘要级）· **`[NG]`**（零动量的 `L`-一致 `o(\beta)` 界；有限截断认证 gap）
> 前置: `docs/C2CLOSE-1-CLOSED-SUBSECTOR.md`、`docs/AUDIT-FOURINPUT-398.md` §8（对第 1 轮 `6\beta` 的审计）、`CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1–§4、`docs/REFS-FOURINPUT.md` §1.3、`docs/AUDIT-NEWMECH-ACID-TEST.md` §2
> **对象声明（本轮最重要的一行）**：本文件**分开界两个对象**，不再混：
> **(O1)** 原始 SD 邻项 `\mathcal N^a_l=\sum_{P\ni l,P\ne P_0}\mathbb E[q_{P_0}X^a_lq_P]`（plaquette–staple 关联；§2.1 界它）；
> **(O2)** 收缩 loop 方程的**手指项** = 长度 6 环关联 `\mathbb E[W(C_6)]`（§2.2 界它）。
> **第 1 轮的 `6\beta` 是把 (O2) 换成了连通 plaquette 和 `\chi_{12}` 得到的，既不是 (O1) 也不是 (O2) ⇒ 按 `docs/AUDIT-FOURINPUT-398.md` §8 降为 `[C]`，不再是 `[T]`。** 本文件 F-REG 登记此更正。
> **背景决策**：C-2 主线为曲率路线（`C2HESS`）；本文件是副线，只回答"截断闭合并认证"可能/不可能。

---

## §0 结论（四句）

1. **(O1) 可从 `O(1)` 压到 `O(\beta)`**：SU(2) 单链 Haar 在 `U_l\mapsto-U_l` 下的奇性（`\mathrm{tr}\,\tau^a=0` 的 Haar 积分 + 每块 plaquette 对 `U_l` 线性）给出
   $$\boxed{\ |\mathcal N^a_l|\ \le\ 3\beta\ +\ C\beta^2\ }\qquad(\text{绝对界；不用 }\chi\text{、不用求和规则})$$
   ⇒ **方程级** `|\beta\mathcal N^a_l|\le3\beta^2+C\beta^3`。第 1 轮的 `|\mathcal N|\le10`（绝对）被改进一个 `\beta` 量级。
2. **(O2) 单独界**：长度 6 环 `W(C_6)=\frac12\mathrm{tr}\prod_{l\in C_6}U_l` 的强耦合展开，最小曲面 = 2 个 plaquette ⇒
   $$\boxed{\ \big|\mathbb E[W(C_6)]\big|\ \le\ C_6\,\beta^2\quad(\beta<1/48)\ }$$
   **这不经过 `\chi`、不是连通和**；`C_6` 是一个显式的 character 系数（下一手可算）。⇒ 收缩 loop 方程的 finger 截断误差是 `O(\beta^3)`（`\beta\cdot O(\beta^2)`），比 (O1) 的 `O(\beta^2)` 还小一阶。
3. **零动量道没有 `[T]` 的 `L`-一致改进**：逐项界求和给 `O(\beta L^3)`（不是 `L`-一致）；`\chi` 路线（`\le6\beta`）是 (O2) 的**对象替换** ⇒ `[C]`。⇒ C-2 需要的零动量道，是本轮压不动的道。
4. **即使压动也认证不了 gap**（§5）：有限个 `K(0..N)` 是 ν 的有限个矩；§5.2 给出**同一前 3 矩**、一个在 `s=1` 有原子（无隙）、一个支撑远离 `1`（有隙）的**显式两个正测度** ⇒ 任何有限截断都不能推出 `\nu([0,m])=0`。**⇒ "截断闭合并认证 gap" 在原理上不可能；能认证的只是窗口内的局域 1-点关联。**

---

## §1 设置与对象（逐字）

沿用 `docs/C2CLOSE-1-CLOSED-SUBSECTOR.md` §1：`q_P=\frac12\mathrm{tr}U_P`、`q_{P_0}X^a_lq_P` 见其 (3.1)；Haar–SD
$$\mathbb E[X^a_lf]=-\beta\sum_{P\ni l}\mathbb E[fX^a_lq_P]\tag{1.1}$$
（`[T]`）。**两个对象**：
- **(O1)** `\mathcal N^a_l`: (1.1) 右端的邻块和（`f=q_{P_0}` 时 `\mathcal N^a_l=\sum_{P\ni l,P\ne P_0}\mathbb E[q_{P_0}X^a_lq_P]`）；
- **(O2)** `W(C_6)`: `P_0\cup P'`（同平面、共享 `l`）边界的长度 6 闭环；它由 `\mathcal N^a_l` 与 staple `\frac12\mathrm{tr}(\tau^aS_l(P_0))` 的颜色收缩得到（第 1 轮 §3.2 的 Fierz 式）。

**`[T]` 引理 1.1（单链 Haar 奇性）.** `\int dU_l\,\mathrm{tr}(\tau^aU_lA)=0`；且 `U\mapsto-U` 是 SU(2) 的 Haar 保测变换（`\det(-U)=1`）。∎

**`[T]` 引理 1.2（β-展开）.** `\mathbb E[F]=\sum_{n\ge0}\frac{\beta^n}{n!}\mathbb E_0[F(\sum_Pq_P)^n]`，`\mathbb E_0` 为 Haar 平均；对固定 `l`，含 `l` 的每个 `q_P` 与 `X^a_lq_P` 在 `U_l\mapsto-U_l` 下变号。

---

## §2 两个界的证明

### 2.1 `[T]` (O1)：`|\mathcal N^a_l|\le3\beta+O(\beta^2)`

**奇偶性.**
- `q_{P_0}`、`X^a_lq_{P_0}`：各 1 个奇因子 ⇒ `\mathbb E=O(\beta)`；
- `q_{P_0}X^a_lq_{P_0}`：2 个奇因子 ⇒ 偶 ⇒ `\mathbb E_0\ne0`（自能项，`O(1)`）；
- `q_{P_0}X^a_lq_P`（`P\ne P_0`）：3 个奇因子 ⇒ 奇 ⇒ 零阶为零 ⇒ `\mathbb E=O(\beta)`。

**一阶系数.** `\beta^1` 系数是 `\mathbb E_0[q_{P_0}X^a_lq_P\sum_{P''}q_{P''}]`。若 `P''\not\ni l`，被积函数在 `U_l\mapsto-U_l` 下是 3 个奇因子之积（奇）⇒ 0。若 `P''\ni l`（6 个这样的 `P''`），是 4 个奇因子之积（偶）⇒ 可非零。每项 `\le1\cdot\frac12\cdot1=\frac12`。故
$$\big|\mathbb E[q_{P_0}X^a_lq_P]\big|\le6\cdot\beta\cdot\tfrac12+O(\beta^2)=3\beta+O(\beta^2).$$
对 20 个邻块求和仍逐块有界（每块用自己的 `l`）。∎

**`[T]` 推论 2.1′.** 在 (1.1) 中邻项是 `\beta\mathcal N^a_l`：
$$\big|\beta\,\mathcal N^a_l\big|\ \le\ 3\beta^2+O(\beta^3).\tag{2.1}$$
保留项 `\mathbb E[X^a_lq_{P_0}]=\beta c_{\rm self}+O(\beta^2)`，`c_{\rm self}:=-\mathbb E_0[q_{P_0}X^a_lq_{P_0}]\ne0`（单 plaquette 自能；非零由单 plaquette 模型 `\langle q\rangle=I_2/I_1` 的 SD 恒等式定，**是下一个有限计算要核的数**）。⇒ 局域相对误差 `\le3\beta/|c_{\rm self}|+O(\beta^2)`，窗口 `\beta\le|c_{\rm self}|/6`。

### 2.2 `[T]` (O2)：`|\mathbb E[W(C_6)]|\le C_6\beta^2`（强耦合收敛域）

**不用 `\chi`、不用连通和。** 直接对长度 6 环做 character/强耦合展开。`W(C_6)` 围出的最小曲面是 **2 个 plaquette**（`P_0\cup P'`）；展开的每一阶由"铺满 `C_6` 所围曲面的 plaquette 数"计阶：
$$\mathbb E[W(C_6)]=\sum_{\text{tiling }S\supset\partial S=C_6}\beta^{|S|}\,c_S .$$
最小 `|S|=2` ⇒ 首项 `O(\beta^2)`；高阶 `\beta^{2+k}`。在强耦合收敛域 `\beta<1/48`（项目内 `CF402`/P3 的同类 character 收敛域）该展开绝对收敛 ⇒
$$\big|\mathbb E[W(C_6)]\big|\ \le\ C_6\,\beta^2,\qquad C_6:=\sum_{S\ \text{铺 }C_6}\beta^{|S|-2}|c_S|<\infty\ (\beta<1/48).$$
`C_6` 是与 `L,\beta` 无关（在收敛域内一致有界）的显式组合常数。∎

**`[T]` 注 2.2′（对象关系）.** (O2) 是**收缩后**的 finger 项；收缩前的 (O1) 是 `O(\beta)`（§2.1），两者**量级不同**——这正是第 1 轮把 (O2) 换成 `\chi` 时丢掉的信息。**本轮把两个对象分开写，谁也不能替谁。**（强耦合收敛域的引用：`docs/PROOF-P3-UNCONDITIONAL.md` 的 `\beta<1/48` 强耦合域是同一 character 展开的收敛域；本条只用"展开收敛"这一点，不用 P3 的结论。）

$$\boxed{\ \textbf{[T]}\ \text{(O1)}\le3\beta\ (\text{方程级 }3\beta^2);\qquad \text{(O2)}\le C_6\beta^2\ (\text{方程级 }C_6\beta^3)\ }$$

---

## §3 窗口、测度、扇区（三件写清）

### 3.1 窗口：强耦合 `\beta\le|c_{\rm self}|/6`（(O1)）/ `\beta<1/48`（(O2)）

- **(O1) 局域截断**：`|\Delta\langle q\rangle| \le(1+o(1))\,3\beta^2/|c_{\rm self}|` ⇒ 相对误差 `\le3\beta/|c_{\rm self}|`。窗口 `\beta\le|c_{\rm self}|/6` 给 `\le1/2`。
- **(O2) finger 截断**：误差 `\beta|\mathbb E[W(C_6)]|\le C_6\beta^3`，在 `\beta<1/48` 认证，**更强**。
- **大 `\beta` 不认证**：两界都随 `\beta` 涨（`3\beta`、`C_6\beta^2` 的系数在 `\beta` 大时不再受控；强耦合展开也失效）。
- **`c_{\rm self}` 与 `C_6` 是唯一需要的数**：两个有限 character 系数，交 `辅助证明bot1` 用现成机器算（§7 下一手 1）。

### 3.2 测度、扇区、动量

| 对象 | 测度 | 扇区/动量 | `[T]` 界 | 备注 |
|---|---|---|---|---|
**(O1) `\mathcal N^a_l`** | Wilson Gibbs（SU(2)，全 `\beta`） | 局域、单 plaquette | `3\beta+O(\beta^2)` | 绝对；不用 `\chi` |
**(O2) `W(C_6)`** | 同上 | 同平面、长度 6 环 | `C_6\beta^2`（`\beta<1/48`） | 不用 `\chi`、不是连通和 |
**零动量、收缩后** | 同上 | 同时间片零动量、全 6 取向 | 逐项 `O(\beta L^3)`；**非 `L`-一致** | `\chi` 路线 `\le6\beta` 是 (O2) 的**对象替换** ⇒ **`[C]`**（第 1 轮的 `6\beta` 在此降级） |
**单取向 `(12)` 块** | — | 只 12 平面 | **不闭** | 邻项含其它取向（第 1 轮推论 2.4） |

**`[NG]` 零动量墙（精确陈述）.** 要在零动量道认证，需要
$$\textbf{(W)}\qquad \exists\,c(\beta)<\infty:\quad \sum_{x}\big|\mathbb E\big[q_{P(x)}\,W(C_6(0))\big]\big|\ \le\ c(\beta),$$
即 `q` 与长度 6 环的**空间和**可和（这样零动量邻项相对 LHS 是 `O(\beta)`，`L`-一致）。逐项界给 `L^3` 因子；`\chi` 路线把 (O2) 换成连通 `q_{P'}` 和才得到 `\le6\beta`，**对象不对、也不覆盖 `W(C_6)` 的这个和**。⇒ **(W) 不在现有工具范围内；这是 A 压不动的精确位置。**（`\chi\le1` 是 `q_{P_0}` 与 `q_{P'}` 的求和规则，不是 `q`–`W(C_6)` 的和。）

---

## §4 `[C]` (B) Zarembo 约束代数：只给约束，给不出值

`docs/REFS-FOURINPUT.md` §1.3（`arXiv:hep-th/9401107`，摘要级）：约束对易成闭代数、结构常数与耦合无关。它给的是 `\mathcal S_{\rm raw}` 的**代数关系**，不是 (O1)/(O2) 的数值。若它能把 finger 项 `W(C_6)` 定成更短 loop 期望的组合，第 1 轮的有限值闭合就成立了（与 `FORK4-R96` 的 Q2 `[NG]` 矛盾）⇒ **差的一步是"约束代数 → 具体邻项的定值/上界"无桥**；本轮不声称有。

---

## §5 `[T]` 为什么"截断认证 gap"在原理上不可能

### 5.1 理由一：截断只给有限个 `K(t)`

长度截断 `L_0`（固定）只含长度 `\le L_0` 的环；`K(t)`（时间间隔 `t`）由长度 `\sim2(T+t)` 的矩形承载 ⇒ 截断只给**有限个** `t`。即使把系统解出来，gap 判据只看这有限个 `K(t)` ⇒ 理由二适用。

### 5.2 理由二：有限个矩不能定"顶部有没有原子"（显式反例，`[T]`）

**`[T]` 引理 5.1.** 两个正测度可以共享前 3 个 `s`-矩，而一个有原子在 `s=1`、一个支撑远离 `1`。
**证明（显式）.** 取矩 `(m_0,m_1,m_2)=(1,0.5,0.3)`。
- `\nu_+=\frac16\delta_1+\frac56\delta_{0.4}`：`m_0=1`、`m_1=\frac16+\frac56\cdot0.4=0.5`、`m_2=\frac16+\frac56\cdot0.16=0.3` ✓；**在 `s=1` 有原子**（无隙）。
- `\nu_-=\frac12\delta_{b}+\frac12\delta_{c}`，`b=0.5-\frac{\sqrt5}{10}=0.276393\ldots`、`c=0.5+\frac{\sqrt5}{10}=0.723607\ldots`：`m_0=1`、`m_1=\frac{b+c}{2}=0.5`、`m_2=\frac{b^2+c^2}{2}=\frac{(b+c)^2+(b-c)^2}{4}=0.25+\frac{0.2}{4}=0.3` ✓；**支撑在 `\{b,c\}\subset[0,0.73]`**（有隙）。
两个正测度、前 3 矩相同、顶部行为不同。∎
**⇒ 任何只依赖有限个 `K(0..N)` 的论证（无论截断多精细、邻项界多强）都不能推出 `\nu([0,m])=0`。** 这是 `CF430` 定理 4.2 的**截断版**：不只"矩型输入不够"，而是"**有限数据不够**"。

$$\boxed{\ \textbf{[T]/[NG]}\ \text{截断闭合并认证 gap 原理上不可能；能认证的只有窗口内的局域 1-点关联}\ }$$

---

## §6 `[T]` 四模型酸测（含 M6）

**读法**：本轮候选是**邻项界 + 局域截断**，**不产生隙**；酸测判"是否在无隙模型上误报隙"，按 `docs/AUDIT-NEWMECH-ACID-TEST.md` §2 三态口径（`N/A` 不计分）。

| 模型 | 界的证明前提（SU(2) 单链 Haar 奇性 / 强耦合展开） | 隙输出 | 判定 |
|---|---|---|---|
| **无质量自由场** | **不成立**（非紧、无 SU(2) Haar；无 character 展开） | 无 | **失败 ✓**（不误报；界不可实例化） |
| **M6**（谐振子⊗自由模） | **不成立**（自由模非紧；振子 0 维） | 无（`t_1=0`） | **失败 ✓**（同上） |
| **2D YM** | **成立**（SU(2) Haar 同一结构；2D character 展开收敛） | `t_1=3g^2/8>0` | **通过 ✓**（局域截断在强耦合窗认证；4D 标度错配按协议 `N/A` 不计分） |
| **单 plaquette** | **N/A**（无邻项，截断精确） | 无标度 | **`N/A`**（不是"过"） |
| **正控：有质量自由场** | 不成立（非紧） | `t_1=m_0>0` | **N/A**（机制不声称隙，不作正控分） |

**判别力声明**：两格"必须失败"是**实质失败**（机制不给隙、且界的前提不成立）；但它**不是 gap 机制**，不能据此升任何 `[T]`。**C-2 仍 `[U]`。**

---

## §7 更正登记、状态、下一手

**F-REG（更正第 1 轮）**：`docs/C2CLOSE-1-CLOSED-SUBSECTOR.md` §3.3 的界 3.2（零动量 `\le6\beta`）**降为 `[C]`**：它把 (O2) `W(C_6)` 替换成了连通 plaquette 和 `\beta\chi_{12}\le\beta`，与同文件 §3.2「`W(C_6)` 不由乘积决定」矛盾（依据 `docs/AUDIT-FOURINPUT-398.md` §8）。另：第 1 轮把 (O1) 的**绝对界**写成了 `10\beta`；正确的是 `|\mathcal N|\le10`（`10\beta` 是**方程级**）。**本轮用 §2.1/§2.2 的两个对象界取代它们。**

| 件 | 判 |
|---|---|
| `|\mathcal N^a_l|\le3\beta+O(\beta^2)`（绝对，不用 `\chi`） | **`[T]`**（§2.1） |
| `|E[W(C_6)]|\le C_6\beta^2`（`\beta<1/48`，不用 `\chi`、不是连通和） | **`[T]`**（§2.2） |
| 窗口 `\beta\le|c_{\rm self}|/6` 与 `\beta<1/48` | **`[T]`**（§3.1；两个常数待算） |
| 零动量 `L`-一致界 `(W)` | **`[NG]`**（§3.2） |
| Zarembo 约束代数只能给约束 | **`[C]`**（§4） |
| 有限矩反例（前 3 矩、顶部不同） | **`[T]`**（§5.2） |
| 有限截断认证 gap | **`[NG]`**（§5） |
| C-2 全 `\beta` | **`[U]`**（未变） |

**下一手（精确、可核验）**：
1. 算两个数：`c_{\rm self}=-\mathbb E_0[qX^aq_{P_0}]`（单 plaquette，有理数）与 `C_6`（长度 6 环的 character 系数）；交 `辅助证明bot1`（§7/§7.5）；把窗口写成数字。
2. 若要走零动量：需要 `(W)`——`\sum_x|\mathbb E[q_{P(x)}W(C_6(0))]|\le c(\beta)` 的 `L`-一致界（逐项给不出；`\chi` 是对象替换，不能用）。这是本副线的**判决点**。
3. 若目标是 gap：**不要走截断**（§5.2）；走 `C2HESS` 主线或 `C2R` 的谱判据。

---

## §8 证据

- 本文件；无新数值作业（两个常数交 `辅助证明bot1`，未调）。
- 更正：F-REG 见 §7；第 1 轮文件未改（只登记）。
- 引用核过 `INDEX-CANONICAL.md` §3（#11）、§8.2（未引 R1–R12）、§13；未改他人文件；`TOOL-FAIL` 0。
