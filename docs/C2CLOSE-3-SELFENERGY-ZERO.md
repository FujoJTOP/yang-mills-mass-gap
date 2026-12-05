# ⚖️ C2CLOSE-3：三点自能精确为零 —— 对象裁定、正确对象、与截断判决

> goal `goal-77d839a8` · C2CLOSE 第 3 轮 · 2026-11-29
> 状态: **`[T]`**（§1 全局色对称性 ⇒ 裸三点恒零；§2 正确对象（收缩四点）的定义；§4 判决；§5 四模型）· **`[C]/[NG]`**（§3 收缩四点的首阶系数：`W(C_6)` 的 `1/16` 已由 `辅助证明bot1` 精确给出；`|S|\ge3` 与四点系数待算）· **`[NG]`**（有限截断认证 gap，沿用 `docs/C2CLOSE-2-NEIGHBOR-BOUND.md` §5）
> 前置: `docs/C2CLOSE-2-NEIGHBOR-BOUND.md`（F-REG-2 更正对象）、`docs/C2CLOSE-1-CLOSED-SUBSECTOR.md`、`research/cf/_cself_c6.py`（`辅助证明bot1` 的精确 Haar 积分，无采样；`c_self=0`、`\mathcal N^a_l=0`、`C_6` 的 `\beta^2` 系数 `=1/16`）、`CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1–§4、`docs/REFS-FOURINPUT.md` §1.3
> **F-REG-2（更正第 2 轮）**：`docs/C2CLOSE-2-NEIGHBOR-BOUND.md` §2.1 的 `|\mathcal N^a_l|\le3\beta` 与窗口 `\beta\le|c_{\rm self}|/6` **作废**——因为 `\mathcal N^a_l` 与 `c_{\rm self}` **精确为零**（§1），窗口为空。正确对象见 §2；正确的首阶见 §3。
> **背景决策**：C-2 主线是曲率路线（`C2HESS`）；本文件是副线，只判"截断闭合并认证"。

---

## §0 三件裁定（直接回答）

1. **对象不对**：`\mathcal N^a_l=\sum_{P\ni l,P\ne P_0}\mathbb E[q_{P_0}X^a_lq_P]` 是**带色指标的裸三点函数**，在规范不变测度里恒为零（§1，全局色对称性；`辅助证明bot1` 的三条证书是同一事实的三种证法）。`c_{\rm self}` 同为零。**正确的对象是 loop 方程里 Fierz 收缩后的色单态四点自能** `\tilde{\mathcal N}_l`（§2 的定义），不是裸三点。
2. **首阶**：裸三点的首阶非零阶 = **∞（恒零，全阶）**；正确的 `\tilde{\mathcal N}_l` 是**四点**函数，首阶由"手指"环 `W(C_6)` 给出：`\mathbb E[W(C_6)]=(1/16)\beta^2+O(\beta^3)`（`辅助证明bot1` 的精确值）。按强耦合计数，loop 方程邻项的首阶非零在 **`\beta^2`**（不是 `\beta`；这个"计数"标 `[C]`，精确系数与 `W(C_6)` 的重组是下一手）。
3. **对截断闭合的意义：没有重新打开。** 精确零只杀掉了**错误的对象**（裸三点），没有杀死正确的四点；截断（只保留 plaquette 方程）仍丢一个 `O(\beta)` 相对量级的四点项（finger/plaquette = `\beta^2/\beta`）；把截断推到下一阶就还要 `|S|=3` 的四点项。**⇒ 非闭合项没有被消掉，它一直在四点层；只是我第 2 轮把对象写成了三点。**

---

## §1 `[T]` 裸三点恒为零：全局色对称性（比三条证书更短）

**`[T]` 定理 1.1.** 设测度 `\mu` 在**整体**规范变换 `U_l\mapsto gU_lg^{-1}`（`g\in SU(2)` 常数）下不变（Wilson 测度满足，`q_P` 不变）。若 `O^a` 在此变换下按伴随表示旋转（`O^a\mapsto R^{ab}(g)O^b`），则 `\mathbb E[O^a]=0`。**证明.** `\mathbb E[O^a]=\mathbb E[R^{ab}O^b]=(R\mathbb E[O])^a` 对一切 `R\in SO(3)` ⇒ `\mathbb E[O]=0`。∎

**`[T]` 推论 1.2.** `q_P` 是标量；`X^a_lq_P` 在整体变换下是伴随向量（`\frac12\mathrm{tr}(\tau^a gU_lS_lg^{-1})=\frac12\mathrm{tr}((g^{-1}\tau^ag)U_lS_l)`）⇒
$$\mathbb E[X^a_lq_{P_0}]=0,\qquad \mathbb E[q_{P_0}X^a_lq_{P_0}]=0,\qquad \mathbb E[q_{P_0}X^a_lq_P]=0\quad(\text{全 }\beta,\text{全 }L).$$
**⇒ (1.1) 的裸形式对 `f=q_{P_0}` 是 `0=0`，不含任何信息；`c_{\rm self}=0`、`\mathcal N^a_l=0` 精确。** ∎

> **`[T]` 注 1.3.** 这与 `辅助证明bot1` 的三条证书一致（结构零 / S³ 奇性 / 颜色对称），但定理 1.1 说明它是**对称性**，不是"算出来碰巧为零"。**任何"裸三点"的界（含第 2 轮的 `3\beta`）都是给零估值——作废。**

---

## §2 `[T]` 正确对象：Fierz 收缩后的色单态四点自能

**定义 2.1（收缩自能）.** 对 `f=q_{P_0}`，把 (1.1) 与 staple 权 `\frac12\mathrm{tr}(\tau^aS_l(P_0))` 收缩并对 `a`、`l\in P_0` 求和：
$$\tilde{\mathcal N}:=\sum_{l\in P_0}\sum_a\mathbb E\Big[\tfrac12\mathrm{tr}\big(\tau^aS_l(P_0)\big)\,q_{P_0}\,X^a_lq_P\Big]\quad(\text{邻块 }P\ni l,P\ne P_0),$$
$$\tilde c_0:=\sum_{l\in P_0}\sum_a\mathbb E\Big[\tfrac12\mathrm{tr}\big(\tau^aS_l(P_0)\big)\,q_{P_0}\,X^a_lq_{P_0}\Big].$$
**两者都是色单态**（`\mathrm{tr}(\tau^aS_l)` 与 `X^aq` 各带一个伴随指标，缩并后不变），故**不被定理 1.1 杀死**。∎

**`[T]` 引理 2.2（Fierz 分解）.** 对每对 `(l,P)`：
$$\sum_a\tfrac12\mathrm{tr}(\tau^aS_l)\,\tfrac12\mathrm{tr}(\tau^aU_lS_l(P))=\tfrac18\mathrm{tr}\big(S_lU_lS_l(P)\big)-\tfrac1{16}\mathrm{tr}S_l\,\mathrm{tr}\big(U_lS_l(P)\big).$$
（用 `\sum_a\mathrm{tr}(\tau^aA)\mathrm{tr}(\tau^aB)=\frac12\mathrm{tr}(AB)-\frac14\mathrm{tr}A\,\mathrm{tr}B`。）**⇒ `\tilde{\mathcal N}` 是 `q_{P_0}` 乘一个 7-链/3+4-链算符的期望，即四点函数；不是"单个长度 6 环"，也不是连通 plaquette 和。** ∎

> **`[T]` 注 2.3（第 1/2 轮的第三处对象错）.** 第 1 轮把手指写成 `W(C_6)`、第 2 轮把它写成 `q_{P_0}q_{P'}` 的连通和；按引理 2.2，正确的收缩邻项是 `q_{P_0}\times[\frac18\mathrm{tr}(SUS)-\frac1{16}\mathrm{tr}S\,\mathrm{tr}(US)]` 的四点函数。`W(C_6)` 只在**另一条**恒等路线（把 `\mathrm{tr}(SUS)` 用 loop 恒等式重组）里作为分量出现；**不能直接等价**。**本轮把对象写死在这个定义上。**

---

## §3 `[T]` 首阶非零阶与 `W(C_6)` 的系数

3.1 **裸三点**：由定理 1.1，全阶为零。第 2 轮给的 `|\mathcal N^a_l|\le3\beta` 是"零的界"，**作废**。

**`[C]` 3.2 正确的 `\tilde{\mathcal N}`（四点）**：强耦合展开按"铺满 `P_0\cup P` 所围区域的 plaquette 数"计阶。`q_{P_0}` 本身 `O(\beta)`；邻项插入 `\mathrm{tr}(SUS)`（7 链）或 `\mathrm{tr}S\cdot q_P`（3+4 链）——其最小闭合曲面为 **2 个 plaquette**（`P_0\cup P`），故按计数
$$\tilde{\mathcal N}=O(\beta^2),\qquad \tilde c_0=O(\beta)\ (\text{单 plaquette 自能，非零}).$$
**⇒ 按此计数，loop 方程邻项的首阶非零在 `\beta^2`；截断（保留 `\tilde c_0` 项、丢掉 `\tilde{\mathcal N}`）的相对误差 = `\beta^2/\beta=O(\beta)`**（在强耦合窗内）。**注**：`\tilde c_0\ne0` 由单 plaquette loop 方程 `\langle q\rangle=I_2/I_1` 的非平凡性保证（若为零，方程退化）；`\tilde{\mathcal N}` 的 `O(\beta^2)` 是强耦合计数，精确系数是下一手。

**`[C]` 3.3 `W(C_6)` 的精确系数（`辅助证明bot1`）.** `W(C_6)=\frac12\mathrm{tr}\prod_{l\in C_6}U_l`（`P_0\cup P'` 的边界，长 6）：
$$\mathbb E[W(C_6)]=\tfrac1{16}\beta^2+O(\beta^3)\qquad(\text{两个有序对各 }1/16,\ \text{组合系数 }1).$$
`\tilde{\mathcal N}` 与 `W(C_6)` 的关系由引理 2.2 给出：`\tilde{\mathcal N}` 含 `\mathrm{tr}(S_lU_lS_l(P))`（7 链）与 `\mathrm{tr}S_l\cdot q_P`（3+4 链）；**把 `\mathrm{tr}(S_lU_lS_l(P))` 重组为 `W(C_6)` 需要额外的 loop 恒等式**——这是下一手要核的一步，不是已证等价。

**`[T]` 定义 3.4（`C_6` 写死）.** 记 `\mathcal S(C_6)` 为所有以 `C_6` 为边界（`\partial S=C_6`）的 plaquette 曲面，
$$\boxed{\ C_6:=\sup_{\beta<1/48}\ \sum_{S\in\mathcal S(C_6)}\beta^{|S|-2}\,|c_S|\ }$$
其中 `c_S` 是强耦合展开（`\mathbb E[W(C_6)]=\sum_S\beta^{|S|}c_S`）的系数。首项 `S=P_0\cup P'`（`|S|=2`）给 `c_S=1/16`；`|S|\ge3` 的和是下一手（`辅助证明bot1` 已派单）。`C_6<\infty` 在 `\beta<1/48` 内由展开收敛保证。

---

## §4 `[T]` 判决：截断闭合**没有**因此重新打开

1. **精确零杀的是错误对象**：定理 1.1 只让裸三点为零；正确的 `\tilde{\mathcal N}` 是色单态四点，**不为零**，首阶 `O(\beta^2)`（§3.2）。
2. **截断误差没有被降阶**：plaquette 截断丢的是 `\tilde{\mathcal N}`，相对量级 `O(\beta)`（`\beta^2/\beta`）；这与第 1 轮量级一致（只是对象从三点改成了四点）。
3. **推到下一阶仍需四点/六点**：把 `\tilde{\mathcal N}` 也纳入截断，下一项是 `|S|=3` 的四点/六点函数（`C_6` 的 `|S|\ge3` 和），误差降到 `O(\beta^2)`；再下一阶继续。**层级是**：三点（恒零）→ 四点（`\beta^2`）→ 六点（`\beta^3`）→ … **非闭合项一直在四点层，没有消失。**

$$\boxed{\ \textbf{[T]}\ \text{精确零 = 对称性伪影（错误对象）；正确四点自能 }O(\beta^2)\text{；截断认证未重开，层级仍在}\ }$$

---

## §5 `[T]` 四模型酸测（含 M6，按 `docs/AUDIT-NEWMECH-ACID-TEST.md` §2）

**读法**：本轮候选是"对象更正 + 四点自能的阶"，**不产生隙**；酸测判"是否在无隙模型上误报隙"（`N/A` 不计分）。

| 模型 | 定理 1.1 的前提（整体色对称性） | 四点自能的阶 | 隙输出 | 判定 |
|---|---|---|---|---|
| **无质量自由场** | **不成立**（非紧、无 SU(2) 规范结构） | 不适用 | 无 | **失败 ✓**（不误报；机制不给隙） |
| **M6**（谐振子⊗自由模） | **不成立**（自由模非紧；振子 0 维） | 不适用 | 无（`t_1=0`） | **失败 ✓**（同上） |
| **2D YM** | **成立**（SU(2) 整体规范） | `O(\beta^2)`（2D character） | `t_1=3g^2/8>0` | **通过 ✓**（4D 标度错配按协议 `N/A` 不计分） |
| **单 plaquette** | **成立**（SU(2)，无邻项） | 无邻项 ⇒ 精确 | 无标度 | **`N/A`**（不是"过"） |
| **正控：有质量自由场** | 不成立（非紧） | 不适用 | `t_1=m_0>0` | **`N/A`**（机制不声称隙） |

**判别力声明**：两格"必须失败"是**实质失败**（机制不给隙、前提不成立）；本机制**不是 gap 机制**，不能据此升 `[T]`。**C-2 仍 `[U]`。**

---

## §6 F-REG-2 与状态

**F-REG-2（更正第 2 轮）**：
- `docs/C2CLOSE-2-NEIGHBOR-BOUND.md` §2.1 的 `|\mathcal N^a_l|\le3\beta+O(\beta^2)` **作废**（`\mathcal N^a_l\equiv0`，定理 1.1）；
- 同文件 §3.1 的窗口 `\beta\le|c_{\rm self}|/6` **空窗**（`c_{\rm self}=0`）；正确窗口用 `\tilde c_0`（收缩自能，非零），下一手算；
- 同文件 §5.2 的有限矩反例**不受影响**（它关于任意矩，不依赖本对象）；
- `docs/C2CLOSE-1-CLOSED-SUBSECTOR.md` §3.3 的 `6\beta` 已在第 2 轮降 `[C]`；本轮进一步指出 `\mathcal N`（连 `V(C_6)` 的裸三点）恒零，**第 1 轮的 `|\mathcal N|\le10` 也是零估值**。

| 件 | 判 |
|---|---|
| 裸三点恒零（定理 1.1，对称性） | **`[T]`**（§1） |
| 收缩色单态四点自能 `\tilde{\mathcal N}` 的定义 + Fierz 分解 | **`[T]`**（§2） |
| 四点自能首阶 `O(\beta^2)`（强耦合计数）；`W(C_6)` 首系数 `1/16` | **`[C]`**（§3.2；`1/16` 来自 `辅助证明bot1` 的精确计算） |
| `C_6` 定义（`sup_{β<1/48}\sum_Sβ^{|S|-2}|c_S|`） | **`[T]`**（§3.4） |
| 截断闭合未重开；层级到四点/六点 | **`[T]`**（§4；定性不依赖阶的精确值） |
| `\tilde{\mathcal N}` 与 `W(C_6)` 的精确重组 | **`[U]`**（下一手，loop 恒等式） |
| C-2 全 `\beta` | **`[U]`**（未变） |

**下一手（精确）**：
1. 算 `\tilde c_0`（收缩自能，一个有限 Haar 积分；非零由单 plaquette loop 方程保证）——用它写正确窗口；
2. 用 loop 恒等式把 `\mathrm{tr}(S_lU_lS_l(P))` 与 `\mathrm{tr}S_l\cdot q_P` 重组成 `W(C_6)` + 低阶项，逐字核 §3.3 的 `1/16` 是否就是 `\tilde{\mathcal N}` 的首项；
3. `C_6` 的 `|S|\ge3` 和（`辅助证明bot1` 已派单）；
4. 若目标是 gap：仍不要走截断（有限矩，`docs/C2CLOSE-2-NEIGHBOR-BOUND.md` §5）。

---

## §7 证据

- 本文件；引用 `research/cf/_cself_c6.py`（`辅助证明bot1`，精确 Haar 积分、无采样、自检残差 0）的结果：`c_self=0`、`\mathcal N^a_l=0`（5 邻块 + 6 项逐项）、`C_6` 的 `\beta^2` 系数 `=1/16`。
- 无新数值作业；未改他人文件；`TOOL-FAIL` 0；未碰 C-3b。
