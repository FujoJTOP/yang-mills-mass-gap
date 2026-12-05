# NTA-1 · 机制 A：`K_Q` 上的 IR 过滤试验态族；缺口锁死为一条 IR 下界 `(A-in)`

> goal `goal-77d839a8`（C-3b · 阶段 2 · NT-A 并行开局）· 第 64 轮 · 2026-11-29
> 状态: `[U]`（A 未成；(NT) 未证）+ `[T]`（§1 机制骨架、§2 结构性等价、§4 酸测口径更正）
> 前置: `docs/GAMMA-3-NT-A-PREREQUISITES.md`、`docs/C3B-NT-TRIVIALITY-UPPER.md`、`docs/C3B-M3-UP-STRONG-COUPLING-ANCHOR.md`、`docs/AUDIT-C3B-INTERFACE.md`（I1–I8）、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md`、`docs/GAMMA-2-NECESSITY-ATTAINABILITY-I4.md`
> **不宣称**: (NT)、A、C-3b 均 `[U]`；本文件只交机制骨架 + 精确缺失步，**不宣称已证**。
> **窗口/必要性**（第二个任务的现行定稿）：点 `(γ*,−q)`、`β₀=β(a₀)`、次序 `lim_{a→0}lim_{L→∞}`、无 `ε`-窗口——见 `docs/GAMMA-3-NT-A-PREREQUISITES.md` §1，本轮不改。

---

## §0 三句

1. **机制一句话**：取**物理时间尺度的 IR 过滤态** `\varphi_t:=T^t\hat q\Omega`（`t` 待取 `\asymp 1/(Ca)`），它属于 `q` 的**循环子空间** `K_Q`；`RQ_T(\varphi_t)=K(2t+1)/K(2t)`，而 `RQ_T\le\lambda_*=e^{-m_L}`，故 **`m_L\le-\log\frac{K(2t+1)}{K(2t)}`**。方向正确（只有 `RQ` 的**下**界可用）。
2. **结构性事实（`[T]`）**：给定 `(UM)` 的极限测度存在，**(NT) ⟺ 连续极限非平凡**。所以 A 本质上不可能比"非平凡性"便宜；任何声称便宜的一轮构造，必是偷换了对象。
3. **缺口锁死**：A 要证的**唯一**新输入是
   $$\textbf{(A-in)}\quad \exists c>0\ \exists a_0\ \exists L(\cdot)\ \forall a\le a_0\ \forall L\ge L(a)\ \exists t_0(a)\le e^{\gamma^*\beta+O(1)}:\quad \frac{K(2t_0+1)}{K(2t_0)}\ \ge\ e^{-Ca}.$$
   它不是矩型、不是正性、不是 Poincaré（§3.2 检出法），也**不是**四条外部输入中的任何一条。

---

## §1 `[T]` 机制骨架（方向与对象都写死）

**对象**：`T=M_fKM_f` 自伴、`\succeq0`（C-1）。`\hat q` 为零动量 plaquette 算符，`K_Q:=\overline{\operatorname{span}\{T^n\hat q\Omega\}_{n\ge0}}\subseteq\Omega^\perp`（**`Q_c` 的循环子空间**，按 `AUDIT` 的口径；**不是** `\Omega^\perp` 全空间）。

**谱对象**：`\nu` 为 `\hat q\Omega` 在 `T` 下的谱测度，`K(t)=\int e^{-tE}d\nu=\sum_nw_n\lambda_n^t`（`CF430` §1）；`m_L:=\inf\operatorname{supp}\nu`；**`\lambda_*:=\max\operatorname{spec}(T|_{K_Q})=e^{-m_L}`**。

**引理 1.1（试验态 ⇒ RQ 的显式值，`[T]`）.** 对 `t\ge0`，`\varphi_t:=T^t\hat q\Omega\in K_Q` 且
$$RQ_T(\varphi_t)=\frac{\langle\hat q,T^{2t+1}\hat q\rangle}{\langle\hat q,T^{2t}\hat q\rangle}=\frac{K(2t+1)}{K(2t)}\qquad(\text{约定 }K(0)>0).$$
**证明**：`T` 自伴、`\langle T^tq,T T^tq\rangle=\langle q,T^{2t+1}q\rangle`、`\langle T^tq,T^tq\rangle=\langle q,T^{2t}q\rangle`。∎

**引理 1.2（方向，`[T]`）.** 对任意 `\psi\in K_Q`、`\psi\ne0`：`RQ_T(\psi)\le\lambda_*`。故
$$\boxed{\ \lambda_*\ \ge\ \frac{K(2t+1)}{K(2t)}\qquad\Longrightarrow\qquad m_L\ \le\ -\log\frac{K(2t+1)}{K(2t)}\quad\forall t\ge0\ }$$
**"写反即作废"**：若把 `RQ` 当成 `\lambda_*` 的上界，得到的是 `m_L` 的**下**界（C-2 那半边），不是 (NT)。

**引理 1.3（极限形式，`[T]`）.** `\lambda_*=\lim_{t\to\infty}\frac{K(2t+1)}{K(2t)}`（若 `\nu` 在底端有原子；否则 `\liminf` 给 `e^{-m_L}`）。
**证明要点**：谱分解后比值是 `e^{-E}` 在测度 `e^{-2tE}d\nu` 下的加权平均，`t\to\infty` 时集中到 `\inf\operatorname{supp}\nu`。∎

**⇒ (NT) 的等价形式（`[T]`）**：`m_L\le Ca` ⟺ `\lambda_*\ge e^{-Ca}` ⟺ **存在 `t`（可以很大）使 `K(2t+1)/K(2t)\ge e^{-Ca}`**。**`t` 的物理尺度是 `1/(Ca)`**——这就是 A 的全部难度所在。

---

## §2 `[T]` 结构性等价：(NT) ⟺ 连续极限非平凡（给定 `(UM)`）

**命题 2.1.** 设定 `(UM)` 的轨迹形极限测度存在（`ext-UV` 提供），且重正化两点函数在某个**固定物理距离** `x\ne0` 上有非零极限（非平凡性）。则 `\limsup_a m_L(\beta(a))/a(\beta(a))<\infty`，即 (NT)。
**证明**：若 `m_{\rm phys}(a)=m_L/a\to\infty`，则对任意固定物理距离 `x`，重正化关联 `\sim e^{-m_{\rm phys}|x|}\to0`，与"固定距离非零极限"矛盾。∎

**命题 2.2（反向，`[T]`）.** 若 (NT) 成立（`m_L\le Ca`）且 C-2 的 `m_L\ge c_2a` 成立，则 `m_{\rm phys}\in[c_2,C]` 有正有界极限 ⇒ 极限非平凡（至少 `q` 通道有谱权）。
**⇒ 结论**：**(NT) 与"非平凡"是同一句话的两面。** A 若想"从零造机制"，造的其实是**非平凡性证书**；它不可能比非平凡性便宜。**本文件据此把 A 的目标改写成 §3 的单条 IR 下界**，而不是假装有一个"独立机制"。

---

## §3 `[U]` 精确缺失步 `(A-in)`：为何不是旧路线

### §3.1 可核形式

$$\textbf{(A-in)}\quad \exists c>0\ \exists a_0\ \exists L(\cdot)\ \forall a\le a_0\ \forall L\ge L(a)\ \exists t_0(a)\le e^{\gamma^*\beta+O(1)}:\quad \frac{K(2t_0+1)}{K(2t_0)}\ \ge\ e^{-Ca}.$$
**等价**：`\nu([0,Ca])>0`（IR 谱权在物理尺度非零），或 `\lambda_*\ge e^{-Ca}`。
**量词**：`\exists t_0(a)` **在 `\forall L` 之后**（每个 `a` 可选自己的 `t_0`，但 `t_0\le e^{\gamma^*\beta+O(1)}` 与 `L` 无关）；`c`、`C` 与 `a,\beta,L` 无关。

### §3.2 为什么不是 11 条禁路（检出法逐条）

| 如果证明里出现… | 就踩了 |
|---|---|
| `\int E^{-p}d\nu`、`K(t)` 的矩、`\chi_L` 型求和 | 矩型/求和规则（`CF430` 定理 4.2） |
| 格序 / 单调耦合 / 格不等式 | FKG/Chebyshev（`CF425`） |
| `e^{{\rm osc}V}` | HS（`CF418`/`CF402`） |
| `c_\Lambda`、`c_{\rm cond}` | 区域/单点条件 Poincaré（`CF413`/`CF430` §5） |
| `e^{24\beta}`、`8(d-1)` 计数 | `CF402` |
| `(GD_1)`、K–P/B–Z、块化稳定性、`(C-2)_{rate}` | 四条外部输入（A 不得用） |
| `m_L`、`t_1`、`\lambda_*` 出现在假设侧 | I3 |
| 数值/QE | `AGENTS.md` §7 |

**`(A-in)` 是哪一类**：它是 `q` 通道谱测度在**物理能标**上的**单点下界**（一条 IR 质量陈述）。**不是矩**（矩只能给上界：`\inf\operatorname{supp}\le` 均值，均值是 `O(1)`）；**不是正性**（正性给非负、不给量级）；**不是 Poincaré**（后者给全谱隙）。

### §3.3 为什么两个已知 `[T]` 界夹不出它（诚实说明）

已知：`0\le K(t)\le 1/(t+1)`（`CF430` 定理 3.1）与 `\sum_tK(t)\le1`。两者都是**上界**；`(A-in)` 要**下界**，方向相反。**⇒ 不能靠这两个界"夹"出 `(A-in)`；它必须来自一个新输入，或者 A 判死。**

---

## §4 酸测（七条）+ **一条口径更正（重要，请审计采纳）**

### §4.0 更正：自由场/M6 的"必须失败"测试**不适用于 (NT)**

`(NT)` 是 `m` 的**上界**；自由无质量场上 `m=0`，`(NT)` **成立**（`0\le Ca`）——用自由场去判 `(NT)` 机制，会**误杀一个正确陈述**。**正确的说法**：`自由场/M6 必须失败`这条测试是针对**隙**（下界/全称）机制的；`(NT)` 只有与 C-2 的下界**配对**成"双侧"后，才在自由场上失败（自由场没有隙 ⇒ C-2 失败）。**⇒ 请 `链装师` 把 §4 的表按"配对"改口径**；否则 A 的机制会被错误判为 vacuous。

### §4.1 七条逐条

| # | 酸测 | A 的判定 |
|---|---|---|
| 1 | 自由场/M6（按 §4.0 配对口径） | 自由场 `K(t)` 多项式衰减 ⇒ `(A-in)` 的指数下界**成立**（因 `m=0`），机制给 `m\le Ca`——**真**；配对后 C-2 失败 ⇒ 整链在自由场失败 ✓ |
| 2 | 2D YM | 精确可解、`m>0` 且 `\asymp g\sqrt N`；机制的条件 `(A-in)` 成立（比值有正下界）⇒ 机制**不误报**：它只给 `m\le Ca_{2D}`，而 2D 无 4D 的 `2.6917` 标度 ⇒ 沉默 ✓ |
| 3 | 单 plaquette | `T` 秩一 ⇒ `K(t)=0\ (t\ge1)` ⇒ 比值无定义/零 ⇒ 机制**不产结论** ⇒ N/A ✓ |
| 4 | 反例族 `\nu^{(N)}`、`\nu_{\rm sharp}` | 底端趋 `0`/在 `0` ⇒ `(A-in)` 的指数下界**失败** ⇒ 机制在这些测度上**证明不了** (NT) ✓（不误报） |
| 5 | 平凡性自检（`S=0`/纯规范） | `K(t)=0\ (t\ge1)` ⇒ 机制沉默 ✓（机制不"证明"任何东西 ⇒ 非 vacuous） |
| 6 | 方向 | `RQ` 的**下**界 ⇒ `\lambda_*` 下界 ⇒ `m` 上界 ✓（引理 1.2） |
| 7 | 量词/可核 | `(A-in)` 带显式 `\exists t_0(a)\le e^{\gamma^*\beta+O(1)}`、`\forall L\ge L(a)`；输出是一条不等式 ✓ |

---

## §5 结论与下一手

1. **A 的一轮产出**：机制骨架 `[T]`（引理 1.1–1.3）+ 结构性等价 `[T]`（§2）+ **缺口 `(A-in)` `[U]`**。**A 未成**；(NT) 未证。
2. **A 不便宜**：由 §2，`(NT) ⟺ 非平凡`，故 `(A-in)` 就是非平凡性证书的精确形式；本文件把它从"造机制"降为"证一条 IR 下界"——这是**更诚实**的记账，不是进展的伪装。
3. **下一手（若继续 A）**：攻 `(A-in)` 的一个特例——`t_0` 取物理尺度、`x\ne0` 固定物理距离上的**下界**；但 §3.3 说明现有上界夹不出来，故必须先找到**新的 IR 输入**（这是 A 的真缺口，且**不是**四条外部输入中的任何一条）。
4. **状态**：`(A-in)` `[U]`；`(NT)` `[U]`；A `[U]`；C-3b `[U]`；Clay 未证。

---

## §6 证据与检索核验（`AGENTS.md` §1）

| # | 操作 | 状态 | 结果 |
|---|---|---|---|
| 1 | 写 `/workspace`…（本机 `docs/`）`GAMMA-3-…md` 前置读取 | OK | `GAMMA-3` §1/§3/§4 逐条对齐 |
| 2 | `read docs/C3B-NT-…md`、`docs/C3B-M3-UP-…md` | OK | 引理 1.1–1.3 与 §9.1/§11.0 相容（`K(1)=\langle q,Tq\rangle` 的更正已在 §1.1 用 `K(2t+1)/K(2t)` 的对称形式避免） |
| 3 | `pwsh` 文件计数 | OK | 见交付报告 |
| — | `TOOL-FAIL` | — | **0** |

**无数值作业**（未调 `辅助证明bot1`）；**未改他人文件**。
