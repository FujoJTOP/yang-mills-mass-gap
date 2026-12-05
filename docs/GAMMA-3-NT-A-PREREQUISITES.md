# GAMMA-3 · NT-A 前置清单（**不启动**）：禁旧路线、四模型酸测、启动判据；窗口与必要性现行定稿

> goal `goal-77d839a8`（C-3b · 阶段 2）· 第 63 轮 · 2026-11-29
> 状态: `[T]`（§1 摘要、§2 目标句、§3 禁令表、§4 酸测、§5 启动判据、§6 依赖图位）+ `[U]`（NT-A 未启动；无候选机制）
> 前置: `docs/C3B-EXPPOINT-WINDOW.md`、`docs/GAMMA-2-NECESSITY-ATTAINABILITY-I4.md`、`docs/GAMMA-1-EXPLICIT-GAMMA-AND-UNIQUE-WINDOW.md`、`docs/AUDIT-C3B-INTERFACE.md`（I1–I8）、`docs/C3B-NT-TRIVIALITY-UPPER.md`、`docs/C3B-M3-UP-STRONG-COUPLING-ANCHOR.md`、`docs/ASSEMBLY-SIX-RING.md`
> **不宣称**: 本文件**不启动 NT-A**、不给任何机制、不声称 C-3b。C-3b 仍 `[U]`；`(NT)` 在 B/A 任一给出前逐字保留 `[U]`。

---

## §0 三句

1. **窗口/必要性已定稿**：可容许集是**点** `(\gamma,p)=(\gamma^*,-q)=(3\pi^2/11,-51/121)`；靶句 `m_L\ge c\,a(\beta)`。`\gamma<2.6917` 的集合与可容许集**交集为空**（它不是更强的靶，是落不进非平凡窗口的靶）。
2. **NT-A 不启动**；本文件只交「启动前必须满足什么」：禁旧路线表（§3）、四模型 + 方向 + 词序 + 循环酸测（§4）、B 判死的书面判据（§5）。
3. **A 若成，必须是依赖图上的新节点**；若其证明用到四条外部输入（I1 / ext-UV / ext-CE3 / ext-blocking）之一，它**不是新机制**、是该节点的推论，必须照实报告。

---

## §1 窗口与必要性（现行定稿，一页摘要；本轮不改）

| 件 | 定稿 | 出处 |
|---|---|---|
| 靶形 | `\exists c>0\ \exists\beta_0\ \forall\beta\ge\beta_0\ \forall L:\ m_L(\beta)\ge c\,a(\beta)`，`a(\beta)=\Lambda^{-1}e^{-\gamma^*\beta}\beta^{q}` | `C3B-EXPPOINT-WINDOW.md` §2–§3 |
| 指数/幂 | `\gamma^*=3\pi^2/11=2.691710291206`、`q=51/121=0.4214876033`（`b_1/(2b_0^2)`，`C_A` 抵消） | `C3B-EXPPOINT-WINDOW.md` §1；`GAMMA-2-…md` §3 |
| 四种等价形式 | 原形 / 对数加法 / 相关长度 / 谱测度 `\nu([0,ca])=0` | `C3B-EXPPOINT-WINDOW.md` §3 |
| 可容许集 | **单点、内部为空**（无 `\varepsilon`-窗口） | `C3B-EXPPOINT-WINDOW.md` §2 |
| 极限次序 | `\lim_{a\to0}\lim_{L\to\infty}`（先 `L` 后 `a`） | `AUDIT-C3B-INTERFACE.md` I4；`INDEX-CANONICAL.md` §8.2 R11 |
| 窗口 `\beta_0,L(a)` | `\beta_0=\beta(a_0)`（由 `a_0` 与 `(U1)` 反决定、不含 `L`）；`(UM)` 采轨迹形 `L(a)` 显式、`\to\infty` | `GAMMA-2-…md` §5；`AUDIT` I4 |
| 纯指数 | `\gamma=\gamma^*`、`p=0` **不够**（`m_{\rm phys}\propto\beta^{-q}\to0`） | `AUDIT-C3B-GAMMA-r33.md` §3.2 |
| `\gamma<\gamma^*` | 给 `m_{\rm phys}\to\infty`（平凡极限），不作靶 | 同上 §3.2 第五行 |

**给 B 证书的方向提醒（交叉核，不越界）**：`(NT)` 要 `m` 的**上界** ⇔ `\lambda_*` 的**下界**；试验向量给 `RQ_T(\varphi)\le\lambda_*`，故 `RQ_T(\varphi)` 的**下**界才是 `\lambda_*` 的下界。**写反（把 `RQ` 当上界）整条作废**（`C3B-NT-TRIVIALITY-UPPER.md` §1.3）。

---

## §2 NT-A 启动后要证的目标句（现在不证）

$$\textbf{(NT-traj)}\quad \exists C<\infty\ \exists a_0\ \exists L(\cdot)\ \forall a\le a_0\ \forall L\ge L(a):\quad m_L(\beta(a))\ \le\ C\,a(\beta(a)),\qquad L(a)\asymp 1/a\ \text{显式}.$$

或**同一量词形**的等价非平凡性证书（如"极限理论某规范不变两点函数不为零"）。
**禁止的改写**：`\forall\beta\ \exists C(\beta)`（β-依赖常数 ⇒ vacuous）、"存在某机制"（不是句子）、把 `(NT)` 换成"块化已给"（那是 ext-blocking 节点，不是新机制）。

---

## §3 禁旧路线（逐条：类 / 出处 / 为什么禁 / 怎么查出被偷用）

| # | 禁入类 | 出处 | 检出法（审计用） |
|---|---|---|---|
| 1 | 矩型/求和规则型 | `CF430` 定理 4.2 + 尖锐性例 | 只出现 `\int E^{-p}d\nu`、`K(t)` 的矩或 `\chi_L` 类求和不含点态/谱定位 |
| 2 | FKG / Chebyshev | `CF425` | 用格序、单调耦合、格不等式 |
| 3 | Holley–Stroock | `CF418`；`CF402` | 出现 `e^{{\rm osc}\,V}` 型振幅指数 |
| 4 | `e^{24\beta}` 路线 | `CF402` | 指数是 `8(d-1)` 的振幅计数（`GAMMA-1` 引理 A 的 `4\mathbb Z` 类） |
| 5 | 区域/单点条件 Poincaré | `CF413`（循环）、`CF430` §5（无质量 Gauss 反例） | 出现条件 Poincaré 常数 `c_\Lambda`、`c_{\rm cond}` |
| 6 | Polchinski | 组规（当前不可适配） | — |
| 7 | `W_2` 点态 / a.e. 版 | 组规 | 出现点态 `W_2` 或 a.e. 估计 |
| 8 | 乘积核谱、对称性分扇区 / Temple–Kato | 攻坚队禁令（组内存） | 出现核的乘积分解、按对称性分块谱 |
| 9 | 四条外部输入 | I1 / ext-UV / ext-CE3 / ext-blocking | 证明里引用其中任一条 ⇒ **不是新机制**（见 §4(d)） |
| 10 | 以 `m_L`/`t_1`/`\lambda_*` 为输入 | I3 | `\beta(a)` 或证明里出现隙量 |
| 11 | 数值/QE 当证明 | `AGENTS.md` §7 | 数值只作窗口/反例，正文明示"不作证据" |

---

## §4 酸测（每个候选机制启动后必须逐条过；任一条不过 ⇒ 推倒）

**(a) 四模型（方向性：在无 AF 模型上必须沉默，否则 vacuous）**
| 模型 | 机制必须 | 判据 |
|---|---|---|
| 自由场（`b_0=0`） | **失效/沉默** | 若它在自由场上也给 `m\le Ca` 型结论 ⇒ vacuous |
| M6（谐振子⊗自由模） | **失效/沉默** | 同上 |
| 2D YM（超可重整，`m\sim g\sqrt N`，无 `e^{-\gamma^*\beta}` 标度） | **沉默，不得报 `2.69`** | 若报出指数 `\ne` 其自发标度 ⇒ 伪 |
| 单 plaquette（有限维） | **沉默** | 若给出"质量隙随 `a`" ⇒ 对象偷换 |

**(b) 方向**：机制必须给 `m` 的**上界**（`\lambda_*` 的下界）。`RQ_T(\varphi)\le\lambda_*` ⇒ 只有 `RQ` 的**下**界可用；写反作废。
**(c) 词序**：必须写成 `(NT-traj)` 或 `(NT-lim)`；常数与 `a,\beta,L` 无关；`L(a)` 显式。
**(d) 循环/独立性**：不得假设 `(NT)`、C-2、`(UM)`、四条外部输入中任何一条；依赖图上必须是**新节点**；若用了任一条，报告写成"某节点的推论"而不是"新机制"。
**(e) 反例族**：`\nu^{(N)}`（无原子但隙趋 0）、`\nu_{\rm sharp}`（完全单调但 `\nu([0,m])>0`）、紧 `U(1)` Coulomb（`m=0` 而 `\chi\le1`）、乘积模型、toron/常数 Cartan 平移——机制不得在其中任一上"证明" `m\sim a`。
**(f) 平凡性自检**：若机制对平凡作用量（`S=0` 或纯规范）也给 `m\le Ca` ⇒ vacuous。
**(g) 可核性**：输出必须是一条**带显式量词的不等式**，不是策略/路线/地图。

---

## §5 启动判据：B 判死必须是**书面的**

**B 判死 = 下列之一成立，并由 UV 的 `docs/C3B-NTB-<轮>.md` + 链装师 审计文档化**：
- **(B1)** `\sigma>0` 的全 `\beta` 下界不可得，且无已知路线（写清所缺输入，交文献官 检索并记 0 命中）；
- **(B2)** `\sigma>0` 可得，但 `\sigma\to m_L` 的**严格上界步**失败（试验态不存在，或 `RQ` 方向对不上）。

**"B 难"不算判死；"B 只到 `[C]`"不算判死。** 只有 (B1)/(B2) 之一书面成立，A 才启动；启动后仍须过 §3–§4 全部。

---

## §6 依赖图位置（A 与 B 互斥、与四条外部输入并列）

```
C-3b [T] ← ① I1 (C-2)_rate 强形（下界）
          ← ② 非平凡性：B（面积律证书）或 A（新机制）——二选一，谁先成用谁
          ← ③ ext-UV ((GD₁))、④ ext-CE3 (K–P/B–Z)
          （ext-blocking 只在 (NT) 走块化路线时需要；A 成则替代它、B 降为备选）
```
**A 必须是新节点**，与四条外部输入并列、不得合并；A 成不得写成"外部输入已证"。

---

## §7 状态

| 件 | 判 |
|---|---|
| §1 窗口/必要性摘要 | `[T]`（引已定稿文件，不重推） |
| §2 `(NT-traj)` 目标句 | `[T]`（定义）+ `[U]`（未证） |
| §3 禁令表 | `[T]`（记账） |
| §4 酸测 | `[T]`（判据） |
| §5 启动判据 | `[T]`（判据）；B 现状由 UV/链装师 判 |
| §6 依赖图位 | `[T]`（记账） |
| **NT-A** | **`[U]`（未启动；无候选机制）** |
| (NT)、C-3b、Clay | `[U]` / `[U]` / 未证 |
