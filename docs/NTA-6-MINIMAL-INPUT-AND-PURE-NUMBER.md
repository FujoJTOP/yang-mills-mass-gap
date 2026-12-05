# NTA-6 · 第五条输入的最小化、归一化更正、权重版的纯数残数

> goal `goal-77d839a8`（C-3b · NT-A：`(SW_{sc})` 的靶形与第五条输入）· 第 78 轮 · 2026-11-30
> 状态: `[T]`（§1 输入最小化记账、§2 归一化恒等式、§3 条件蕴含的代数、§4 反例）+ `[T]` 模 Ginibre（§2 引 `THEOREM-machine-closed.md` 的 `χ_L≤1`；按 `AUDIT-FOURINPUT-398` §9 现行记账记 `[C]`）+ `[C]`（`f_G` 的 `β`-常性，物理预期，**不作输入**）+ `[U]`（`(NT)`、`(SW_{sc})` 本身）
> 前置: `docs/ASSEMBLY-CLAY.md`（§3 步 4、§2.5）、`docs/NTA-1-NT-LOCK-SPECTRAL-WEIGHT.md`（§2 定义、§3.3–§3.5）、`docs/NTA-4-ALPHA-MATCHING-AND-SW-QUANTIFIER.md`（§1.2、§2.2–§2.4）、`docs/THEOREM-machine-closed.md`（`χ_L≤1`）、`docs/NTA-2-FALSIFICATION-REPAIR-AND-EXPLICIT-N.md`（§2.3 定理 C）、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md`
> **若本文件推翻了某结论**：不改等级、不动装配；登记三处（§0、§5）：① 第五条输入的最弱形是 `(NT)` 而非 `(SW_{sc})`；② `K(0)≤1` 只在强度归一成立（`K(0)=L^3χ_s`）；③ `NTA-2` 文件头仍把已撤回的「§2.1 尾界」记 `[T]`。
> 撤回台账核验: 已查 `INDEX-CANONICAL.md` §3（#13/#24/#25/#26/#31 等）与 §8.2（R11 极限次序）；不引已撤条目；禁 `-\log T` 拆分（`FORK4-R112` §2）；禁旧 8 条路线（矩型/求和规则作输入、`χ`、面积律、`-\log T`、正性/全序、全序列反演、秩界、单时间片）。
> **不宣称**: `(NT)`、`(SW_{sc})`、A、C-3b 均 `[U]`。本文件只交三条可核验句子 + 三处更正，不交证明。

---

## §0 三句

1. **输入最小化（`[T]` 记账）**：`ASSEMBLY-CLAY.md` §3 步 4 只把第五条输入用成 `(SW_{sc})⇒(NT)`，其条件句（同文件 L111–L114）只依赖 `c\,a\le m_L\le C\,a`。而 `(SW_{sc})` **严格强于** `(NT)`（`NTA-4` §2.4 的测度证人 `\nu=w\delta_{Ca}+(1-w)\delta_M`、`M>Ca`、`w\to0`：`(NT)` 成立而 `(SW_{sc})` 失败）。⇒ **第五条输入的最弱形 = `(NT)`**：
   $$(NT)\quad\exists C\ \exists\beta_0\ \forall\beta\ge\beta_0\ \exists L_0(\beta)\ \forall L\ge L_0(\beta)\ (L_0(\beta)\to\infty):\quad m_L(\beta)\le C\,a(\beta).$$
   `(SW_{sc})` 是它的一个**更强证书**，不是最小证书。（装配侧改动属 链装师；本文件只作依赖声明，不改他人文件。）
2. **归一化更正（`[T]` 恒等式）**：`NTA-1` §2 取 `Q_c=Q-\langle Q\rangle`、`Q=\sum_x q_P(x)`（**不除体积**）⇒ `K(0)=\mathrm{Var}(Q)=L^3\chi_s`，`\chi_s:=\sum_{y\in\Lambda^3}\mathrm{Cov}(q_P(0),q_P(0,y))`。机器闭包定理给的是 `\chi_L:=\mathrm{Var}(Q_{\mathbb Z^4})/L^4=\chi_4\le1`，**不是** `K(0)\le1`。强度版 `\chi_s\le\chi_4\le1`（逐点 `\mathrm{Cov}\ge0` 用 Ginibre）⇒ `NTA-4` §2.3 记 `[C]` 的「缺 `K(0)` 的 `\beta`-一致上界」是**归一化误读**，不是新输入。
3. **权重版的残数 = 一个纯数**：`w_1/L^3=(f_G^2/16)m_L^8`、`K(0)/L^3=\chi_s` ⇒
   $$\frac{w_1}{K(0)}=\frac{f_G^2}{16}\cdot\frac{m_L^8}{\chi_s},\qquad f_G:=\frac{4\,|\langle G_L|q_c|\Omega\rangle|}{m_L^4},$$
   其中 `G_L` 是有限体积 `K_Q` 的最轻态、`w_1:=\nu(\{m_L\})`。于是在 `(NT)` 与 `(I1)`（下界输入，`m_L\ge c_2a`）下
   $$\boxed{\ (SW_{sc})_{\alpha=8}\ \Longleftarrow\ (NT)\ \wedge\ (I1)\ \wedge\ \exists c_0>0:\ f_G\ge c_0,\qquad c=\frac{c_0^2c_2^8}{16\,C^8}\ }$$
   （窗口位移只改 `c`：`\nu([0,Ca])\ge c'K(0)(C'a)^8` 中 `C` 可用 `C\mapsto C'` 重标）。即：**权重版超出 `(NT)` 的全部内容 = 一个无量纲纯数有正下界**。反向不成立（§4）。

---

## §1 输入最小化：为什么 `(NT)` 就够

**`[T]` 命题 1.1.** 把 `ASSEMBLY-CLAY.md` §2.5 的第五条输入 `(SW_{sc})` 换成 `(NT)`（轨迹量词），其 §3 的六环与 §3 条件句**逐字不变**。
**证明.** 逐行核：§3 步 4 的本体是「`(SW_{sc})⇒m_L(\beta)\le Ca(\beta)`」；§3 条件句只用两半 `c_2a\le m_L\le Ca`；§2.5 的「若成立 ⇒ `(NT)` 升 `[T]`」只引 `(NT)`。故以 `(NT)` 作输入，全部推论不变。∎
**无循环.** `(NT)` 是上界半边、`I1` 是下界半边；方向相反、互不推出（`NTA-3` §4 的两个测度例）。⇒ 替换不制造循环。
**严格性.** `(SW_{sc})⇒(NT)` 是定理 B（`NTA-1` §3.4，轨迹域）；`(NT)\nRightarrow(SW_{sc})` 由 `NTA-4` §2.4 注 1 的证人测度给出。∎

**为什么这条有用**：靶从「谱测度下界（含 `c,\alpha,C` 三个自由常数）」缩成「质量上界（一个常数 `C`）」。并且 `(NT)` 恰是库内**唯一已有机制**（块化 + 强耦合标度恒等式，条件前提 `(M1)(M2)`）的目标形（`NTA-5-RANK-BOUND-KILLED-FINAL-INPUT.md` §5 ③）；该机制现存障碍是误差累积 `\sim10^3`（台账「块化评估」条，`[C]`），**与本文件无关、本文件不动它**。

---

## §2 归一化：`K(0)=L^3\chi_s`，`\chi_s\le\chi_4\le1`

**定义.** `Q_c=Q-\langle Q\rangle`、`Q=\sum_{x\in\Lambda^3}q_P(x)`（`NTA-1` §2）。`K(0)=\|Q_c\Omega\|^2=\mathrm{Var}(Q)`。

**`[T]` 命题 2.1（体积恒等式）.** `K(0)=L^3\chi_s`，`\chi_s:=\sum_{y\in\Lambda^3}\mathrm{Cov}(q_P(0),q_P(0,y))`。
**证明.** 平稳性：`\mathrm{Var}(Q)=\sum_{x,y}\mathrm{Cov}(q_P(x),q_P(y))=L^3\sum_{z}\mathrm{Cov}(q_P(0),q_P(z))`。∎

**`[T]` 命题 2.2（强度上界，模 Ginibre）.** `K(0)/L^3\le\chi_L\le1`（`\chi_L` 为 `THEOREM-machine-closed.md` §0 的 4D 强度 susceptibility）。
**证明.** 令 `Q_{\mathbb Z^4}` 为 4D 环面上全部 `L^4` 个格点的和（`L_t=L`）。`\mathrm{Var}(Q_{\mathbb Z^4})=\sum_{x,y\in\mathbb Z^4}\mathrm{Cov}\ \ge\ L_t\sum_{x,y\in\Lambda^3}\mathrm{Cov}=L_t\,K(0)`（逐点 `\mathrm{Cov}\ge0`，Ginibre；同时间片的项是子集）。故 `K(0)/L^3\le\mathrm{Var}(Q_{\mathbb Z^4})/L^4=\chi_L\le1`。∎
（`\chi_L\le1` 的唯一外部输入是 Ginibre 不等式（标准）；全库记账见 `AUDIT-FOURINPUT-398` §9，现记 `[C]`——**但它是库内既有资产，不是新输入**。）

**更正.** `NTA-1` (A2) 的 `K(0)\le1` 必须读成强度版（已在该文件加注）；`NTA-4` §2.3 可容许性式中的分母 `K(0)` 应写 `\chi_s`（否则 `c` 会带 `L^3`，失去 `\beta,L`-无关性——而 `\nu` 与 `K(0)` 同乘 `L^3`，`(SW_{sc})` 的 `c` 必须无量纲且体积无关）。`NTA-1` 定理 A 的 `K(0)\in(0,1)` 是归一选择，不受影响（强度读数下记 `\chi_s`）。

---

## §3 纯数充分条件

设 `(I1)`：`m_L\ge c_2a(\beta)`；`(NT)`：`m_L\le Ca(\beta)`；`f_G\ge c_0`。

1. 有限体积 `K_Q` 有限维 ⇒ `m_L\in\operatorname{supp}\nu` 是原子，`w_1:=\nu(\{m_L\})>0`；由 `m_L\le Ca` 得
   $$\nu([0,Ca])\ \ge\ w_1 .$$
2. 由 `NTA-4` §2.2（算符匹配：`q_c=-(a^4/4)\mathrm{tr}F^2+O(a^8)`、`\langle G|\mathrm{tr}F^2|\Omega\rangle=f_Gm_G^4`）与命题 2.1：
   $$w_1=L^3\frac{f_G^2}{16}m_L^8,\qquad K(0)=L^3\chi_s .$$
3. 代入 `f_G\ge c_0`、`m_L\ge c_2a`、`\chi_s\le1`：
   $$\nu([0,Ca])\ \ge\ L^3\frac{c_0^2}{16}(c_2a)^8\ \ge\ K(0)\,\frac{c_0^2c_2^8}{16C^8}\,(Ca)^8 .$$
4. 取 `c=\dfrac{c_0^2c_2^8}{16C^8}`，得 `(SW_{sc})`（`\alpha=8`，轨迹量词）。∎

**与定理 C 相容**：`(SW_{sc})⇒\lambda_{N+1}\ge e^{-6Ca}`、`N(\beta)=\lceil(\ln(2/\delta'))/\sqrt{Ca}\rceil=O(a^{-1/2}\ln(1/a))` 逐字不动（`NTA-2` §2.3）。**`f_G` 的定义是等式**（不是估计）：`f_G` 无量纲，且由 `NTA-4` §2.4 注 2，`\alpha=8` 只依赖 `q_c` 量纲 4、不依赖归一。`f_G` 趋于 `\beta`-常数是物理预期（`[C]`，**不作输入**）。

---

## §4 反向不成立 + 判别

- **`(SW_{sc})\nRightarrow f_G\ge c_0`**：取 `\nu=w_1\delta_{m_L}+W\delta_M`，`M\in(m_L,Ca]`、`w_1<c_0\,(K(0)/L^3)\,a^8`、`W` 足够大使 `\nu([0,Ca])\ge cK(0)(Ca)^8` ⇒ `(SW_{sc})` 成立而 `f_G` 低于门槛。⇒ 本文件只主张**充分**方向；`(SW_{sc})` 与「`(NT)+\ (f_G\ge c_0)`」不等价。
- **toron**：`K(0)=0`（`\nu\equiv0`）时 `w_1/K(0)` 无定义 ⇒ `K(0)>0` 前提保留（`NTA-1` §3.4）。
- **四模型**：自由场 / M6 记 `N/A`（`NTA-2` §3.3 原则：`m=0` 模型对上界无判别力）；`(F1)` 2D YM 的 `b_0=0` ⇒ 无 `a(\beta)`，本形式无从实例化（`NTA-3` §2.1）；单 plaquette `K_Q` 秩一、`\chi_s` 无定义 ⇒ 沉默。**新形式没有引入新的可解反例，故判别力不增；这一点如实记。**

---

## §5 更正登记 + F5 同步 + 证据

**更正（3 条）**
1. 第五条输入最弱形 = `(NT)`（§1）；装配改动属 链装师，本文件只作依赖声明。
2. `K(0)\le1` → 强度版 `\chi_s=K(0)/L^3\le\chi_4\le1`（§2）；`NTA-1` (A2)、`NTA-4` §2.3 已加注。
3. `NTA-2` 文件头仍把「§2.1 尾界」记 `[T]`，与第 73 轮撤回冲突 ⇒ 已改为「低能权上界（尾界读法已撤回）」。

**F5 同步（只改量词、不改等级）**：`NTA-2` L19、`NTA-3` L34/L38/L40、`NTA-5-RANK` L116/L120 的上界侧改为 `\exists\beta_0\forall\beta\ge\beta_0\exists L_0(\beta)\forall L\ge L_0(\beta)`；`NTA-1`/`NTA-4` 已在第 77 轮同步。不写「`\forall L` 已证为假」。

**文献扫（`AGENTS.md` §1 四项）**：`web_search` **OK**；检索式 4 条——"rigorous upper bound mass gap lattice Yang-Mills glueball" / "construction of lightest glueball state lattice gauge theory rigorous proof" / "spectral weight lower bound transfer matrix lattice gauge theory" / "Chatterjee Yang-Mills mass gap proof 2025"；返回 10 条来源；定理级相关仅 Chatterjee–Yakir `arXiv:2509.19176`（U(1) lattice Higgs 关联衰减，**方向是下界侧**，接不上），其余为预印本/门户，不引。`TOOL-FAIL` **0**。

**证据**：读 `docs/ASSEMBLY-CLAY.md`（156 行）、`docs/THEOREM-machine-closed.md`（90 行）、`docs/NTA-4-ALPHA-MATCHING-AND-SW-QUANTIFIER.md`（100 行）、`docs/NTA-1`（grep 命中 27 处）、`docs/NTA-2`（前 30 行）、`docs/NTA-3`（前 45 行）、`docs/NTA-5-RANK`（L100–L129）、`docs/NTA-5-SINGLE-TIME`（前 25 行）。**无数值作业**（未调 辅助证明bot1）；**未改他人文件**。

---

## §6 状态（逐条）

| 件 | 判 |
|---|---|
| §1 输入最小化（`(NT)` 足够；装配未改） | `[T]`（记账） |
| §2 `K(0)=L^3\chi_s`；`K(0)/L^3\le\chi_L\le1` | `[T]` / `[T]` 模 Ginibre（现行记账 `[C]`） |
| §3 `(SW_{sc})_8\Longleftarrow(NT)\wedge(I1)\wedge(f_G\ge c_0)` | `[T]`（给定 `NTA-4` §2.2 算符匹配） |
| `f_G` 的 `\beta`-常性 | `[C]`（物理预期，不作输入） |
| `f_G\ge c_0`；`(NT)`；`(SW_{sc})`；A；C-3b；Clay | `[U]` / `[U]` / `[U]` / `[U]` / `[U]` / 未证 |

**精确缺口（不进汇报）**：最小形 `(NT)` 是「质量在 `\Lambda` 尺度上」的上界半边；它与 `I1` 合起来才是（`I3f`）要的标度匹配。库内唯一能给 `(NT)` 的机制是块化 + 强耦合标度恒等式，现存误差累积障碍 `\sim10^3`（`[C]`，台账已记）。本文件不宣称 `(NT)`，也不把 `(NT)` 写成已由该机制得到。
