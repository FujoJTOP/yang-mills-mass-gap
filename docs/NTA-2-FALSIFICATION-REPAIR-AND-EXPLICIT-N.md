# NTA-2：(SW) 的判定 —— `∀ε` 形**已被 `[T]` 证伪**；修正为单尺度 `(SW@)`；`(SW@) ⟹ 显式 N(β)=O(a^{−1/2}\ln(1/a))` 的增长下界（定理 C）

> goal `goal-77d839a8`（NT-A · 第 2 轮）· 2026-11-29
> 状态: `[T]`（§1.1 证伪、§1.3 独立性、§2.1 低能权上界（第 73 轮已撤回“尾界”读法）、§2.3 定理 C 全部证明、§3 判别）+ `[U]`（`(SW@)` 本身）
> 前置: `docs/NTA-1-NT-LOCK-SPECTRAL-WEIGHT.md`、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md`、`docs/C3B-NT-TRIVIALITY-UPPER.md`、`docs/C3B-NTB-r2.md`、`docs/C2RIGID-1.md`、`docs/GAMMA-1-EXPLICIT-GAMMA-AND-UNIQUE-WINDOW.md`、`docs/CF407-DOBRUSHIN-2-15.md`（经 `ASSEMBLY-SIX-RING.md` §4 转引）
> **更正登记（本轮三条，全部影响靶）**：
> ① `(SW)` 的 `∀ε∈(0,1]` 形**为假**（有限 `L` 的 `m_L>0`，§1.1）⇒ 修正为**单尺度** `(SW@)`（§1.3）。`(SW)⇒(NT)` 的证明只用到 `ε=Ca`，故归约不变。
> ② 上一轮 §3.5 的三个缺件在**本轮被合并成一条**：`(SW@)` 本身。`(i)` 可由"带区"技巧消去（§2.2），`(ii)` 是 `[T]`（§2.1），`(iii)` 本轮**证完**（§2.3）。
> ③ 上一轮 `[C]` 的度估计 `N≍a^{−1/2}\ln(1/a)` **升 `[T]`**（§2.3，常数显式给出，未用 Zolotarev/两区间）。
> 撤回台账核验: 已查 `INDEX-CANONICAL.md` §3（#24/#25/#26/#31）、§8.2（R1–R12）、§13；不引用。不用 `−log T` 拆分（`FORK4-R112` §2 `[T]`）；禁旧路线（矩型/求和规则作输入、FKG/Chebyshev、HS、区域/单点条件 Poincaré、`CF402` 的 `e^{24β}`、Polchinski、`W₂`）。
> 边界: 不碰 C-2 两形状、不碰装配、不跑数值（协议交 辅助证明bot1）。

---

## §0 四句

1. **`[T]` 判定（Task 1）：`(SW)` 的 `∀ε` 形不可证 —— 它已被证伪。** 有限 `L` 时 `m_L>0`（`T` 紧 + PF + 第二特征值 `<1`），故 `ν([0,m_L/2])=0 < cK(0)(m_L/2)^α`：`(SW)` 在每个有限 `L` 上失败；强耦合 `β<1/9` 的 `L`-一致下界把它变成**区间内的证伪**。
2. **`[T]` 修正（唯一保持归约的修法）**：把 `∀ε∈(0,1]` 换成**单尺度** `ε=Ca(β)`：
   $$(SW@)\quad \exists\alpha>0\ \exists c>0\ \exists\beta_0\ \forall\beta\ge\beta_0\ \exists L_0(\beta)\ \forall L\ge L_0(\beta)\ (L_0(\beta)\to\infty):\quad K(0)>0\ \text{且}\ \nu_{\beta,L}([0,Ca(\beta)])\ \ge\ cK(0)(Ca(\beta))^{\alpha}.$$
   `(SW@)⇒(NT)` 与上一轮**逐字相同**。`(SW@)` 与 `[T]` 谱资产**独立**（单原子满足全部资产、违反它；幂律族两者都满足，§1.3）。
3. **`[T]` 三个缺件合并为一条（Task 2）**：选 `(iii)` 做定量。(ii) **原写法 `ν([Aε,∞))≤e^{1+Aε}Aε` 方向反、已撤回**——Chernoff 只给低能权上界（§2.1），对 `(SW_{sc})` 无帮助；(i) 由"带区 `(1−x)≤2ε`"消去（§2.2）；(iii) 用**单区间 Chebyshev** 证完：
   $$\textbf{定理 C}\quad (SW@)\ \Longrightarrow\ \lambda_{N+1}\ \ge\ e^{-6Ca},\quad N(\beta)=\Big\lceil\frac{\ln(2/\delta')}{\sqrt{Ca}}\Big\rceil,\ \ \delta'=\sqrt{c}\,(Ca)^{(1+\alpha)/2}.$$
   即 `m_L≤6Ca`，`(NT)` 取 `6C`（写法按 `∀C'>C`）。**`N(β)≍a^{−1/2}\ln(1/a)`（上一轮 `[C]` 升 `[T]`）。**
4. **`[T]` 判别（Task 3）**：`(SW@)` 在 `(F1)` 2D YM/单格点、`(F2)` toron 通道上**都正确拒绝**（§3）。四模型对 NT 侧仍记 `N/A`；`(F1)(F2)` 更有判别力的原因写成一条一般原则（§3.3）：**上界型陈述只能被"上界为假"或"对象为空"的模型否证，`m=0` 模型永远不能。**

---

## §1 Task 1：`(SW)` 的判定 —— 可证伪，且已证伪

### §1.1 `[T]` 证伪：有限 `L` 的 `m_L>0`

**`[T]`（三条现有事实）.**（a）`T=M_f\mathcal KM_f` 的核连续、构型空间紧 ⇒ `T` 是 Hilbert–Schmidt ⇒ **紧**（`C2RIGID-1.md` §1）；(b) PF/Krein–Rutman ⇒ `1=λ_0` 单重、`Ω>0`（同文件 §1）；(c) 紧 + 单重 ⇒ 其余谱只有 `0` 为聚点 ⇒ `λ_*<1`。

⇒ **`m_L=−\lnλ_*>0` 对每个有限 `L`**。于是对 `\varepsilon<m_L`：`ν([0,\varepsilon])=0`，而 `cK(0)\varepsilon^\alpha>0`（`K(0)=\mathrm{Var}_ν>0`，因 `q_P` 非常数）。**⇒ `(SW)` 在每个有限 `L` 上失败。**

**强耦合区（`[T]`，`L`-一致）**：`β<1/9` 有 `m_L≥c_0>0`（`CF407`，`N_{adj}=18`，经 `ASSEMBLY-SIX-RING.md` §4 转引；SZZ `β<1/48`）⇒ 对 `\varepsilon<c_0`、**所有 `L`**、所有 `c,\alpha`，`(SW)` 失败。**⇒ 不是"目前证不出"，是"字面为假"。**

**（与 `[T]` 资产的关系，答 Chief 的问法）**：单原子测度**违反** `(SW)`（`ε<M` 时 `ν([0,\varepsilon])=0`），而单原子**满足全部 `[T]` 谱资产**（`NTA-1` 定理 A）。⇒ 不是"`(SW)` 被某条 `[T]` 排除"，而是 **`(SW)` 排除单原子、而 `[T]` 资产排除不了单原子**：两边互不约束。真正的证伪来自**测度本身**（§1.1 的 `m_L>0`），不是来自矩。

### §1.2 `(SW)` 的最优可行集边界（`[T]`）

在 `(A1)–(A5)` 下，`\inf\{\nu([0,\varepsilon]):\nu\ \text{可行}\}=0` 对每个 `\varepsilon>0`（取 `ν_M`，`M>\varepsilon`）。⇒ **由 `[T]` 资产能推出的低能权下界是 `0`（平凡边界）**；`(SW)` 的任何正下界都不在 `[T]` 的推论里。

### §1.3 `[T]` 相容性：幂律族 —— `(SW)` 不被 `[T]` 排除

取 `d\nu_\alpha=K(0)(\alpha+1)E^{\alpha}dE` 于 `[0,1]`（`\alpha>1`、`K(0)` 充分小）。则 `\nu_\alpha([0,\varepsilon])=K(0)\varepsilon^{\alpha+1}`（即 `(SW)` 成立，`c=1`、指数 `\alpha+1`），且 `K(t)=K(0)(\alpha+1)\int_0^1e^{-tE}E^\alpha dE\lesssim K(0)t^{-(\alpha+1)/2}` ⇒ `(A1)(A3)(A4)` 成立（`\alpha>1` 时 `\Sigma_tK(t)` 收敛，取 `K(0)` 小）；`(A2)(A5)` 显然。⇒ **`(SW)` 与 `[T]` 资产相容**（存在同时满足的测度），故不是被 `[T]` 排除的空句；但也**不由** `[T]` 推出（`ν_M` 反例）。

**⇒ 判定：`(SW)` 是独立于 `[T]` 资产的陈述，且在 `∀ε` 形上为假；唯一保持归约的修正是单尺度 `(SW@)`。**

### §1.4 修正后的靶 `(SW@)`，以及为什么归约不变

`NTA-1` 定理 B 的证明只用 `\varepsilon=Ca(\beta)` 这一个点：`ν([0,Ca])≥cK(0)(Ca)^\alpha>0` ⇒ `\exists m≤Ca` 在 `\operatorname{supp}\nu` 中 ⇒ `m_L≤Ca`。⇒ **`(SW)⇒(NT)` 与 `(SW@)⇒(NT)` 是同一个证明**，修正只去掉"对小 `ε` 也为真"的多余要求（那部分已被 §1.1 证伪）。**`K(0)>0` 保留**（§3.2 是它唯一的防线）。

---

## §2 Task 2：三个缺件合并为一条 —— 定理 C（显式 `N(\beta)`）

**选 `(iii)` 做定量**（上一轮标 `[C]`，本轮升 `[T]`）。先给 (ii)(i) 两条短引理，它们是定理 C 的零件。

### §2.1 (ii) 尾界：**方向更正** —— Chernoff 只给低能权的**上**界（尾界不成立）

**（本轮更正：原写法方向反，作废。）** 原 §2.1 写 `\nu([A\varepsilon,\infty))\le e^{tA\varepsilon}K(t)` —— **不成立**：`E\ge A\varepsilon` 时 `e^{-tE}\le e^{-tA\varepsilon}`，Chernoff 只能给**低能权**的上界：
$$\boxed{\ \nu([0,A\varepsilon])\ \le\ e^{tA\varepsilon}K(t)\ \le\ e^{tA\varepsilon}/(t+1)\ }$$
（在 `[0,A\varepsilon]` 上 `1\le e^{tA\varepsilon}e^{-tE}`。）取 `t=\lceil1/(A\varepsilon)\rceil`：`tA\varepsilon\le1+A\varepsilon`、`t+1\ge1/(A\varepsilon)`，故
$$\nu([0,A\varepsilon])\ \le\ \frac{e^{1+A\varepsilon}A\varepsilon}{1+A\varepsilon}\ \le\ e^2A\varepsilon .$$
**⇒ 正确结论**：`(ii)` **不是** `[T]` 缺口件、也**不能"消去"**——它是**低能权的上界**（与 `(SW_{sc})` 方向相反、与 ④ 同型）；**尾界 `\nu([A\varepsilon,\infty))\le r(A)` 没有 `[T]` 来源**（尾质量的上界需要低能权的**下**界 = 靶本身）。**定理 C 不依赖本小节**（其证明只用 `(SW_{sc})` 与 Chebyshev 多项式），故定理 C 与"唯一输入 = `(SW_{sc})`"两结论**不受影响**。

### §2.2 `[T]` (i) 可消去：带区技巧

GEV 证明中低能区的贡献自动 `\le\varepsilon\int_{low}|P|^2d\nu`（因 `E\le\varepsilon` ⇒ `1-e^{-E}\le\varepsilon`）。**带区** `E\in(\varepsilon,2\varepsilon]` 有 `1-e^{-E}\le2\varepsilon` ⇒ 其贡献 `\le2\varepsilon\,D_{band}`。⇒ **不需要"质量移进半尺度"**：把 `[0,\varepsilon]` 换成 `[0,2\varepsilon]` 的划分即可（这正是上一轮 `(i)` 的多余处）。

### §2.3 `[T]` 定理 C：(SW@) ⟹ 显式 `N(\beta)` 的增长下界

设 `(SW@)` 成立，记 `\varepsilon:=Ca(\beta)\in(0,1/4]`、`w:=\nu([0,\varepsilon])\ge cK(0)\varepsilon^\alpha`、`\delta':=\sqrt{w\varepsilon/K(0)}\ge\sqrt{c}\,\varepsilon^{(1+\alpha)/2}`。

**构造.** 取 Chebyshev `T_N`（`N\ge1`）与
$$P(x):=\frac{T_N\!\big(\frac{2x}{1-2\varepsilon}-1\big)}{T_N\!\big(\frac{2}{1-2\varepsilon}-1\big)}=:\frac{T_N(\cdot)}{\Theta}.$$
**多项式事实（标准）：** 对 `\varepsilon\le1/4`，`T_N(1+2\varepsilon)=\cosh(N\arccosh(1+2\varepsilon))\ge \tfrac12e^{N\sqrt{\varepsilon}}`（用 `\arccosh(1+2\varepsilon)\ge\sqrt{2\ln(1+2\varepsilon)}\ge\sqrt{\varepsilon}`）；且 `|T_N(y)|\le1` 于 `y\in[-1,1]`、`T_N(y)\ge1` 于 `y\ge1`。

**三点取值.**（用 `\Theta=T_N(2/(1-2\varepsilon)-1)=T_N(1+O(\varepsilon))`）
- `x\in[1-\varepsilon,1]`（即 `E\le\varepsilon`）：`|P|\ge T_N(1+2\varepsilon)/\Theta=:m_{low}`；
- `x\in[1-2\varepsilon,1-\varepsilon]`（带区 `E\in[\varepsilon,2\varepsilon]`）：`|P|\in[1/\Theta,m_{low}]`；
- `x\in[0,1-2\varepsilon]`（`E\ge2\varepsilon`）：`|P|\le1/\Theta`。

**比值.** `\max\nolimits_{high}|P|/\min\nolimits_{low}|P| = 1/T_N(1+2\varepsilon)`。取
$$\boxed{\ N(\beta)=\Big\lceil\frac{\ln(2/\delta')}{\sqrt{\varepsilon}}\Big\rceil=\Big\lceil\frac{\ln2-\tfrac12\ln c+\tfrac{1+\alpha}{2}\ln\frac{1}{\varepsilon}}{\sqrt{\varepsilon}}\Big\rceil\ }$$
则 `T_N(1+2\varepsilon)\ge1/\delta'`。

**估计.** 记 `D_A=\int_A|P|^2d\nu`，
$$\mu(P)=\frac{\int(1-x)|P|^2d\nu}{\int|P|^2d\nu}\ \le\ \frac{\varepsilon D_{low}+2\varepsilon D_{band}+\Theta^{-2}K(0)}{D_{low}}\ \le\ 2\varepsilon+\frac{K(0)}{wT_N(1+2\varepsilon)^2}\ \le\ 2\varepsilon+\frac{\varepsilon}{4}.$$
（用 §2.1 不需要；`D_{low}\ge m_{low}^2w`。）⇒ **`1-\lambda_{N+1}\le\mu(P)\le3\varepsilon`** ⇒ `\lambda_{N+1}\ge 1-3\varepsilon\ge e^{-6\varepsilon}`（`\varepsilon\le1/6`）⇒ `m_L\le6Ca`。∎

**推论 C1（`[T]`）.** `(SW@)⇒(NT)` 且**显式** `N(\beta)=\lceil(\ln2-\frac12\ln c+\frac{1+\alpha}{2}\ln\frac{1}{Ca})/\sqrt{Ca}\rceil=O(a^{-1/2}\ln(1/a))`。**上一轮 `[C]` 的度估计成立，且不需要 Zolotarev/两区间**（单区间 `T_N` 的 `T_N(1+2\varepsilon)/\Theta` 比值足够；上一轮担心的"两区间"是把 `\max_{low}` 误当成约束，实际只约束 `\min_{low}`）。
**推论 C2（`[T]`）.** 有限 `N` 的 `\lambda_{N}<λ_*` 严格性不构成障碍：结论按 `∀C'>C` 写（这里 `C'=6C`）。

### §2.4 本轮把上一轮的三个缺件合并成**一条**

| 上一轮缺件 | 本轮结论 |
|---|---|
| (i) 质量移进半尺度 | **可消去**（§2.2，`[T]`） |
| (ii) 尾界 | **撤回**（原写法方向反；Chernoff 只给低能权**上**界，§2.1；对靶无帮助） |
| (iii) 度估计 | **证完**（§2.3 定理 C，`[T]`，常数显式） |
| **合计** | **唯一新输入 = `(SW@)`**（单尺度、`K(0)>0`、`c,\alpha` 与 `\beta,L` 无关） |

---

## §3 Task 3：两个可解反例的压测（硬要求）

### §3.1 `(F1)` 2D YM / 单格点：**率反例**

精确解 `m=-\ln(I_1/I_0)=g^2/8(1+o(1))=1/(2\beta)(1+o(1))`（`[C]`，标准；单格点同）。而 `e^{-2.6917\beta}`：`1/(2\beta)\gg e^{-2.6917\beta}` ⇒ **任何自行产出 4D 率式 `m≤Ce^{-c\beta}`（`c=2.6917`）的机制在 2D 上产假命题**。
**`(SW@)` 的读数：正确拒绝。** 它**消费** `a(\beta)`（Kuratowski：`(SW@)` 的 `\varepsilon` 由 `a(\beta)` 指定），不派生率；2D 无 `a(\beta)` ⇒ 不产出 4D 率式。若把 `\varepsilon` 换成 2D 的自然尺度 `g^2`，结论 `m≤Cg^2` 是**真**的（`C=1/8`）——这恰好说明机制是"尺度参数化"的、不是"率无关"的。

### §3.2 `(F2)` toron 通道：**对象反例**

`q_P` 对 toron 不敏感（`[T]`，`CF44`/`CF74`，经 `C3B-NT-TRIVIALITY-UPPER.md` §1.2 转引）⇒ 换成 toron 通道算符时 `ν\equiv0`、`K(0)=0`、`m_L=+\infty`。
**`(SW@)` 的读数：正确拒绝，当且仅当 `K(0)>0` 写在假设里。** 若删掉 `K(0)>0`，`(SW@)` 变成 `0\ge c\cdot0\cdot(\cdot)=0`（真）⇒ 机制会"证明" `m_L≤Ca`（假）。**⇒ `K(0)>0` 不是装饰，是 (F2) 的唯一防线。** 本文件 §0/§1.3/§2.3 全程保留该条。

### §3.3 为什么 `(F1)(F2)` 比四模型更有判别力（一般原则，保留记录）

**`[T]` 原则.** 对上界型陈述 `m_L≤Ca`：任何 `m=0` 的模型**自动满足**它 ⇒ **四模型（自由场/M6）对 NT 侧无判别力**（`N/A` 记录保留）。判别力只能来自：
$$\text{(F1)}\ m\ \textbf{比声称的尺度更大}\quad\text{或}\quad\text{(F2)}\ \textbf{对象为空}.$$
`(F1)` 检验"率的来源"（率必须从 `a(\beta)` 进，不能由一般结构产出）；`(F2)` 检验"对象非空"（`K(0)>0`）。这两类都是**可解反例**，且它们的反例是**真值为假**、不是"不适用"。⇒ `(F1)(F2)` 是 NT 侧的**对偶酸测**，四模型是 C-2 侧的；两者不可互换。

---

## §4 状态与下一手

| 件 | 判 |
|---|---|
| `(SW)` 的 `∀ε` 形被有限 `L` 的 `m_L>0` 证伪 | **`[T]`** |
| `(SW)` 与 `[T]` 资产独立（单原子/幂律族两侧） | **`[T]`** |
| `(SW@)`（单尺度、`K(0)>0`）；`(SW@)⇒(NT)` | **`[T]`（定理 B） / `[T]`（归约）** |
| (ii) 尾界 | **撤回**（方向反；只给低能权上界，§2.1） |
| (i) 可消去（带区） | **`[T]`** |
| (iii) 定理 C：显式 `N=O(a^{-1/2}\ln(1/a))`、`m_L≤6Ca` | **`[T]`**（度估计上一轮 `[C]`→`[T]`） |
| `(SW@)` 本身 | **`[U]`** |
| `(NT)`、C-3b | **`[U]`** |

**下一手（只有一条）**：证 `(SW@)`。它是本轮之后**唯一**的外部输入，且形式是"单尺度 + 幂律下界 + `c,\alpha` 与 `\beta,L` 无关"。可攻击面（按 `NTA-1` §6.3，不重复）：(a) 一阶算符匹配把 `\alpha` 钉成 `8`；(b) 用 `T` 的核在**单时间片**上给 `\langle Q_c,TQ_c\rangle`-型正性下界（`K(0)>0` 侧）；(c) 数值只作否证（`L\ll1/a` 的墙，`CF56`）。

---

## §5 更正登记 + 引用/检索核验

### §5.1 更正（只登记，不改他人文件）

| # | 对象 | 原写法 | 更正 | 依据 |
|---|---|---|---|---|
| 1 | `NTA-1` 的 `(SW)` | `∀\varepsilon\in(0,1]` | **为假**；改单尺度 `(SW@)`（`\varepsilon=Ca(\beta)`） | §1.1（有限 `L` 的 `m_L>0`；强耦合 `[T]` 下界） |
| 2 | `NTA-1` §3.5 的 (i) | 列为缺件 | **可消去**（带区 `1-x\le2\varepsilon`） | §2.2 |
| 3 | `NTA-1` §3.5 的 (ii) | 列为缺件 | **是 `[T]`**（`(A3)`+Markov） | §2.1 |
| 4 | `NTA-1` §3.5 的 (iii) | `[C]`（两区间 Chebyshev 未核） | **`[T]`**；单区间 `T_N` 即可，`N` 显式 | §2.3 |
| 5 | 四模型 `N/A` | —— | **保留**；补 §3.3 的一般原则与 `(F1)(F2)` 对偶酸测 | §3.3 |

### §5.2 引用

- `NTA-1-NT-LOCK-SPECTRAL-WEIGHT.md`（§1–§3、定理 A/B、§3.5、§5）—— **本文作者上一轮**。
- `CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md`（§1、定理 3.1–3.3、推论 2.3）—— **逐字读**（早先轮次）。
- `C3B-NT-TRIVIALITY-UPPER.md`（§1–§5、§9）—— **逐字读**；`C3B-NTB-r2.md`（§0、§1）—— **逐字读前 60 行**。
- `C2RIGID-1.md`（§1、§2.1–2.3）—— **逐字读 1–90 行**；`FORK4-R112`（`\log` 拆分不是恒等式）—— 经其 §2.1 转引（`[T]` 级，未重读原文）。
- `ASSEMBLY-SIX-RING.md`（§1、§2、§4 的 `\beta<1/9`）—— **逐字读**。
- `CF407`（`N_{adj}=18`、`\beta<1/9`）—— 经 `ASSEMBLY-SIX-RING.md` §4 转引，**未重读原文**（`[T]` 级转引）。
- `CF44`/`CF74`（`q_P` 对 toron 不敏感）—— 经 `C3B-NT-TRIVIALITY-UPPER.md` §1.2 转引（`[C]` 级转引，事实为 `[T]`）。
- 2D YM / 单格点的 `m=-\ln(I_1/I_0)` —— 标准精确解，**未逐字核文献**（`[C]`）；只作 (F1) 的尺度判读，不作输入。

### §5.3 检索/工具核验（`AGENTS.md` §1）

| 检索式 | 工具 | 状态 | 命中 |
|---|---|---|---|
| `read docs/NTA-1-…md`（全文，重读改动处） | read | OK | 263 行 |
| `read docs/C3B-NTB-r2.md`（1–60） | read | OK | 60 行 |
| `read docs/C2RIGID-1.md`（1–90） | read | OK | 90 行 |
| `glob docs/NTA*.md` | glob | OK | 1（`NTA-1`；本文件为第二份） |

无 `TOOL-FAIL`。**本轮未跑数值**（未调用 `辅助证明bot1`）。
