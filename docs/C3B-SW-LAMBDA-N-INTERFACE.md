# 构造性场论 · C3B-SW-LAMBDA-N-INTERFACE：`λ_N` 与 `(SW)` 的接口、单向蕴含、`(2³×L_t)` 否证协议

> goal `YM-4D-SU2-C-CHAIN` · 第 14 轮（NT-A / `(SW)` 第 2 轮）· 2026-11-29
> 状态: **[T]**（§1 等价与输入、§2 单向蕴含、§3 协议的量词/墙）+ **[U]**（`(SW)` 本身、显式 `N`)
> 前置: `C3B-NTB-r2.md` §10.5（GEVP）、`NTA-4-ALPHA-MATCHING-AND-SW-QUANTIFIER.md`（`(SW_sc)`、`α=8`）、`NTA-1-NT-LOCK-SPECTRAL-WEIGHT.md` §3.3
> 定位: 只写接口与协议。**不声称 `(SW)`、`(NT)`、C-3b 为 `[T]`；不跑数值。**
> 修订: **V-C3B-24 §24**（四处：端点 `C'<C`、反向证人、输入计数 `2N`、协议判据方向），见 §7。

---

## §0 三句

**`[T]` ① `\lambda_N` 是 `(NT)` 的等价重述，输入是矩。** `\lambda_N=λ_{\max}((G^{(0)})^{-1}G^{(1)})`，`G^{(0)}_{jk}=K(j+k)`、`G^{(1)}_{jk}=K(j+k+1)` ⇒ **可计算输入 = `K(0),…,K(2N-1)`（共 `2N` 个矩）**；`λ_N\uparrow e^{-m_L}` ⇒ `(NT)\ \Longleftrightarrow\ \exists N:\lambda_N\ge e^{-Ca}`（端点按 §1.2 约定）。

**`[T]` ② `(SW)` 与 `λ_N` 只有**单向**关系。** `(SW_{sc})`（`ν([0,Ca])\ge cK(0)(Ca)^8`）⇒ `(NT)` ⇒ `\exists N:\lambda_N\ge e^{-Ca}`（端点按 §1.2 读作 `C'<C` 版）；**反之不成立**：`\lambda_N\ge e^{-Ca}` 只给 `m_L\le Ca`（低能谱点**存在**），不给低能谱权**下界**（证人 `\nu_w=w\delta_0+(1-w)\delta_M`，§2.2）。且 `(SW)⇒` 的 `N` 是**存在性**的，不显式。**⇒ `λ_N` 是 `(NT)` 的等价重述；`(SW)` 是严格更强的充分条件。**

**`[T]` ③ `(2³×L_t)` 只能做 `λ_N` 的**实现/单调性**否证，不能检验 `(SW)`。** `L\ll1/a`（`CF56` 的墙）⇒ 有限体积谱是环面谱、不是 `\nu` 的物理低能端；数值可否证"`λ_N` 已达到 `e^{-Ca}`"或"GEVP 实现正确"，**不能**否证/证实 `(SW)`。**另**：`L_t=4` 时 `K(3)=K(1)`（时间反射），矩退化 ⇒ 协议用 `L_t\ge8`。

---

## §1 `λ_N` 的显式等价与可计算输入（`[T]`，引 `C3B-NTB-r2` §10.5）

### 1.1 定义

**`[T]`** `Q_c=Q-\langle Q\rangle`、`K_Q=\overline{\mathrm{span}}\{T^kQ_c\Omega:k\ge0\}`、`K(t)=K(0)\cdot`（`K(j+k)` 即第 `j+k` 个矩）。对 `N\ge1`：
$$V_N=\mathrm{span}\{Q_c\Omega,TQ_c\Omega,\dots,T^{N-1}Q_c\Omega\},\qquad G^{(0)}_{jk}=K(j+k),\quad G^{(1)}_{jk}=K(j+k+1),$$
$$\lambda_N:=\lambda_{\max}\big((G^{(0)})^{-1}G^{(1)}\big)=\max_{\varphi\in V_N}\mathrm{RQ}_T(\varphi).$$

### 1.2 等价（端点约定）

**`[T]`** `\lambda_N` 关于 `N` 单调不减、`\le e^{-m_L}`、`\to e^{-m_L}`（`\cup_NV_N` 在 `K_Q` 稠密）。
**`[T]` 方向（可用）**：`\lambda_N\ge e^{-Ca}` ⇒ `e^{-m_L}\ge e^{-Ca}` ⇒ `m_L\le Ca`。
**`[T]` 反向（端点）**：`m_L<Ca` ⇒ `\exists N:\lambda_N\ge e^{-Ca}`；`m_L=Ca` 时只有 `\lambda_N\uparrow e^{-Ca}`（有限 `N` 可能 `<`）。**⇒ 严格写法**：对任意 `C'<C`，`(NT_C)\Rightarrow\exists N:\lambda_N\ge e^{-C'a}`；反过来 `\exists N:\lambda_N\ge e^{-Ca}\Rightarrow(NT_C)`。**r2 §10.5 的 `\Longleftrightarrow` 按此端点约定读。**

### 1.3 可计算输入（`[T]`）

**`[T]`** `G^{(0)}` 用 `K(0),\dots,K(2N-2)`（`2N-1` 个）、`G^{(1)}` 用 `K(1),\dots,K(2N-1)`（`2N-1` 个）；两者各差一位，**并集 = `K(0),\dots,K(2N-1)`，共 `2N` 个矩**（`V-C3B-24` §24 更正 ③；旧写「前 `2N-1` 个」是 off-by-one，作废）。`K` 是标准格点关联量：`K(t)=\sum_{\vec y}\mathrm{Cov}(q_{(0,\vec0)},q_{(t,\vec y)})`（`CF430` §1）。
**`[T]` 数值注意**：`G^{(0)}` 可能病态（Hankel 矩阵），需正则化/高精度；这**不改变** `\lambda_N` 的定义，只影响可算精度（协议 §3 记一条）。

---

## §2 `(SW)` 与 `λ_N`：单向（`[T]`）

### 2.1 正向：`(SW)⇒(NT)⇒∃N λ_N`

**`[T]`** `(SW_{sc})`（`NTA-4` §1.2）：
$$\nu_{\beta,L}([0,Ca])\ \ge\ cK(0)(Ca)^{8}\quad(\alpha=8).$$
`\nu([0,Ca])>0` ⇒ `\exists E\le Ca` 在 `\mathrm{supp}\,\nu` ⇒ `m_L\le Ca` ⇒ `\lambda_*=e^{-m_L}\ge e^{-Ca}`。**端点按 §1.2 约定**：`m_L=Ca` 时只有 `\lambda_N\uparrow e^{-Ca}`、有限 `N` 可能严格小于，故**严格写法**是：对任意 `C'<C`，`\exists N:\lambda_N\ge e^{-C'a}`（因 `\lambda_*=e^{-m_L}\ge e^{-Ca}>e^{-C'a}` 严格，单调递增列必在有限 `N` 达到）。**本文件此后凡写 `(SW)\Rightarrow\exists N:\lambda_N\ge e^{-Ca}` 均按此读作 `C'<C` 版**，与 §1.2 一致（`V-C3B-24` §24 更正 ①）。
**`[T]` 关键限制**：**`N` 是存在性的，不显式**；`(SW)` 不给 `\lambda_N` 的**定量**下界（只给 `\nu([0,Ca])` 的权重下界，与 `\lambda_N` 之间隔着一个非线性/病态的谱反演）。

### 2.2 反向：不成立（`[T]`）

**`[T]`** `\lambda_N\ge e^{-Ca}`（某 `N`）⇒ `m_L\le Ca`（低能谱点**存在**）；但 `(SW_{sc})` 要的是**权重** `\nu([0,Ca])\ge cK(0)(Ca)^8`。**存在一个低能谱点 ≠ 低能权有正下界**。

**`[T]` 正确证人**（`V-C3B-24` §24 更正 ②）：取 `M>Ca` 固定、`0<w<1`、`\nu_w=w\,\delta_0+(1-w)\,\delta_M`（归一，`K(0)=1`；`K(t)=w+(1-w)e^{-Mt}` 完全单调、是合法矩列）。则 `m_L=0`、`\lambda_N\uparrow1\ge e^{-Ca}` 对一切 `N` 成立，而 `\nu_w([0,Ca])=w` 可任意小 ⇒ 对一切 `w<c(Ca)^8` 违约 `(SW_{sc})`。**⇒ `\exists N:\lambda_N\ge e^{-Ca}\ \nRightarrow\ (SW)$。**

**`[T]` 旧证人作废**：`\nu=K(0)\delta_{Ca}` 是**满权重**（`\nu([0,Ca])=K(0)`，而 `(SW_{sc})` 右端 `cK(0)(Ca)^8\ll K(0)`），反而**满足** `(SW)`，不能当反例；此写法不得再引。
**`[T]` 更根本**：`\lambda_N` 是 `K(0..2N-1)` 的泛函，即**有限 Krylov 数据**（`2N` 个矩只确定 `\nu` 在 `V_N` 上的限制，不是全部矩；旧写「矩型信息」，`V-C3B-25` §26 改）；由 `NTA-1` 定理 A（反例 `\nu_M=K(0)\delta_M` 满足 (A1)–(A5) 但违反 `(SW)`）**有限 Krylov 数据推不出 `(SW)`**。**⇒ `λ_N` 路线给不出 `(SW)`；`(SW)` 是严格更强的充分条件。**

### 2.3 一张表

| 命题 | 方向 | 判 |
|---|---|---|
| `\exists N:\lambda_N\ge e^{-Ca}\ \Longrightarrow\ (NT)` | 充分 | **`[T]`** |
| `(NT)\ \Longrightarrow\ \exists N:\lambda_N\ge e^{-C'a}`（任意 `C'<C`，端点） | 必要 | **`[T]`** |
| `(SW)\ \Longrightarrow\ (NT)\ \Longrightarrow\ \exists N:\lambda_N\ge e^{-C'a}`（任意 `C'<C`） | 充分 | **`[T]`** |
| `\exists N:\lambda_N\ge e^{-Ca}\ \Longrightarrow\ (SW)` | **不成立** | **`[T]`**（反例 + 定理 A） |
| `(SW)\ \Longrightarrow\` 某个**显式** `N` 的 `\lambda_N` 下界 | **不成立/未给** | **`[U]`** |

---

## §3 `(2³×L_t)` 否证协议（只作否证；交 辅助证明bot1）

### 3.1 几何与四维闸门（`AGENTS.md` §7.7）

**`[T]`** `d_s=3`、空间 `L=2`、时间 `L_t\ge8`（**`L_t=4` 不可用**：时间反射给 `K(L_t-t)=K(t)` ⇒ `K(3)=K(1)`，矩退化；见 `AGENTS.md` 记忆条目「`K(3)≡K(1)` 使 `Lt=4` 不可用」）。
**`[T]` 四项闸门**：`NL_space=3\cdot2^3=24`；`len(plaq)=C(3,2)\cdot2^3=24`；`len(tp)=3\cdot2^3=24`；`d\cdot L^d=4\cdot2^4=64`。**脚本第一行必须打印并断言 `len(plaq)=24`、`len(tp)=24`**（否则不是 `3+1` 转移矩阵）。

### 3.2 测量与 `λ_N`

1. 热浴/蒙特卡洛，`\beta` 取窗口（如 `\{0.5,1.0,1.5,2.0\}`；**不取 `\beta>4`**，`L_t=8` 的环绕污染）；
2. 测 `K(t)`、`t\in\{0,\dots,T_{\max}\}\cup\{L_t-t:t\le T_{\max}\}`（`T_{\max}\le L_t/2-1=3`：`L_t/2` 落在时间反射不动点，避开它；**反射段 `t\in[L_t-T_{\max},L_t]` 必须实测**，否则 `K(L_t-t)` 无数据、自检空转）；
3. 对 `N=1,\dots,N_{\max}`（`2N-1\le T_{\max}`，`L_t=8` 时 `N\le2`）算 `\lambda_N`（`G^{(0)}` 用高精度/正则化；报条件数）；
4. 输出：`\lambda_N` 对 `N` 的单调性、`\lambda_N/\lambda_1` 的比值（须 `\ge1`）、以及 `-\log\lambda_N` 与 `a(\beta)` 的比值。

### 3.3 **能**否证与**不能**检验

**`[T]` 能否证**（`V-C3B-24` §24 更正 ④，方向已修）：(a) `\lambda_N` 关于 `N` **严格下降**或 `\lambda_N>1` ⇒ 实现错误；(b) `\lambda_N<\lambda_1=K(1)/K(0)` ⇒ 实现错误（因 `V_1\subset V_N` ⇒ `\lambda_N\ge\lambda_1` 是**定理**，不是经验）；**注意 `\lambda_N\ge\lambda_1` 是预期、不是错误**；(c) 自检（`V-C3B-25` §26 补：区间须覆盖反射点）：实测集取 `t\in\{0..T_{\max}\}\cup\{L_t-T_{\max}..L_t\}`，逐点核 `K(t)=K(L_t-t)`；不等 ⇒ 环绕/热浴未收敛。**只测 `t\le T_{\max}` 而不测反射段，则 `K(L_t-t)` 无实测值、自检空转**——旧写法漏反射段，作废。
**`[T]` 旧判据作废**：原 (b) 把 `\lambda_N>\lambda_1` 判为实现错误，**方向反了**（`\lambda_N` 单调递增、`\lambda_1` 是最小端），会误杀正确实现；不得再引。
**`[T]` 不能检验 `(SW)`**：`L\ll1/a`（`CF56` 的墙）⇒ 有限体积 `K(t)` 的衰减率是**环面谱**（`\sim1/(\beta L^3)` 型，`INDEX-CANONICAL.md` §11.2），不是 `m_L`；`\lambda_N` 的有限体积值**不收敛到物理 `m_L`**。**⇒ 若数值 `\lambda_N\ll e^{-Ca}`，那是预期，不是 `(SW)` 的反例**；若 `\lambda_N\ge e^{-Ca}`，也是有限体积伪影，不是证明。
**`[U]` 唯一可作"否证"的定性点**：若**有限体积**已出现 `\lambda_N\ge e^{-Ca}` 且随 `L_t,N` 稳定，则与"`(SW)` 只在大 `\beta`/`L(a)` 成立"**不矛盾**（`L_t=8` 的环面谱可给出较大的 `\lambda_N`），**仍不能当证据**。

### 3.4 数值纪律

**`[T]`** 脚本开头 `EST PEAK` + `assert peak<3e9`；`tools/mem_guard.ps1 -MaxMB 2048 -TimeoutSec 280`；`time guard` 200s；一次一个作业；**本轮不跑**，只交规格给 `辅助证明bot1`。

---

## §4 状态表

| 件 | 判 | 位置 |
|---|---|---|
| `\lambda_N` 的定义、单调、`\to e^{-m_L}` | **`[T]`**（引 r2 §10.5） | §1.1–§1.2 |
| `(NT)\Longleftrightarrow\exists N\lambda_N\ge e^{-Ca}`（端点约定：严格版 `C'<C`） | **`[T]`** | §1.2 |
| 输入 = `K(0..2N-1)`（**`2N`** 个矩） | **`[T]`** | §1.3 |
| `(SW)⇒(NT)⇒\exists N\lambda_N\ge e^{-C'a}`（`C'<C`） | **`[T]`** | §2.1 |
| `\exists N\lambda_N\Rightarrow(SW)` | **`[T]` 不成立** | §2.2 |
| `(SW)⇒` 显式 `N` 的 `\lambda_N` 下界 | **`[U]`** | §2.3 |
| 否证协议（`2³×L_t\ge8`、四维闸门、`\lambda_N` 实现） | **`[T]`**（规格） | §3 |
| `(SW)`、`(NT)`、C-3b | **`[U]`** | —— |

**`[T]` I2/I5 合规**：不引 C-2；`\beta(a)` 不含隙量；无 I5 禁入类；GEVP/矩是 `K(t)` 的线性代数，不是"矩型输入 ⇒ C-2"那条禁令的对象（本文件只做 `(NT)` 一侧）。

---

## §5 检索 / 工具记录（`AGENTS.md §1`）

| # | 工具 | 目标 / 检索式 | 状态 | 结果 |
|---|---|---|---|---|
| 1 | read | `docs/C3B-NTB-r2.md` §10.5（L299–333） | **OK** | GEVP 定义、单调、`(NT)⟺∃N` |
| 2 | read | `docs/NTA-4-ALPHA-MATCHING-AND-SW-QUANTIFIER.md` | **OK** | 97 行全读（`(SW_sc)`、`α=8`） |
| 3 | read | `docs/NTA-1-NT-LOCK-SPECTRAL-WEIGHT.md` §3.3 | **OK** | 定理 B、`(SW)` 原句 |
| 4 | grep | `docs/*.md` 检索 `K\(3\)|Lt=4|时间反射` | **OK** | 命中 `Lt=4` 不可用、`K(3)=K(1)`（记忆条目） |
| 5 | glob | `docs/C3B-SW-LAMBDA-*.md` | **OK** | 命中 **1**（本文件） |
| 6 | 撤回台账 | `INDEX-CANONICAL.md` §3、§8.2、§13 | **OK** | **0** 条与本文件的 `λ_N`/`(SW)` 接口冲突 |

**`TOOL-FAIL`：0。** 本文件**无数值作业**（只交协议规格，未调用 辅助证明bot1）。**未改他人文件。**

---

## §6 一句话

**`[T]`**：`(NT)⟺∃N\lambda_N\ge e^{-Ca}`（端点按 `C'<C` 读；输入 `K(0..2N-1)` 共 `2N` 个矩）；`(SW)⇒(NT)⇒∃N\lambda_N\ge e^{-C'a}`，**反向不成立**（证人 `\nu_w=w\delta_0+(1-w)\delta_M`：`\lambda_N\uparrow1` 而 `\nu_w([0,Ca])=w\to0`；更根本地 `λ_N` 只由有限 Krylov 数据决定、`(SW)` 是权重下界）。**`[T]`**：`(2³×L_t\ge8)` 只能否证 `λ_N` 实现（判据 `\lambda_N<\lambda_1` 或 `>1`），不能检验 `(SW)`（`L\ll1/a` 的墙）。**`[U]`**：`(SW)` 本身、显式 `N`。**`(NT)`/C-3b 仍 `[U]`。**

---

## §7 更正登记（`V-C3B-24` §24 / `V-C3B-25` §26，链装师）

**四处全部接受并已改（`[T]`，接口/协议层；不改变任何物理等级）**：

| # | 原文 | 更正后 | 位置 |
|---|---|---|---|
| ① | `(SW)⇒(NT)⇒∃N\lambda_N\ge e^{-Ca}` 未带端点约定 | 严格版：对任意 `C'<C`，`∃N:\lambda_N\ge e^{-C'a}` | §2.1（§2.3/§4/§6 同步） |
| ② | 反向证人 `\nu=K(0)\delta_{Ca}` | `\nu_w=w\delta_0+(1-w)\delta_M`（`w\to0`）：`\lambda_N\uparrow1` 而 `\nu_w([0,Ca])=w` | §2.2 |
| ③ | 「只需前 `2N-1` 个矩」 | `K(0..2N-1)` 共 **`2N`** 个矩 | §1.3（§0/§4/§6 同步） |
| ④ | (b) `\lambda_N>\lambda_1` ⇒ 实现错误 | 判据改为 `\lambda_N<\lambda_1` 或 `\lambda_N>1`；`\ge\lambda_1` 是定理/预期 | §3.3 |

**第 ④ 条理由（`[T]`）**：`V_1\subset V_N` ⇒ `\max_{V_N}\mathrm{RQ}_T\ge\max_{V_1}\mathrm{RQ}_T` ⇒ `\lambda_N\ge\lambda_1=K(1)/K(0)` 对一切 `N`。原判据把定理当反例，会误杀正确实现。另 `T_{\max}` 改为 `\le L_t/2-1`（`L_t/2` 是时间反射不动点）；`L_t=8` 时 `T_{\max}\le3` ⇒ 协议可测 `N\le2`，上限相应收紧（这是**协议的可测范围**，不是 `\lambda_N` 的定义域）。

**第 ② 条附注（`[T]`）**：旧证人 `\nu=K(0)\delta_{Ca}` **满足** `(SW_{sc})`（`\nu([0,Ca])=K(0)\gg cK(0)(Ca)^8`），所以它非但不能证反向不成立，反而是一条正向例证；新证人 `\nu_w` 归一、完全单调、`\lambda_N` 可算，两条件同时成立且 `(SW)` 失败。

**`V-C3B-25` §26 小疵三处（本轮已改，均 `[T]`）**：⑤ §2.2 `(A1)–(A6)` → **`(A1)–(A5)`**（现版只有五条）；⑥ 「矩型信息」→「**有限 Krylov 数据**」（`2N` 个矩只确定 `\nu` 在 `V_N` 上的限制；§2.2 与 §6 同步）；⑦ §3.3(c) 自检区间补**反射段** `\{L_t-t:t\le T_{\max}\}`——原写法只测 `t\le T_{\max}`，`K(L_t-t)` 无实测值、自检空转（§3.2 第 2 项同步）。三处只改措辞/区间，**不动定理与等级**。

**不声称**：本 § 只是把已有 `[T]` 的量词/计数/判据/措辞改对，**不产生新定理**；`(SW)`、`(NT)`、C-3b 仍 `[U]`。
