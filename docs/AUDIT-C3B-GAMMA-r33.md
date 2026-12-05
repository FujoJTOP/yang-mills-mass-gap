# AUDIT-C3B-GAMMA · 第 33 轮：C-3b 指数靶更正的**独立核对** —— 确认 + 两处必须收紧

> goal `goal-77d839a8`（C 链）· 第 33 轮（阶段 1 后续）· 2026-11-29
> 状态: **`[T]`**（§1 窗口核对、§3 纯算术、§4 数字）+ **`[C]`**（HS 单/双幂）+ **`[U]`**（区域常数 = A 的对象）
> 前置: `CROSSCHECK-FORK4-WINDOW.md`、`FORK4-R2-GAP2-REDUCED-TO-PURE-NUMBER.md`、`CORRECTION-C2-DIMENSIONS.md`、`GAMMA-169-CF405-GAMMA-CHAIN-AUDIT.md`、`C3B-GAMMA24-LEDGER.md`、`CF405-CONTINUUM-GAP-QUANTIFIED.md`、`CF314-EXPONENT-CORRECTED.md`、`CF426-TOTAL-ACCOUNT.md`、`CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md`
> 若本文件推翻了某结论：**更正** `GAMMA-169-CF405-GAMMA-CHAIN-AUDIT.md` §4.1 第 2 行与 `C3B-GAMMA24-LEDGER.md` §5.1 第 2 行（"`\gamma=\gamma^*` ⇒ `m_{\rm phys}\ge c>0`"）；**收紧** brief 的"范畴错误"标签（`INDEX-CANONICAL.md` §3 #26 不覆盖本比较）；**不撤回** `CF405` §1（`\gamma=24` 归零）。

---

## §0 结论（三句）

1. **靶更正成立**：`\gamma<2.6917` 不是可持续的靶；正确靶是 **`m_L(\beta)\ge c\cdot a(\beta)`**（`c` 与 `\beta,L` 无关，且 `a(\beta)` 须先约定）。**RG/UV 的结论方向正确。**
2. **但两份交付的第 2 行是错的**：`\gamma=\gamma^*` **纯指数**（`m\ge ce^{-\gamma^*\beta}`）**不给正的质量下界** —— 因 `a(\beta)\propto e^{-\gamma^*\beta}\beta^{+51/121}`，它给 `m_{\rm phys}\propto\beta^{-51/121}\to0`。**"指数 = `\gamma^*`" 是必要条件，不是充分条件；幂次也必须匹配。**
3. **"范畴错误"标签必须收缩**：`24` 与 `\gamma^*` 是同一个 `\beta` 的两个指数，**比较合法**（两份交付自己已正确区分）；错的是"把 `24` 当可压的计数"与"把 `\gamma<\gamma^*` 当靶"。`INDEX-CANONICAL.md` §3 #26 撤的是"`16`（格点能量）vs `2.69`（RGE 系数）"那一配对，**不覆盖本比较**，不得用它撤回 `CF405` §1。

---

## §1 （a）逐字核 `CROSSCHECK-FORK4-WINDOW.md` §1–§2

### 1.1 逐字（窗口的两个来源）

`CROSSCHECK-FORK4-WINDOW.md` §1 引 `FORK4-R2` §2：

> **可用界窗口**：`m_{\rm lattice}\ge e^{-c\beta}\beta^{-p}` 有效 `\iff c=\frac{1}{8b_0}=2.6917102912` 且 `p=q`。

同文件 §2.2（引 `FORK4-R2` §2.2）：

> `c<1/(8b_0)` 时 `m\ge e^{-c\beta}\gg a`，与非平凡性上界 `m\le Ca` **矛盾** ⇒ 该界**不能成立**（或理论平凡）。

### 1.2 假设与窗口

| 项 | 记录 |
|---|---|
| 输入 | (i) 渐近自由两圈形式 `a(\beta)=c_1\Lambda^{-1}e^{-\beta/(8b_0)}\beta^{b_1/(2b_0^2)}(1+o(1))`（`FORK4-R2` §1）；(ii) `(P)`：`m_{\rm lattice}/a\to C\in(0,\infty)`；(iii) 非平凡性上界 `m\le Ca` |
| `\beta` 范围 | **`\beta\to\infty` 的渐近**（唯一用到的范围）；不含小 `\beta` |
| `L` 范围 | **未写**。`(P)` 的对象应是 `L\to\infty` 之后的质量；`CROSSCHECK`/`FORK4-R2` 全文未写极限次序 |
| 是否**矩型输入** | **否**。全程只比较 `a(\beta)` 与假设界 `e^{-c\beta}\beta^{-p}` 的指数，不估计 `\nu`、`K(t)`、`\chi_L`、`\sum_tK(t)`，与 `CF430` 定理 4.2 的"矩界 ⇒ C-2"无交集 |
| 是否用 `\Gamma(z)`（`|z|\lesssim L`） | **否**。无时空求和、无 `\delta_L`、无 `2\pi/L` 模 |
| 撤回台账 | §3 (#1–31)、§8.2 (R1–R12)、§13 (#1–13)：**0 命中**涉及 `\gamma`、`24`、`2.6917`、`CROSSCHECK`、`FORK4-R2` 的条目（工具 `read` OK；逐条核过） |

**⇒ 结论 1.2：`CROSSCHECK` §1–§2 没有踩 `CF430` 定理 4.2 的矩型类，也没有踩 `CF64` 的 `\Gamma` 判据。RG 的引用在"类别"上干净。**

### 1.3 两处必须补的窗口限定

1. **`L` 的次序缺失。** `(P)` 是连续极限的质量；必须先 `L\to\infty`（否则 `m_L` 是有限体积量）。按 `INDEX-CANONICAL.md` §8.2 R11 的教训，装配时写 `\lim_{\beta\to\infty}\lim_{L\to\infty}`（先 `L` 后 `\beta`）。
2. **非平凡性上界的等级。** `CORRECTION-C2-DIMENSIONS.md` §4 的论证是"`m_{\rm lattice}/a\to\infty` ⇒ 连续理论没有有限质量态 ⇒ 平凡"，这是**目标要求**（Clay 要非平凡极限），不是对 Wilson 测度已证的属性。该文件 §7 把它记 `[T]`；**本审计的口径：作为"目标相容性"是 `[T]`，作为"测度属性"是 `[U]`。** ⇒ `CROSSCHECK` §5 的 `[T]` 只能在这个相对意义下读；`FORK4-R2` §2.2 的"该界不能成立"应读作"**该界与非平凡性目标不相容**"，不是"该界已被证伪"。

### 1.4 两份交付的抄链一致性（(a) 第二问）

| 项 | `GAMMA-169` §1–§2 | `C3B-GAMMA24-LEDGER` §1–§3 | 一致? |
|---|---|---|---|
| 因子分解 | `24=2\cdot[2(d-1)]\cdot[2]=2\cdot6\cdot2` | `24=2_{\rm HS}\times2_{\rm 振幅}\times6_{\rm 计数}=2\times2\times6` | **一致**（同一分解，次序不同） |
| 指数进入的步 | 只有第 3 步 HS | 只有 S3 HS | **一致** |
| 其余步对 `\gamma` 的贡献 | 0（`1/3` 与 `\beta` 无关；Zegarlinski 只乘常数） | 0（S1/S2/S4 均 0；S5 是等式代换） | **一致** |
| `HS` 的 `2` | 记为消不掉 | 记 `[C]`：标准 HS 单幂可去 ⇒ `\gamma=12` | 见 §1.5 |

**⇒ 抄链一致；唯一分歧是因子①的可去性。**

### 1.5 关于 `24\to12`（`[C]`，不进汇报）

标准 HS 扰动引理的推导（设 `d\nu/d\mu\propto e^{-V}`）：`\mathrm{Var}_\nu(f)=\inf_c\nu((f-c)^2)\le e^{\mathrm{osc}V}\inf_c\mu((f-c)^2)=e^{\mathrm{osc}V}\mathrm{Var}_\mu(f)` —— **单幂**。故 `CF402` §3 的 `e^{2\|V\|_{\rm osc}}` 若其 `V=\beta S_l`（`LEDGER` S3 如此引），则 `\gamma` 应为 `12`。
**本审计**：`[C]`（取决于 `CF402` 对 `V` 的归一化：若其 `V=\beta S_l/2`，双幂就回到单幂，两者自洽）。**不影响任何结论**：`12` 与 `24` 都在 `\gamma>\gamma^*` 一侧，且 §3 表明整个"指数比较"本就不是正确的靶形。

---

## §2 两份交付的**表面矛盾**及其正确解读

| 文件 | 陈述 | 目标 |
|---|---|---|
| `C3B-GAMMA24-LEDGER.md` §5.1 | `\gamma<\gamma^*` ⇒ `m_{\rm phys}\to\infty`，**"Clay 正性成立，且更强"** | 只要**隙**（`m_{\rm phys}>0`） |
| `GAMMA-169` §4.1 | `\gamma<\gamma^*` ⇒ 与 `m\le Ca` 矛盾 ⇒ **"该界不能成立"** | 要**非平凡**连续极限（`0<\liminf\le\limsup<\infty`） |

**⇒ 两者不是互相矛盾，而是目标不同。** `LEDGER` §4.3 自己也写了："`(I3f)` 的 `C'\in(0,\infty)` 要求 `m_{\rm lat}` 与 `a` 的指数**相等**（更强）；Clay 的质量隙正性只需 `\gamma\le c_{\rm req}`。两者不可混，本账目只用后者。"

**⇒ 但 C-3b 环的目标由 `CF426` §2 + Clay 的非平凡性决定，是后者。** 所以选 `GAMMA-169` 的口径，`LEDGER` §5.1/§5.2 的"`\gamma<` 可用"必须**降为"仅正性"**，不得作为 C-3b 的验收条件。**这一条要写进六环表（§6）。**

---

## §3 （b）独立判断：`\gamma=\gamma^*` 够不够？

### 3.1 `[T]` 引理（两圈标度的幂次）

**推导（自含，避免依赖语料的符号约定）：** 设 `dg^2/d\ln\mu=-2b_0g^4-2b_1g^6`（`b_0,b_1>0`），`c=b_1/b_0`。由 `d\ln a/d\ln\mu=-1`：

$$\frac{d\ln a}{dg^2}=\frac{1}{2b_0g^4(1+cg^2)},\qquad
\frac{1}{g^4(1+cg^2)}=\frac1{g^4}-\frac{c}{g^2}+\frac{c^2}{1+cg^2},$$

$$\ln a=-\frac{1}{2b_0g^2}-\frac{b_1}{2b_0^2}\ln g^2+O(1).$$

**⇒** 以 `g^2=4/\beta`、`\gamma^*=1/(8b_0)`：

$$\boxed{\ a(\beta)=C_a\,e^{-\gamma^*\beta}\,\beta^{\,q}\,(1+o(1)),\qquad q=\frac{b_1}{2b_0^2}=\frac{51}{121}=0.4214876\ }\quad\textbf{[T]}$$

**注：** 语料对该幂次的**符号**有两种写法：`FORK4-R2` §1 写 `\beta^{+b_1/(2b_0^2)}`（与本式一致），`CORRECTION-C2-DIMENSIONS.md` §5 写 `\beta^{-b_1/(2b_0^2)}`（**符号相反**）。上式的符号由 `(g^2)^{-q}` 与 `g^2=4/\beta` 直接给出；`\mathrm{SU}(2)` 的 `b_0=11/(24\pi^2)`、`b_1/(2b_0^2)=51/121` 与 `INDEX-CANONICAL.md` §3bis / `ROUND347` 一致。

### 3.2 三档（**更正后**）

设界为 `m\ge c\,e^{-\gamma\beta}`，`c` 与 `\beta` 无关；`m_{\rm phys}=m/a`。用 §3.1：

$$\frac{m}{a}\ \ge\ \frac{c}{C_a}\ e^{(\gamma^*-\gamma)\beta}\,\beta^{-q}.$$

| `\gamma` | `m_{\rm phys}` | 判 |
|---|---|---|
| `\gamma>\gamma^*` | `\propto e^{-(\gamma-\gamma^*)\beta}\beta^{-q}\to0` | **无隙**（`CF405` §1 保留：`\gamma=24` 给 `e^{-21.308\beta}`） |
| `\gamma=\gamma^*` | `\propto\beta^{-q}\to0` | **无隙**（慢，但仍是 `\to0`）—— **两份交付的第 2 行在此错** |
| `\gamma<\gamma^*` | `\propto e^{(\gamma^*-\gamma)\beta}\beta^{-q}\to\infty` | **有隙，但 `\limsup m_{\rm phys}=\infty` ⇒ 连续极限平凡** ⇒ 与非平凡性目标不相容 |

$$\boxed{\ \textbf{[T]}\ \text{没有任何纯指数形式 }m\ge ce^{-\gamma\beta}\text{ 能落进 }(0,\infty)\text{ 窗口；唯一可行形式是 }m\ge c\cdot a(\beta)\ }$$

**⇒ `\gamma=\gamma^*` 是必要（`\gamma\le\gamma^*` 才不无隙；`\gamma<\gamma^*` 才非平凡）但**不充分**；充分形式必须把 `\beta^{+q}` 一并写进来。**在本轮之前，语料里"`\gamma=\gamma^*` 即成功"的读法（`GAMMA-169` §4.1 第 2 行、`LEDGER` §5.1 第 2 行）是错的。**

### 3.3 `CROSSCHECK` 的 `p=q` 是同一件事的写法（符号需修）

`CROSSCHECK`/`FORK4-R2` 的参数化是 `m\ge e^{-c\beta}\beta^{-p}`。用 §3.1 的 `a\propto e^{-\gamma^*\beta}\beta^{+q}`：`m/a\propto\beta^{-p-q}`，要 `\beta`-一致 ⇒ **`p=-q`**，不是 `p=q`。
**⇒ 建议全库改用不含歧义的形式 `m\ge c\cdot a(\beta)`，并显式约定 `a(\beta):=\Lambda^{-1}e^{-\gamma^*\beta}\beta^{q}`。**（`p=q` 只在 `a\propto\beta^{-q}` 的错误符号约定下成立。）

### 3.4 对 brief 两句话的判定

| brief 原话 | 判 |
|---|---|
| "「把 `\gamma` 压到 `<2.6917`」不可达" | **方向对，措辞要改**：`\gamma<\gamma^*` 与"非平凡连续极限"**不相容**（不是"证不出来"）；它仍给隙（`m_{\rm phys}\to\infty`），只是极限平凡。**且 `\gamma=\gamma^*` 单独也不够**（§3.2） |
| "正确靶是 `\exists c\,\forall\beta\,\forall L\,\forall\Lambda:\ m_L(\beta)\ge c\cdot a(\beta)`" | **对**。两处收紧：(i) `\forall\Lambda` 不属于靶本身——它属于**充分条件**（区域常数 `c_\Lambda(\beta)\le Ca(\beta)` 对一切区域 `\Lambda`）；靶的量词是 `\exists c\,\exists\beta_0\,\forall\beta\ge\beta_0\,\forall L`。(ii) `a(\beta)` 必须先约定（§3.3） |
| "指数只能等于 `\gamma^*`" | **必要不充分**，见 §3.2 |

### 3.5 "范畴错误"标签：收缩（否则会误撤回 `CF405` §1）

- `INDEX-CANONICAL.md` §3 #26 撤的是「`16` vs `2.69` 是障碍」：`16` 是**格点能量**、`2.69` 是**单圈 RGE 系数**，不同类 ⇒ 比较是范畴错误（`FORK4-R160`）。
- **`24` 与 `\gamma^*` 都是"同一个 `\beta` 的指数"**（`m` 与 `a` 的指数），比较**合法**（`LEDGER` §4.3 逐字判过这一点，正确）。`CF405` §1 的减法 `24-2.6917=21.308` 成立。
- **真正错的两件事**：(i) 把 `24=8(d-1)` 当作"可以靠更紧计数压小"的对象（它不含 `b_0`，计数改进不可能跨到 `3\pi^2/11`）；(ii) 把 `\gamma<\gamma^*` 当作靶。
- **⇒ brief 的"`\gamma=24` 与 `\gamma^*=3\pi^2/11` 的比较是范畴错误"应改写为"比较本身合法，但不可作为靶；`24` 的数值改进与 `\gamma^*` 是两类对象"。** 不得引 #26 撤回 `CF405` §1。

---

## §4 数字核对（`[T]`，逐位）

| 量 | 值 | 核对 |
|---|---|---|
| `q=51/121` | `0.4214876033` | `b_1/(2b_0^2)`，与 `ROUND347` 一致 |
| `\gamma^*=3\pi^2/11` | `2.691710291206` | `8b_0=11/(3\pi^2)=0.3715106` |
| `4\gamma^*`（SZZ 单位） | `10.766841` | `\beta_W=4\beta_{SZZ}` |
| `4\cdot24`（SZZ 单位） | `96` | 比值仍 `8.9163` |
| `24/\gamma^*` | **`8.9163`** | `GAMMA-169` §2 与 brief 的 `8.9165` 是第 4 位小数笔误 |
| `\gamma=\gamma^*` 的 `\log_{10}(m_{\rm phys}/C)` | `\beta=10^2:-0.843`；`10^4:-1.686`；`10^6:-2.529` | ⇒ `\propto\beta^{-0.4215}\to0` ✓ |
| `\gamma=\gamma^*-1` | `10^2:+42.6`；`10^4:+4341` | ⇒ `\to\infty` ✓ |
| `2/15\div1/12`、`6.4/4` | `1.6000`、`1.6000` | 文献线跨规范更正 ✓ |

**运行记录：** `research/cf/_audit_c3b_33.py`，`tools/mem_guard.ps1 -MaxMB 512 -TimeoutSec 120` → `EST PEAK 0.000001 GB`，输出如上，`MEM-GUARD: peak=0MB limit=512MB elapsed=0.3s verdict=OK`。非格点计算，`CLAUDE.md` §7.7 四维闸门不适用。

---

## §5 判级

| 件 | 判 |
|---|---|
| `CROSSCHECK` §1–§2 无矩型输入、无 `\Gamma` 判据命中 | `[T]`（本文件 §1.2） |
| 靶更正（`\gamma<2.6917` 不是可持续靶） | `[T]`（作为目标相容性；§1.3、§3.2） |
| `\gamma=\gamma^*` 单独**不**给 `m_{\rm phys}\ge c` | `[T]`（§3.1–§3.2，数值锚定） |
| 唯一可行形式 `m\ge c\cdot a(\beta)`（含 `\beta^{+51/121}`） | `[T]`（§3.2–§3.3） |
| 非平凡性上界（作为**测度属性**） | `[U]`（作为目标要求是 `[T]`；§1.3） |
| `24\to12`（HS 单幂） | `[C]`（§1.5；不影响结论） |
| 区域常数 `c_\Lambda(\beta)\le Ca(\beta)` | `[U]`（= A 的对象） |
| C-2 全 `\beta` / C-3b / Clay | `[U]`（未变） |

---

## §6 C-3b 环的**靶定义变更**（生效，`AGENTS.md` §6 触发条件 3）

**旧定义（本轮作废）：** "连续极限 `a\to0`；衰减指数须 `<2.6917=3\pi^2/11`（现 `\gamma=24`）。"

**新定义（`[T]` 作为目标形式）：**

$$\boxed{\ \exists c>0\ \exists\beta_0\ \forall\beta\ge\beta_0\ \forall L:\quad m_L(\beta)\ \ge\ c\cdot a(\beta),\qquad a(\beta):=\Lambda^{-1}e^{-\gamma^*\beta}\beta^{q}\ (q=51/121)\ }$$

**等价形式：** `0<\liminf_{\beta\to\infty}m_L(\beta)/a(\beta)`（下界，= C-2 的对象）**且** `\limsup_{\beta\to\infty}m_L(\beta)/a(\beta)<\infty`（上界，= 非平凡性）。
**量词：** `\exists c` 在 `\forall\beta` **之前**；`\forall L`（C-2 的 `L`-一致）；`\forall\Lambda` **不在**靶内（属充分条件）。
**极限次序：** 先 `L\to\infty`，再 `\beta\to\infty`（`INDEX-CANONICAL.md` §8.2 R11）。
**依赖（不循环）：** `(I*)` **只能由 C-2 的 A1/A2 以显式条件形式提供**（`CF426` §2：A 先于 B）。

---

## §7 检索 / 工具记录（`AGENTS.md` §1）

| # | 工具 | 目标 / 检索式 | 状态 | 命中 |
|---|---|---|---|---|
| 1 | `read` | `docs/CROSSCHECK-FORK4-WINDOW.md` | OK | 115 行全读 |
| 2 | `read` | `docs/FORK4-R2-GAP2-REDUCED-TO-PURE-NUMBER.md` | OK | 111 行全读 |
| 3 | `read` | `docs/CORRECTION-C2-DIMENSIONS.md` | OK | 139 行全读 |
| 4 | `read` | `docs/GAMMA-169-CF405-GAMMA-CHAIN-AUDIT.md` | OK | 196 行全读 |
| 5 | `read` | `docs/C3B-GAMMA24-LEDGER.md` | OK | 211 行全读 |
| 6 | `read` | `docs/INDEX-CANONICAL.md` | OK | §1–§13（截 830 行） |
| 7 | `grep` | `非平凡性上界\|m\\\\le C\\\\,?a\|m≤Ca\|m \\\\le C a`（`docs/*.md`） | OK | **11**（8 文件） |
| 8 | `glob` | `docs/FORK4-R2*.md` | OK | **8** |
| 9 | `pwsh` | `_audit_c3b_33.py`（`mem_guard` 512MB/120s） | OK | §4 全表；`verdict=OK` |
| 10 | 撤回台账 | §3 (1–31)、§8.2 (R1–R12)、§13 (1–13) 逐条 | OK | **0** 条涉及 `\gamma`/`24`/`2.6917` |
| — | `TOOL-FAIL` | — | — | **0** |
