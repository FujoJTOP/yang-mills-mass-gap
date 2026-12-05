# AUDIT · `(E3-dyn)≤ = [T]` 复核（`docs/C2E3-13.md`）：**不通过**，三条具名缺口

> goal `goal-77d839a8`（C 链 · C-2 · `(E3)` 通道恒等）· 第 96 轮 · 2026-11-30
> 状态: **复核结论 `[C]`**（被审申报 `(E3-dyn)≤=[T]` 不成立；`(E3-dyn)≤` 仍 `[U]`）· 前置: `docs/C2E3-13.md`、`docs/C2E3-6.md` §1/§2.4/§3、`docs/NTA-4-ALPHA-MATCHING-AND-SW-QUANTIFIER.md` §2.2、`docs/NTA-21-E3-ONE-SIDED.md` §1.1–§1.3/§4、`docs/C2E3-12.md` §2、`docs/NTA-24-E3DYN-LANDING.md` §2、`docs/C2BLK-3-ABSOLUTE.md` §4、`docs/NTA-23-W51-THREE-VERDICTS.md` §1.2
> 若本文件推翻了某结论：**不记** `docs/C2E3-13.md` §10 的 `(E3-dyn)≤` 行 `[T]`；其 §9-1 自标的软处 `(OM'R)` 判为**不成立**（相对形），并登记 `(S)` 未移出（以 `(ME)` 回入）。不改 `C2E3-13` 正文。
> 独立核方式：不重推作者主链，只做三处**反向对账**（`NTA-4` 的 `f_G` 方向、`C2E3-6` 的 `(S)` 分解、`NTA-24` 的落点深度）+ 作者 §8 六步逐字核。

---

## §0 判定（三句）

1. **两处通过**：§8 六步方向（第 4 步 `m_A=\inf\operatorname{supp}\le m_L` 是 `\le`，对）与 `(DOWN)` 配对（`b^Km_L\ge b^Km_A=\widetilde m\ge c_s`，对；但 `c_s` 须用 `0.989199c_0`，见 §3.2）。
2. **不通过在两处硬伤**：① `(OM'R)` 的**相对余项**不是标准 Symanzik 的推论；② `f_G\ne0`（引理 4.1）是把 `NTA-4` 的等式**反向读**，而 `f_G` 在 `NTA-4` 只到 `[C]`，`w_{\rm bot}>0` 推不出它。
3. **附带一处**：`a_K=a(\beta_*)` 固定只在"精确落点"成立；实际流可深落（`\beta^{(1)}\approx2^{-7}\beta_*^4`），§5 的**点态** boxed (5.1) 不成立；§5.1 的 `\sup` 改法逻辑上可救"非恒零"，但把定理挂在**未证的 `\Phi\not\equiv0`** 与 `(OM'R)` 上。

---

## §1 四处点名项，逐字核

### ① `(OM'R)`（§3 命题 3.1）——**不成立为 `[T]`**

**逐字**（`C2E3-13` §3）：`|\langle G|A^{lat}_{L_0}-A^{cont}_{L_0}|\Omega\rangle|\le C_{\rm art}(a/L_0)^2|\langle G|A^{cont}_{L_0}|\Omega\rangle|`。

**为什么不是标准的**：Symanzik 局域展开给的是**绝对**余项（在局域范数下 `O(a^2)`，`L_0`-一致），即 `|\langle G|(A^{lat}-A^{cont})|\Omega\rangle|\le C a^2`；要把它变成**相对**形式，需要
$$\big|\langle G|A^{(2)}|\Omega\rangle\big|\ \le\ C\,\big|\langle G|A^{cont}_{L_0}|\Omega\rangle\big|,$$
`A^{(2)}` 是**另一个算符**（`\dim=6`），它的矩阵元与 `A^{cont}_{L_0}` 的矩阵元之间没有任何已知关系；`\langle G|A^{cont}_{L_0}|\Omega\rangle` 还可以在孤立 `L_0` 处为 0（那时 RHS 为 0，命题反而变成"两边矩阵元相等"）。⇒ 相对形是**额外假设**，不是 `(OM')` 的余项那一半。作者 §9-1 已自标"若有人指出它在某类算符上不成立，定理掉回 `[C]`"——本条即为该指认。

**再一层（`(ME)`）**：`docs/C2E3-6.md` §2.4 逐字：「`(2.1)` 是**光滑场**的展开；把它搬到**矩阵元**上需要"低端态由光滑构形主导"，这就是 `(ME)` 的物理内容。⇒ `(2.3)` 的 `[T]` 是"若 `(OM')` 的矩阵元展开可用"的条件句；无条件版仍需 `(ME)`。」而 `docs/C2E3-6.md` §1 的分解是 `(S)\iff(OM')\wedge(ME)`，`(ME)` 记 `[U]`（`(C1)`-族）。
⇒ `C2E3-13` §2 引理 2.1（"取矩阵元"）与 §4（"矩阵元代入"）都**经过 `(ME)`**，不是 `[T]`。

### ② `f_G\ne0`（§4 引理 4.1）——**循环**

**逐字**（`C2E3-13` §4）：由 `w_{\rm bot}>0` 与小圈 OPE `\langle G|Q_c|\Omega\rangle=-\frac{a^4}{4}\langle G|\operatorname{tr}F^2_c|\Omega\rangle(1+O((am_G)^2))`，"两边取绝对值 ⇒ `f_G\ne0`"。

**问题**：该 OPE 的**绝对**内容是 `\langle G|Q_c|\Omega\rangle=-\frac{a^4}{4}f_Gm_G^4+O(a^8)`。若 `f_G=0`，则 `\langle G|Q_c|\Omega\rangle=O(a^8)`，**仍可 `\ne0`**（下一算符）。⇒ `w_{\rm bot}>0` 只给"总矩阵元非零"，给不出"领头系数非零"；要反推 `f_G\ne0` 需要下界
$$\big|\langle G|Q_c|\Omega\rangle\big|\ \ge\ c\,a^4\qquad(c>0,\ \beta\text{-}L\text{-一致}),$$
这本身就是一条通道下界，不能从 `w_{\rm bot}>0`（逐点、可任意小）白拿。

**反向对账（独立路）**：`docs/NTA-4-ALPHA-MATCHING-AND-SW-QUANTIFIER.md` §2.2 的恒等式 `w_{\rm IR}=|\langle G|q_c|\Omega\rangle|^2=\frac{f_G^2}{16}m_L^8` 是**以 `f_G` 为输入**写的（该文件头明记 `[C]`：系数 `f_G` 的量级；`[T]` 只到幂次 `\alpha=8`）。`C2E3-13` 把它当作"`w_{\rm bot}>0 ⇒ f_G\ne0`"来用，方向恰好反了：`f_G\ne0\Rightarrow w_{\rm bot}>0` 成立，反之不成立。
⇒ `\Phi(0)=c_1=\gamma_1\langle G|\operatorname{tr}F^2|\Omega\rangle` **未证非零** ⇒ `\Phi\not\equiv0` 未证 ⇒ §6 的"零点离散、避开例外集"**没有对象**。

### ③ `\Phi\not\equiv0`、零点离散、`\beta_*` 例外集（§5–§6）——**不成立**

1. **内核已断**：`\Phi\not\equiv0` 由 `\Phi(0)\ne0` 得来（§6），而 `\Phi(0)\ne0` 由 ② 的 `f_G\ne0` 得来 ⇒ 随 ② 一起断。
2. **落点错位（独立第二处）**：§0/§2/§5 写 `a_K=a(\beta^{(K)})=a(\beta_*)` "与 `\beta` 无关"。但 `K(\beta)` 的定义是**首个**使 `\beta^{(k)}\le\beta_*` 的指标（`NTA-18` §1.3 / `C2E3-12` §1），故一般 `\beta^{(K)}<\beta_*`，且可**深落**：`NTA-24` §2 给 `\beta_*=10^{-5}` 时首步落点 `1.2\times10^{-13}`，`\ll\beta_*/2`。⇒ 实际值是 `\Phi(a(\beta^{(K)}))`，**不是** `\Phi(a(\beta_*))`；§6 的 `\beta_*\notin\mathcal E` 只保证前者在 `\beta_*` 处非零，**不保证落点处非零**。作者 §5.1 自己承认"若落点过冲 "并改用 `\sup`——这与 §5 的点态 boxed (5.1) **互相矛盾**（见下条）。
3. **§5.1 的补法只到"可救"**：把 (5.1) 换成"`\sup_{I_K}|\Phi(a_K(\beta))|>0` + `|R_K|\le\frac12\sup|\Phi|` ⇒ 在取到 `\sup` 的点 `|\Phi+R_K|>0` ⇒ 矩阵元在 `I_K` 上不恒零 ⇒ `w_*^{(K)}\not\equiv0` ⇒ `C2E3-12` 定理 2.3"——这一串**在 `\Phi\not\equiv0` 与 `(OM'R)` 成立时**逻辑通；但 (a) 它仍需要 ② 的 `\Phi\not\equiv0`；(b) 它需要 `\Phi` 在 `a` 上解析、`w_*` 在 `\beta` 上解析——`w_*` 的解析性由 `C2E3-12` §2 引理 2.2 给（有限体积、`A_K` 与 `\beta` 无关），`\Phi` 的解析性**未给**（§6 只说"实解析"，无证明）；(c) §5.1 写"`\Phi+R_K` 实解析"时 `R_K` 的解析性未证——应写成"**矩阵元**（`=b^{4K}(\Phi+R_K)`）解析，`R_K` 是其差"。

### ④ `(S)` 移出后 `(DOWN)` 配对——**配对通过，`(S)` 未移出**

- **配对（方向对）**：`(E3\text{-}q)\Rightarrow m_A\le m_L`（`NTA-21` 定理 4.1）；`(DOWN)` 给 `m_A\ge c_s/b^K`（`NTA-11` 引理 1.2 的 `\widetilde m=b^Km_A` 与 `C2BLK-3` §4 的 `m_L(S_b)\ge c_s` 对齐）；合得 `m_L\ge c_sb^{-K}`。再用 `b^{-K}=a(\beta)/a_K\ge a(\beta)/a_{\max}`（`a_K\le a_{\max}=0.300296\Lambda^{-1}C`，`NTA-23` §1.2 引理 C）得 `m_L\ge(c_s/a_{\max})a(\beta)`。✓
- **但 `(S)` 没有移出**：§4 的矩阵元 OPE 就是 `(ME)`，而 `(S)\iff(OM')\wedge(ME)`（`C2E3-6` §1）。⇒ `(E3)` 腿的依赖表里 `(S)` **以 `(ME)` 形式回入**；"`(S)` 整条移出"（`C2E3-13` §9-3）不成立。

---

## §2 三条具名缺口（要补哪条、什么量词）

| # | 缺口 | 精确形式 | 为什么不是"估计松" |
|---|---|---|---|
| **G-1** | `(OM'R)` 相对余项 | `\exists C_{\rm art}\ \forall L_0\in[a_{\max}\text{-范围}]\ \forall a\le L_0/2:\ |\langle G|(A^{lat}-A^{cont})|\Omega\rangle|\le C_{\rm art}(a/L_0)^2|\langle G|A^{cont}|\Omega\rangle|` | 标准 Symanzik 只给绝对余项；相对形需 `A^{(2)}` 矩阵元与 `A^{cont}` 矩阵元的比值界，是独立假设 |
| **G-2** | `f_G\ne0`（=`(OV)`） | `\exists c>0\,\exists\beta_0\,\forall\beta\ge\beta_0:\ |\langle G|Q_c|\Omega\rangle|\ge c\,a^4`（或直接 `f_G\ne0`） | `w_{\rm bot}>0` 逐点、可 `O(a^8)`；领头系数非零需下界，不能由非零性推出 |
| **G-3** | 落点固定 | `a_K(\beta)=a(\beta^{(K)})=\text{const}`，或改成 `\sup_{I_K}|\Phi(a_K(\beta))|>0` + `\Phi` 解析 | 流首步可深落（`\beta^{(1)}\approx2^{-7}\beta_*^4`）；`\beta_*` 例外集只控 `a(\beta_*)`，不控 `a(\beta^{(K)})` |

**⇒ 三条全补之前，`(E3-dyn)≤` 保持 `[U]`；`C2E3-13` 的 `[T]` 申报降为 `[C]`（条件于 `(ME)`、`f_G\ne0`、`(OM'R)`）。**

---

## §3 方向与配对（通过项，逐条）

### 3.1 六步（`C2E3-13` §8）

| 步 | 方向 | 判 |
|---|---|---|
| 1 | `\Phi\ne0`、`|R_K|\le\frac12|\Phi|` ⇒ `|\Phi+R_K|\ge\frac12|\Phi|` | ✓ 三角不等式 |
| 2 | 矩阵元 `\ne0` ⇒ `w_*=\|\cdot\|^2>0` | ✓ 定义 |
| 3 | `w_*>0` ⇒ `m_L\in\operatorname{supp}\nu_A` | ✓ 原子 |
| 4 | `m_L\in\operatorname{supp}\nu_A` ⇒ `m_A=\inf\operatorname{supp}\le m_L` | ✓ **`\inf\le$ 任一支撑点（不是 `\ge$）** |
| 5 | `m_A\le m_L` 且 `\widetilde m=b^Km_A\ge c_s` ⇒ `m_L\ge c_sb^{-K}` | ✓ |
| 6 | `b^{-2K}\to0` 需 `K\to\infty` | ✓ `K(\beta)\asymp3.882\beta` |

### 3.2 常数口径

`(DOWN)` 的 `c_s` 用 `C2BLK-3` §4.1 的 `c_0(1-9(\beta_b^++\varepsilon))\ge0.989199c_0`（**不是** `c_0/2`；`c_0/2` 是 `C2BLK-2` §1.3 的旧式，已按 `INDEX-CANONICAL.md` §3 `33$` 作废）。方向不受影响，但引用旧常数会低估 `c_s` 一个因子 2。

### 3.3 记账缺陷（不是阻断项）

`C2E3-13` §2 的 `b^{4K}` 因子与 `(L_K)^d=b^{4K}a^4(a_K/a)^{d-4}` 一行不自洽（`d=4` 时 `(a_K/a)^{0}=1`，而 (33) 在 `L_0=L_K` 已直接给矩阵元 `\Phi(L_K)`）。⇒ boxed (5.1) 的**常数**多一个正因子；因只用于 `w_*>0`，不改变结论方向，但须改。

---

## §4 工具、边界、状态

- **读**：`docs/C2E3-13.md`（全 173 行）、`docs/C2E3-6.md` §1/§2（L20–L48）、`docs/NTA-4-ALPHA-MATCHING-AND-SW-QUANTIFIER.md` §2.2（L43–L56）、`docs/NTA-21-E3-ONE-SIDED.md` §0–§1.3（L14–L50）、`docs/C2E3-12.md` §0–§5（L1–L80）、`docs/NTA-24-E3DYN-LANDING.md` §2、`docs/C2BLK-3-ABSOLUTE.md` §4、`docs/NTA-23-W51-THREE-VERDICTS.md` §1.2。
- **检索/工具**：`read`/`grep` 全部 `OK`；`TOOL-FAIL: 0`；**无数值作业**；**未改他人文件**（只新写本审计）。
- **等级**：`(E3-dyn)≤` **仍 `[U]`**；`(E3)` 腿的依赖表含 `(ME)`（即 `(S)` 的一半）；C-2 仍 `[U]`。
- **四模型不重跑**：本审计只判申报，不改 `C2E3-13` §7 的读数。
